"""`PersistenceTask`: the persistence engine as a configurable subtask.

`PfsIsrTask` carries one as ``isrTask.persistence``; the state pass drives
the same class over a night. Its methods take plain in-memory inputs (ramp
cube or image, state, model, events) and never touch the butler, so an
instantiated task can be called interactively with inputs fetched by hand,
and the pipeline only gathers inputs and calls the same methods. Models and
states are read from, and subtracted images written to, the engine's file
store (`PersistenceStore`).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Iterable, Mapping

import numpy as np

import lsst.pex.config as pexConfig
from lsst.pipe.base import Struct, Task

from .engine import DEFAULT_BAND_ROWS, Event, advance, predict, rampImage
from .state import PersistenceState
from .store import PersistenceStore

__all__ = ("PersistenceConfig", "PersistenceTask")


class PersistenceConfig(pexConfig.Config):
    """Configuration for `PersistenceTask`."""

    source = pexConfig.ChoiceField(
        dtype=str, default="store",
        allowed={"store": "the engine's file store (no butler dataset types yet)"},
        doc="Where models and states come from.",
    )
    storeRoot = pexConfig.Field(
        dtype=str, default="/work/cloomis/outputs/persistence/engine/store",
        doc="Root of the engine's file store.",
    )
    modelTag = pexConfig.Field(
        dtype=str, optional=True, default=None,
        doc="Model and parameter version: which model and states to read from the store.",
    )
    doseTag = pexConfig.Field(
        dtype=str, optional=True, default=None,
        doc="The reductions the states' doses came from.",
    )
    bandRows = pexConfig.RangeField(
        dtype=int, default=DEFAULT_BAND_ROWS, min=1,
        doc="Rows per band when carrying a state forward; does not change the result.",
    )
    threads = pexConfig.RangeField(
        dtype=int, default=1, min=1,
        doc="Bands carried forward at once; does not change the result.",
    )
    correctBandRows = pexConfig.RangeField(
        dtype=int, default=16, min=1,
        doc="Rows per band when correcting a cube (a band holds nClass x rows x W x reads "
            "float64); does not change the result.",
    )
    doWriteImage = pexConfig.Field(
        dtype=bool, default=True,
        doc="Write the subtracted release of each corrected visit to the store?",
    )


def _sinceRead(tau: np.ndarray, frame: float, width: int, anchor: int,
               reads: Iterable[int]) -> np.ndarray:
    """Release in the dark, per unit charge trapped at read 0's start.

    Returns ``(nClass, nRead, width)``: from read ``anchor``'s sample of each
    image column to each of ``reads``' samples of it, with read ``k``
    sampling column ``x`` at ``(k + x/width)*frame`` after read 0 starts.
    """
    tau = np.asarray(tau, dtype=float)
    phase = np.arange(width, dtype=float)/width
    toAnchor = np.exp(-(anchor + phase)[None, :]*frame/tau[:, None])                 # (nClass, W)
    span = (np.asarray(list(reads), dtype=float) - anchor)*frame                      # (nRead,)
    released = -np.expm1(-span[None, :]/tau[:, None])                                # (nClass, nRead)
    return toAnchor[:, None, :]*released[:, :, None]


class PersistenceTask(Task):
    """Carry a detector's trap state forward and remove its release from ramps."""

    ConfigClass = PersistenceConfig
    _DefaultName = "persistence"

    @property
    def store(self) -> PersistenceStore:
        """The engine's file store (`PersistenceStore`)."""
        return PersistenceStore(self.config.storeRoot)

    def _tags(self):
        if not self.config.modelTag or not self.config.doseTag:
            raise RuntimeError("persistence.modelTag and persistence.doseTag must be set")
        return self.config.modelTag, self.config.doseTag

    def load(self, dayObs: int, visit: int, spectrograph: int) -> Struct:
        """Read a visit's model and state from the store.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            ``model`` (`PersistenceModel`), ``state`` (`PersistenceState`) and
            ``statePath`` (store-relative `str`).
        """
        modelTag, doseTag = self._tags()
        store = self.store
        path = store.statePath(modelTag, doseTag, dayObs, visit, spectrograph)
        return Struct(model=store.readModel(modelTag, spectrograph),
                      state=store.readState(modelTag, doseTag, dayObs, visit, spectrograph),
                      statePath=store.relative(path))

    def writeImage(self, image: np.ndarray, metadata: Mapping[str, Any], dayObs: int, visit: int,
                   spectrograph: int) -> Path:
        """Write a visit's subtracted release to the store; returns its path."""
        modelTag, doseTag = self._tags()
        return self.store.writeImage(image, metadata, modelTag, doseTag, dayObs, visit, spectrograph)

    def advance(self, state: PersistenceState, model, events: Iterable[Event],
                until: float) -> PersistenceState:
        """Carry ``state`` through ``events`` to ``until``; see `engine.advance`."""
        return advance(state, model, events, until, bandRows=self.config.bandRows,
                       threads=self.config.threads)

    def predict(self, state: PersistenceState, model, readTimes: np.ndarray) -> np.ndarray:
        """Cumulative release in the dark from ``state.mjd`` to each read time.

        Parameters
        ----------
        readTimes : `np.ndarray`
            ``(nRead,)`` or ``(nRead, W)`` seconds after ``state.mjd``.

        Returns
        -------
        cumulative : `np.ndarray`
            ``(H, W, nRead)``, e-.
        """
        self._check(state, model, state.shape)
        return predict(self._trapped(state, model), state.tau, readTimes)

    def correct(self, pfsRaw, cube: np.ndarray, state: PersistenceState, model, r0: int
                ) -> np.ndarray:
        """Subtract the release of ``state`` from a linearised cumulative ramp, in place.

        Parameters
        ----------
        pfsRaw : `lsst.obs.pfs.PfsRaw`
            The raw, supplying the true frame and the gain.
        cube : `np.ndarray`
            ``(H, W, N)`` cumulative ADU anchored at read ``r0``:
            ``cube[..., k]`` is the charge from read ``r0`` to read
            ``r0 + k + 1``. Modified in place; its dtype is kept.
        state : `PersistenceState`
            The trapped charge at the start of this ramp's read 0.
        model : `PersistenceModel`
            The model; no correction where its BAD mask is set.
        r0 : `int`
            The read the cube is anchored at.

        Returns
        -------
        image : `np.ndarray`
            ``(H, W)`` float32, e-: the subtracted release formed as ISR forms
            the image from these planes (UTR rate per read times ``N - 1``).
        """
        height, width, nPlanes = cube.shape
        self._check(state, model, (height, width))
        gain = pfsRaw.detector[0].getGain()
        kernel = _sinceRead(state.tau, pfsRaw.frameTime, width, r0, range(r0 + 1, r0 + nPlanes + 1))
        imageKernel = rampImage(np.moveaxis(kernel, 1, -1), "utr")                     # (nClass, W)
        trapped = self._trapped(state, model)
        image = np.empty((height, width), dtype=np.float32)
        step = self.config.correctBandRows
        for start in range(0, height, step):
            rows = slice(start, min(start + step, height))
            band = trapped[:, rows]
            release = np.einsum("cyx,ckx->yxk", band, kernel)
            cube[rows] -= np.asarray(release/gain, dtype=cube.dtype)
            image[rows] = np.einsum("cyx,cx->yx", band, imageKernel)
        return image

    def correctImage(self, pfsRaw, image: np.ndarray, state: PersistenceState, model, r0: int,
                     r1: int) -> np.ndarray:
        """Subtract the release of ``state`` from a CDS image of reads ``r0`` to ``r1``, in place.

        Parameters
        ----------
        pfsRaw : `lsst.obs.pfs.PfsRaw`
            The raw, supplying the true frame and the gain.
        image : `np.ndarray`
            ``(H, W)`` linearised ADU: read ``r1`` minus read ``r0``. Modified
            in place.
        state : `PersistenceState`
            The trapped charge at the start of this ramp's read 0.
        model : `PersistenceModel`
            The model; no correction where its BAD mask is set.
        r0, r1 : `int`
            The CDS reads.

        Returns
        -------
        release : `np.ndarray`
            ``(H, W)`` float32, e-: the subtracted release.
        """
        height, width = image.shape
        self._check(state, model, (height, width))
        gain = pfsRaw.detector[0].getGain()
        kernel = _sinceRead(state.tau, pfsRaw.frameTime, width, r0, [r1])[:, 0, :]     # (nClass, W)
        release = np.asarray(np.einsum("cyx,cx->yx", self._trapped(state, model), kernel),
                             dtype=np.float32)
        image -= np.asarray(release/gain, dtype=image.dtype)
        return release

    def _check(self, state: PersistenceState, model, shape) -> None:
        if tuple(shape) != tuple(state.shape):
            raise ValueError(f"the image is {tuple(shape)} but the state is {state.shape}")
        if not np.array_equal(np.asarray(model.tau, dtype=float), state.tau):
            raise ValueError(f"the model's classes {model.tau} are not the state's {state.tau}")

    @staticmethod
    def _trapped(state: PersistenceState, model) -> np.ndarray:
        trapped = np.asarray(state.trapped, dtype=float)
        if model.badPixelMask is not None:
            trapped = trapped*(model.badPixelMask == 0)[None, :, :]
        return trapped
