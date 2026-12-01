"""FITS files for persistence models, and helpers shared with the state files.

A model file's layout:

- **PRIMARY** (header only): ``MODEL`` (the form's name, looked up in
  `MODEL_REGISTRY` on read), ``MODELVER`` (the form's version, which must
  match), ``PERSVER`` (obs_pfs version) and ``WRITTEN`` (UTC).
- the form's own HDUs (``toFitsHdus``), e.g. ``TAU`` and one per parameter;
- ``WEIGHT`` (on its grid, label maps ``WLABELS...``), ``FROZEN_<NAME>``
  per parameter, ``BPMASK`` (uint8, per pixel), each only when present;
- ``PROVENANCE``: a key/value table, values JSON.

A state file's layout (`saveState`):

- **PRIMARY** (header only): ``SPECTRO``, ``MODELTAG``, ``DOSETAG``,
  ``CHECKPNT`` (absent for a start from empty traps), ``STATEMJD`` (for
  reading by eye), ``PERSVER`` (the obs_pfs version that built the state) and
  ``WRITTEN``;
- the trapped charge ``(nClass, H, W)``, e-, in one of two forms:
  ``TRAPPEDQ``, quantised at a fixed absolute step (the store's,
  `STATE_STEP` = 0.1 e-): the nearest integer multiple of the step, int32,
  RICE_1 tile-compressed, with ``QSTEP`` (the step, e-) in its header, so
  the charge is the stored value times ``QSTEP``; or ``TRAPPED``, lossless,
  float32 uncompressed. The two names differ so that a reader knowing only
  ``TRAPPED`` fails on a quantised file instead of taking its integers for
  electrons;
- ``TAU`` float64; ``MJD`` (one float64, the exact time); ``FLAGS``
  ``(H, W)`` uint8;
- ``VISITS``: the integrated visits and their dose sources; ``PROVENANCE``.

Everything but ``TRAPPEDQ`` round-trips bit-for-bit. The step is
absolute, so its error is at most half a step in every class of every pixel,
whatever the charge. Files are written atomically: to ``.<name>`` in the same
directory, then renamed.
"""

from __future__ import annotations

import datetime as _dt
import json
import os
import uuid
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Dict, Iterator, Mapping, Optional

import numpy as np
from astropy.io import fits

from .grids import nativeArray, parametersFromHdus, parametersToHdus
from .models import MODEL_REGISTRY
from .state import IntegratedVisit, PersistenceState
from .types import PersistenceModel

__all__ = ("saveFits", "loadFits", "saveState", "loadState", "atomicPath", "writeAtomic",
           "provenanceToHdu", "provenanceFromHdu", "packageVersion", "STATE_STEP")

#: The store's quantisation step for trapped charge, e-.
STATE_STEP = 0.1

_INT32_MAX = np.iinfo(np.int32).max


def packageVersion() -> str:
    """The obs_pfs version, or "unknown" outside a built package."""
    try:
        from lsst.obs.pfs.version import __version__
        return __version__
    except ImportError:
        return "unknown"


@contextmanager
def atomicPath(path: str | Path) -> Iterator[Path]:
    """A hidden file beside ``path`` to write to, renamed over ``path`` on a clean exit.

    A reader never sees a partial file, and an exception leaves ``path`` as
    it was. The hidden file is the writer's own, so processes writing the
    same ``path`` at once each put a whole file there, the last to finish
    last. It keeps ``path``'s suffix.
    """
    path = Path(path)
    temporary = path.with_name(f".{os.getpid()}-{uuid.uuid4().hex[:8]}.{path.name}")
    try:
        yield temporary
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def writeAtomic(hdus: fits.HDUList, path: str | Path) -> None:
    """Write ``hdus`` to ``path`` through `atomicPath`, with a checksum on every extension."""
    for hdu in hdus[1:]:
        hdu.add_checksum()
    with atomicPath(path) as temporary:
        hdus.writeto(temporary, overwrite=True)


def provenanceToHdu(provenance: Mapping[str, Any], name: str = "PROVENANCE") -> fits.BinTableHDU:
    """A key/value table holding ``provenance``, each value as JSON."""
    keys = [str(key) for key in provenance]
    values = [json.dumps(value) for value in provenance.values()]
    keyWidth = max([len(key) for key in keys] + [1])
    valueWidth = max([len(value) for value in values] + [1])
    return fits.BinTableHDU.from_columns(
        [fits.Column(name="key", format=f"{keyWidth}A", array=np.array(keys, dtype=str)),
         fits.Column(name="value", format=f"{valueWidth}A", array=np.array(values, dtype=str))],
        name=name)


def provenanceFromHdu(hdu: fits.BinTableHDU) -> Dict[str, Any]:
    """The mapping `provenanceToHdu` wrote."""
    if hdu.data is None:
        return {}
    return {str(key): json.loads(value) for key, value in zip(hdu.data["key"], hdu.data["value"])}


def saveFits(path: str | Path, model: PersistenceModel) -> None:
    """Write a `PersistenceModel` to a FITS file, atomically; see the module docs."""
    header = fits.Header()
    header["MODEL"] = (model.form.modelName, "persistence model form")
    header["MODELVER"] = (model.form.version, "version of the model form")
    header["PERSVER"] = packageVersion()
    header["WRITTEN"] = (_now(), "UTC time written")

    hdus = [fits.PrimaryHDU(header=header)]
    hdus.extend(model.form.toFitsHdus())
    if model.weight is not None:
        hdus.extend(parametersToHdus({"weight": model.weight}, labelsPrefix="WLABELS"))
    for name, flags in model.frozen.items():
        hdu = fits.ImageHDU(data=np.asarray(flags, dtype=np.uint8), name=f"FROZEN_{name.upper()}")
        hdu.header["PARNAME"] = (name, "parameter these flags belong to")
        hdu.header["COMMENT"] = "1 where the value was held, not fitted"
        hdus.append(hdu)
    if model.badPixelMask is not None:
        hdus.append(fits.ImageHDU(data=model.badPixelMask, name="BPMASK"))
    hdus.append(provenanceToHdu(model.provenance))
    writeAtomic(fits.HDUList(hdus), path)


def loadFits(path: str | Path) -> PersistenceModel:
    """Read a FITS file written by :func:`saveFits`.

    Raises
    ------
    KeyError
        If the ``MODEL`` card names a form this version does not know.
    ValueError
        If ``MODELVER`` differs from the registered form's version.
    """
    with fits.open(path, memmap=False) as hdul:
        primary = hdul[0].header
        modelName = primary.get("MODEL")
        if modelName not in MODEL_REGISTRY:
            raise KeyError(f"{path}: unknown persistence model {modelName!r}; "
                           f"known forms are {sorted(MODEL_REGISTRY)}")
        cls = MODEL_REGISTRY[modelName]
        version = primary.get("MODELVER")
        if version != cls.version:
            raise ValueError(f"{path}: {modelName} version {version}, but this obs_pfs "
                             f"reads version {cls.version}")
        form = cls.fromFitsHdus(hdul)

        weight = parametersFromHdus(hdul, ["weight"])["weight"] if "WEIGHT" in hdul else None
        frozen = {hdu.header["PARNAME"]: np.asarray(nativeArray(hdu.data), dtype=bool)
                  for hdu in hdul[1:] if hdu.name.startswith("FROZEN_")}
        badPixelMask = nativeArray(hdul["BPMASK"].data) if "BPMASK" in hdul else None
        provenance = provenanceFromHdu(hdul["PROVENANCE"]) if "PROVENANCE" in hdul else {}

    return PersistenceModel(form=form, weight=weight, badPixelMask=badPixelMask,
                            frozen=frozen, provenance=provenance)


def _now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")


def _quantised(trapped: np.ndarray, step: float) -> np.ndarray:
    """``trapped`` as the nearest integer multiples of ``step``, int32, one class at a time."""
    if not (np.isfinite(step) and step > 0.0):
        raise ValueError(f"the quantisation step must be positive and finite, got {step}")
    out = np.empty(trapped.shape, dtype=np.int32)
    for k, plane in enumerate(trapped):
        scaled = np.round(np.asarray(plane, dtype=np.float64)/step)
        bad = ~np.isfinite(scaled)
        if bad.any():
            raise ValueError(f"class {k} holds {bad.sum()} non-finite values; "
                             "a quantised state must be finite")
        if np.abs(scaled).max(initial=0.0) > _INT32_MAX:
            raise ValueError(f"class {k} holds {np.abs(plane).max()} e-, beyond int32 at a {step} e- step")
        out[k] = scaled
    return out


def _trappedHdu(trapped: np.ndarray, step: Optional[float]) -> fits.ImageHDU | fits.CompImageHDU:
    """``TRAPPED`` (float32, uncompressed), or ``TRAPPEDQ`` quantised at ``step`` (int32, RICE_1)."""
    if step is None:
        hdu = fits.ImageHDU(data=trapped, name="TRAPPED")
        hdu.header["BUNIT"] = "electron"
        return hdu
    hdu = fits.CompImageHDU(data=_quantised(trapped, step), name="TRAPPEDQ", compression_type="RICE_1")
    hdu.header["QSTEP"] = (float(step), "e- per stored unit: charge = value*QSTEP")
    return hdu


def saveState(path: str | Path, state: PersistenceState, step: Optional[float] = None) -> None:
    """Write a `PersistenceState` atomically; see the module docs.

    Parameters
    ----------
    path : `str` or `~pathlib.Path`
        The file to write.
    state : `PersistenceState`
        The state.
    step : `float`, optional
        Quantise the trapped charge at this absolute step, e-; `None` writes
        it losslessly.

    Raises
    ------
    ValueError
        If ``step`` is not positive and finite, or, when quantising, the
        charge is not finite or too large for int32 at that step.
    """
    header = fits.Header()
    header["SPECTRO"] = (state.spectrograph, "n camera")
    # String cards carry no comment: a long value continues over CONTINUE cards,
    # which a comment would truncate.
    header["MODELTAG"] = state.modelTag
    header["DOSETAG"] = state.doseTag
    if state.checkpoint is not None:
        header["CHECKPNT"] = state.checkpoint
    header["STATEMJD"] = (state.mjd, "time valid at (exact: MJD HDU)")
    header["PERSVER"] = state.obsPfsVersion
    header["WRITTEN"] = (_now(), "UTC time written")

    trapped = _trappedHdu(state.trapped, step)
    tau = fits.ImageHDU(data=np.asarray(state.tau, dtype=np.float64), name="TAU")
    mjd = fits.ImageHDU(data=np.array([state.mjd], dtype=np.float64), name="MJD")
    flags = fits.ImageHDU(data=state.flags, name="FLAGS")
    visits = fits.BinTableHDU.from_columns(
        [fits.Column(name="visit", format="K",
                     array=np.array([v.visit for v in state.visits], dtype=np.int64)),
         fits.Column(name="source", format="9A",
                     array=np.array([v.source for v in state.visits], dtype="U9"))],
        name="VISITS")
    writeAtomic(fits.HDUList([fits.PrimaryHDU(header=header), trapped, tau, mjd, flags, visits,
                              provenanceToHdu(state.provenance)]), path)


def _trappedFromHdus(hdul: fits.HDUList) -> np.ndarray:
    """Trapped charge, float32 e-, from ``TRAPPEDQ`` (times its ``QSTEP``) or ``TRAPPED``."""
    if "TRAPPEDQ" in hdul:
        hdu = hdul["TRAPPEDQ"]
        return np.multiply(nativeArray(hdu.data), np.float32(hdu.header["QSTEP"]), dtype=np.float32)
    return nativeArray(hdul["TRAPPED"].data)


def loadState(path: str | Path) -> PersistenceState:
    """Read a state written by `saveState`, quantised or lossless."""
    with fits.open(path, memmap=False) as hdul:
        primary = hdul[0].header
        visitsData = hdul["VISITS"].data
        visits = [] if visitsData is None else [
            IntegratedVisit(int(visit), str(source))
            for visit, source in zip(visitsData["visit"], visitsData["source"])]
        return PersistenceState(
            trapped=_trappedFromHdus(hdul),
            tau=nativeArray(hdul["TAU"].data),
            mjd=float(nativeArray(hdul["MJD"].data)[0]),
            spectrograph=int(primary["SPECTRO"]),
            modelTag=str(primary["MODELTAG"]),
            doseTag=str(primary["DOSETAG"]),
            checkpoint=primary.get("CHECKPNT"),
            visits=visits,
            flags=nativeArray(hdul["FLAGS"].data),
            provenance=provenanceFromHdu(hdul["PROVENANCE"]),
            obsPfsVersion=str(primary["PERSVER"]),
        )
