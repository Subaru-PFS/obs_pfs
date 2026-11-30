"""The file store for the engine's products, outside the butler.

Nothing here is a registered dataset type. Paths are a pure function of the
tags, night, visit and detector, so moving to butler datasets later is
mechanical::

    <root>/
      models/<modelTag>/model-n<d>.fits                                  parameters
      state/<modelTag>/<doseTag>/<day_obs>/state-<visit>-n<d>.fits       start of a visit's ramp
      state/<modelTag>/<doseTag>/checkpoint-<day_obs>-n<d>.fits          end of a night
      image/<modelTag>/<doseTag>/<day_obs>/image-<visit>-n<d>.fits       subtracted release
      timing/<day_obs>/onsets-n<d>.csv                                   fitted light onsets
      saturation/<day_obs>/reads-<visit>-n<d>.fits                       raw reads at saturated pixels

``modelTag`` names the model and parameter version, ``doseTag`` the
reductions the doses came from. States and checkpoints are written quantised
at the store's step (`~lsst.obs.pfs.persistence.io.STATE_STEP`, 0.1 e-, by
default) and read back in either form. A night's onset table holds the light
onset fitted to each measured science visit's first reads
(`~lsst.obs.pfs.persistence.onset`), by visit and the run its reduced image
came from; it depends on no model. Nor does a visit's saturation file: the
raw reads at the pixels its reduced image flags as saturated
(`~lsst.obs.pfs.persistence.saturation`), with the run of that image. Every
write is atomic and creates the directories it needs.
"""

from __future__ import annotations

import csv
import os
import re
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Tuple

import numpy as np
from astropy.io import fits

from .grids import nativeArray
from .io import STATE_STEP, loadFits, loadState, saveFits, saveState, writeAtomic
from .onset import Onset
from .saturation import SaturationReads
from .state import PersistenceState
from .types import PersistenceModel

__all__ = ("PersistenceStore",)

_ONSET_COLUMNS = ("visit", "collection", "nReads", "on", "off", "plateau", "rms")

_CHECKPOINT = re.compile(r"^checkpoint-(\d{8})-n(\d)\.fits$")


def _tag(tag: str) -> str:
    if not isinstance(tag, str) or not tag or "/" in tag or tag in (".", ".."):
        raise ValueError(f"a tag must be one non-empty path component, got {tag!r}")
    return tag


def _detector(spectrograph: int) -> str:
    spectrograph = int(spectrograph)
    if not 1 <= spectrograph <= 4:
        raise ValueError(f"spectrograph must be 1-4, got {spectrograph}")
    return f"n{spectrograph}"


def _dayObs(dayObs: int) -> str:
    text = str(int(dayObs))
    if len(text) != 8:
        raise ValueError(f"day_obs must be YYYYMMDD, got {dayObs}")
    return text


class PersistenceStore:
    """Read and write the engine's files under one root.

    Parameters
    ----------
    root : `str` or `pathlib.Path`
        The store's root directory.
    stateStep : `float`, optional
        The absolute step, e-, states and checkpoints are quantised at when
        written; `None` writes them losslessly.
    """

    def __init__(self, root: str | Path, stateStep: Optional[float] = STATE_STEP) -> None:
        self.root = Path(root)
        self.stateStep = stateStep

    def __repr__(self) -> str:
        return f"PersistenceStore({str(self.root)!r}, stateStep={self.stateStep!r})"

    # Paths

    def modelPath(self, modelTag: str, spectrograph: int) -> Path:
        """Where a detector's model parameters live."""
        return self.root/"models"/_tag(modelTag)/f"model-{_detector(spectrograph)}.fits"

    def statePath(self, modelTag: str, doseTag: str, dayObs: int, visit: int,
                  spectrograph: int) -> Path:
        """Where the state at the start of a visit's ramp lives."""
        return (self.root/"state"/_tag(modelTag)/_tag(doseTag)/_dayObs(dayObs)
                / f"state-{int(visit)}-{_detector(spectrograph)}.fits")

    def checkpointPath(self, modelTag: str, doseTag: str, dayObs: int, spectrograph: int) -> Path:
        """Where the state at the end of a night lives."""
        return (self.root/"state"/_tag(modelTag)/_tag(doseTag)
                / f"checkpoint-{_dayObs(dayObs)}-{_detector(spectrograph)}.fits")

    def imagePath(self, modelTag: str, doseTag: str, dayObs: int, visit: int,
                  spectrograph: int) -> Path:
        """Where the release subtracted from a visit lives."""
        return (self.root/"image"/_tag(modelTag)/_tag(doseTag)/_dayObs(dayObs)
                / f"image-{int(visit)}-{_detector(spectrograph)}.fits")

    def saturationPath(self, dayObs: int, visit: int, spectrograph: int) -> Path:
        """Where a visit's raw reads at its saturated pixels live."""
        return (self.root/"saturation"/_dayObs(dayObs)
                / f"reads-{int(visit)}-{_detector(spectrograph)}.fits")

    def onsetsPath(self, dayObs: int, spectrograph: int) -> Path:
        """Where a night's fitted light onsets live."""
        return self.root/"timing"/_dayObs(dayObs)/f"onsets-{_detector(spectrograph)}.csv"

    def relative(self, path: str | Path) -> str:
        """``path`` relative to the root, as recorded in provenance."""
        return str(Path(path).relative_to(self.root))

    # Models

    def writeModel(self, model: PersistenceModel, modelTag: str, spectrograph: int,
                   overwrite: bool = False) -> Path:
        """Write a detector's model; returns its path.

        A model tag names one parameter version, so an existing file is
        kept: a changed model gets a new tag.

        Raises
        ------
        FileExistsError
            If the file exists and ``overwrite`` is not set.
        """
        path = self.modelPath(modelTag, spectrograph)
        if path.exists() and not overwrite:
            raise FileExistsError(f"{path} exists; a changed model needs a new modelTag")
        path.parent.mkdir(parents=True, exist_ok=True)
        saveFits(path, model)
        return path

    def readModel(self, modelTag: str, spectrograph: int) -> PersistenceModel:
        """Read a detector's model."""
        return loadFits(self.modelPath(modelTag, spectrograph))

    # States

    def writeState(self, state: PersistenceState, dayObs: int, visit: int) -> Path:
        """Write the state at the start of ``visit``'s ramp; returns its path."""
        path = self.statePath(state.modelTag, state.doseTag, dayObs, visit, state.spectrograph)
        return self._writeState(path, state)

    def readState(self, modelTag: str, doseTag: str, dayObs: int, visit: int,
                  spectrograph: int) -> PersistenceState:
        """Read the state at the start of ``visit``'s ramp."""
        return self._readState(self.statePath(modelTag, doseTag, dayObs, visit, spectrograph),
                               spectrograph)

    def writeCheckpoint(self, state: PersistenceState, dayObs: int) -> Path:
        """Write the state at the end of night ``dayObs``; returns its path."""
        path = self.checkpointPath(state.modelTag, state.doseTag, dayObs, state.spectrograph)
        return self._writeState(path, state)

    def readCheckpoint(self, modelTag: str, doseTag: str, dayObs: int,
                       spectrograph: int) -> PersistenceState:
        """Read the state at the end of night ``dayObs``."""
        return self._readState(self.checkpointPath(modelTag, doseTag, dayObs, spectrograph),
                               spectrograph)

    def latestCheckpoint(self, modelTag: str, doseTag: str, spectrograph: int,
                         before: int) -> Optional[int]:
        """The latest night before ``before`` with a checkpoint, or `None`."""
        directory = self.root/"state"/_tag(modelTag)/_tag(doseTag)
        detector = _detector(spectrograph)
        limit = int(_dayObs(before))
        nights = []
        if directory.is_dir():
            for path in directory.iterdir():
                match = _CHECKPOINT.match(path.name)
                if match and f"n{match.group(2)}" == detector and int(match.group(1)) < limit:
                    nights.append(int(match.group(1)))
        return max(nights) if nights else None

    # Subtracted images

    def writeImage(self, image: np.ndarray, metadata: Mapping[str, Any], modelTag: str,
                   doseTag: str, dayObs: int, visit: int, spectrograph: int) -> Path:
        """Write the release subtracted from a visit, with header cards; returns its path."""
        path = self.imagePath(modelTag, doseTag, dayObs, visit, spectrograph)
        path.parent.mkdir(parents=True, exist_ok=True)
        primary = fits.PrimaryHDU()
        for key, value in metadata.items():
            primary.header[key] = value
        writeAtomic(fits.HDUList([primary, fits.ImageHDU(data=np.asarray(image), name="IMAGE")]),
                    path)
        return path

    def readImage(self, modelTag: str, doseTag: str, dayObs: int, visit: int,
                  spectrograph: int) -> Tuple[np.ndarray, Dict[str, Any]]:
        """Read a subtracted image and its header cards."""
        path = self.imagePath(modelTag, doseTag, dayObs, visit, spectrograph)
        with fits.open(path, memmap=False) as hdul:
            return nativeArray(hdul["IMAGE"].data), dict(hdul[0].header)

    # Saturated pixels

    def writeSaturation(self, reads: SaturationReads, collection: str, dayObs: int, visit: int,
                        spectrograph: int) -> Path:
        """Write a visit's raw reads at its saturated pixels; returns the path.

        ``collection`` is the run of the reduced image that flagged the pixels.
        """
        path = self.saturationPath(dayObs, visit, spectrograph)
        path.parent.mkdir(parents=True, exist_ok=True)
        nLadder = len(reads.reads)
        primary = fits.PrimaryHDU()
        primary.header["VISIT"] = (int(visit), "visit")
        primary.header["SPECTRO"] = (int(spectrograph), "spectrograph of the n camera")
        # The run of the image that flagged the pixels; a long name leaves no room for a comment.
        primary.header["COLLECT"] = collection
        primary.header["NREAD"] = (int(reads.nRead), "reads in the ramp")
        primary.header["WIDTH"] = (int(reads.width), "image width, pixels")
        ladder = fits.ImageHDU(np.asarray(reads.reads, dtype=np.int32), name="READS")
        pixels = fits.BinTableHDU.from_columns([
            fits.Column(name="y", format="J", array=np.asarray(reads.y, dtype=np.int32)),
            fits.Column(name="x", format="J", array=np.asarray(reads.x, dtype=np.int32)),
            fits.Column(name="top", format="E", unit="electron",
                        array=np.asarray(reads.top, dtype=np.float32)),
            fits.Column(name="charge", format=f"{nLadder}E", unit="electron",
                        array=np.asarray(reads.charge, dtype=np.float32).T),
            fits.Column(name="unsaturated", format=f"{nLadder}L",
                        array=np.asarray(reads.unsaturated, dtype=bool).T),
        ], name="PIXELS")
        writeAtomic(fits.HDUList([primary, ladder, pixels]), path)
        return path

    def readSaturation(self, dayObs: int, visit: int,
                       spectrograph: int) -> Optional[Tuple[SaturationReads, str]]:
        """A visit's raw reads at its saturated pixels and their run; `None` without a file."""
        path = self.saturationPath(dayObs, visit, spectrograph)
        if not path.exists():
            return None
        with fits.open(path, memmap=False) as hdul:
            header = hdul[0].header
            ladder = np.asarray(hdul["READS"].data, dtype=int)
            table = hdul["PIXELS"].data
            nPixel = len(table)
            reads = SaturationReads(
                y=np.asarray(table["y"], dtype=int), x=np.asarray(table["x"], dtype=int), reads=ladder,
                charge=np.asarray(table["charge"], dtype=np.float32).reshape(nPixel, len(ladder)).T.copy(),
                unsaturated=np.asarray(table["unsaturated"],
                                       dtype=bool).reshape(nPixel, len(ladder)).T.copy(),
                top=np.asarray(table["top"], dtype=np.float32), nRead=int(header["NREAD"]),
                width=int(header["WIDTH"]))
            return reads, str(header["COLLECT"])

    # Light onsets

    def writeOnsets(self, onsets: Mapping[Tuple[int, str], Optional[Onset]], dayObs: int,
                    spectrograph: int) -> Path:
        """Write a night's onsets, by (visit, run of its reduced image); returns the path.

        A visit no onset could be fitted to (`None`) keeps its row, so it is
        not fitted again.
        """
        path = self.onsetsPath(dayObs, spectrograph)
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_name("." + path.name)
        with open(temporary, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(_ONSET_COLUMNS)
            for (visit, collection), onset in sorted(onsets.items()):
                values = ["", "", "", "", ""] if onset is None else [
                    onset.nReads, repr(onset.on), repr(onset.off), repr(onset.plateau), repr(onset.rms)]
                writer.writerow([int(visit), collection] + values)
        os.replace(temporary, path)
        return path

    def readOnsets(self, dayObs: int, spectrograph: int) -> Dict[Tuple[int, str], Optional[Onset]]:
        """A night's onsets, by (visit, run of its reduced image); empty without a table."""
        path = self.onsetsPath(dayObs, spectrograph)
        if not path.exists():
            return {}
        onsets: Dict[Tuple[int, str], Optional[Onset]] = {}
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle):
                onsets[(int(row["visit"]), row["collection"])] = None if not row["on"] else Onset(
                    on=float(row["on"]), off=float(row["off"]), plateau=float(row["plateau"]),
                    rms=float(row["rms"]), nReads=int(row["nReads"]))
        return onsets

    def _writeState(self, path: Path, state: PersistenceState) -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        saveState(path, state, step=self.stateStep)
        return path

    def _readState(self, path: Path, spectrograph: int) -> PersistenceState:
        state = loadState(path)
        if state.spectrograph != int(spectrograph):
            raise RuntimeError(f"{path} holds a state for n{state.spectrograph}, not n{spectrograph}")
        return state
