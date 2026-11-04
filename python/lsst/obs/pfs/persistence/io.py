"""FITS files for persistence models, and helpers shared with the state files.

A model file's layout:

- **PRIMARY** (header only): ``MODEL`` (the form's name, looked up in
  `MODEL_REGISTRY` on read), ``MODELVER`` (the form's version, which must
  match), ``PERSVER`` (obs_pfs version) and ``WRITTEN`` (UTC).
- the form's own HDUs (``toFitsHdus``), e.g. ``TAU`` and one per parameter;
- ``WEIGHT`` (on its grid, label maps ``WLABELS...``), ``FROZEN_<NAME>``
  per parameter, ``BPMASK`` (uint8, per pixel), each only when present;
- ``PROVENANCE``: a key/value table, values JSON.

Arrays are written at their own dtype, so a round trip is bit-for-bit. Files
are written atomically: to ``.<name>`` in the same directory, then renamed.
"""

from __future__ import annotations

import datetime as _dt
import json
import os
from pathlib import Path
from typing import Any, Dict, Mapping

import numpy as np
from astropy.io import fits

from .grids import nativeArray, parametersFromHdus, parametersToHdus
from .models import MODEL_REGISTRY
from .types import PersistenceModel

__all__ = ("saveFits", "loadFits", "writeAtomic", "provenanceToHdu", "provenanceFromHdu",
           "packageVersion")


def packageVersion() -> str:
    """The obs_pfs version, or "unknown" outside a built package."""
    try:
        from lsst.obs.pfs.version import __version__
        return __version__
    except ImportError:
        return "unknown"


def writeAtomic(hdus: fits.HDUList, path: str | Path) -> None:
    """Write ``hdus`` to ``path`` via a hidden file in the same directory.

    A reader never sees a partial file: the data go to ``.<name>`` and are
    renamed over ``path`` once complete. Every extension gets a checksum.
    """
    path = Path(path)
    temporary = path.with_name("." + path.name)
    for hdu in hdus[1:]:
        hdu.add_checksum()
    try:
        hdus.writeto(temporary, overwrite=True)
        os.replace(temporary, path)
    finally:
        if temporary.exists():
            temporary.unlink()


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
    header["PERSVER"] = (packageVersion(), "obs_pfs version")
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

