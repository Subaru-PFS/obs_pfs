"""FITS persistence for `PersistenceModel` objects."""

from __future__ import annotations

import datetime as _dt
from pathlib import Path

import numpy as np
from astropy.io import fits

from .models import MODEL_REGISTRY
from .types import PersistenceModel

__all__ = ("saveFits", "loadFits", "isPersistenceFile")

#: PRIMARY cards that are structure or provenance, not diagnostics.
_RESERVED = {"SIMPLE", "BITPIX", "NAXIS", "EXTEND", "MODEL", "FITDATE",
             "PERSVER", "PERPIXEL"}


def _packageVersion() -> str:
    try:
        from lsst.obs.pfs.version import __version__
        return __version__
    except ImportError:
        return "unknown"


def isPersistenceFile(path: str | Path) -> bool:
    """Whether ``path`` looks like a file written by :func:`saveFits`."""
    try:
        with fits.open(path, memmap=False) as hdul:
            model = hdul[0].header.get("MODEL")
    except (OSError, fits.verify.VerifyError):
        return False
    return isinstance(model, str) and model in MODEL_REGISTRY


def saveFits(path: str | Path, correction: PersistenceModel) -> None:
    """Write a `PersistenceModel` to a FITS file.

    Layout:

    - **PRIMARY** (header-only): ``MODEL`` (the form's name, used to look the
      class up on read), ``FITDATE``, ``PERSVER``, ``PERPIXEL``, and the
      scalar ``diagnostics`` entries. Keys longer than 8 characters become
      HIERARCH cards which preserve them verbatim; shorter keys are uppercased
      by FITS, so the original is kept in the card comment.
    - **Model HDUs** contributed by ``model.toFitsHdus`` — ``TAU`` for the sum
      of exponentials.
    - ``ALPHA``, ``WEIGHT``: coefficients and their accumulated illumination
      weight, ``(nComponents,)`` or ``(nComponents, H, W)``.
    - ``FROZEN``: per-component flag for coefficients the data could not
      constrain.
    - ``BPMASK``: per-pixel bad-pixel flags; omitted for a global fit.

    The file is overwritten unconditionally.
    """
    path = Path(path)

    header = fits.Header()
    header["MODEL"] = (correction.model.modelName, "model form identifier")
    header["FITDATE"] = (
        _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "ISO-8601 fit timestamp",
    )
    header["PERSVER"] = (_packageVersion(), "obs_pfs version")
    header["PERPIXEL"] = (correction.isPerPixel, "coefficients vary per pixel")
    for key, value in correction.diagnostics.items():
        if isinstance(value, (int, float, bool, str)):
            if len(key) > 8:
                header["HIERARCH " + key] = (value, "")
            else:
                header[key] = (value, key)

    hdus = [fits.PrimaryHDU(header=header)]
    hdus.extend(correction.model.toFitsHdus(correction))
    hdus.append(fits.ImageHDU(data=np.asarray(correction.alpha, dtype=np.float32),
                              name="ALPHA"))
    hdus.append(fits.ImageHDU(data=np.asarray(correction.weight, dtype=np.float32),
                              name="WEIGHT"))
    frozenHdu = fits.ImageHDU(data=np.asarray(correction.frozen, dtype=np.uint8),
                              name="FROZEN")
    frozenHdu.header["COMMENT"] = "1 where the component was held, not fitted"
    hdus.append(frozenHdu)
    if correction.badPixelMask is not None:
        hdus.append(fits.ImageHDU(data=np.asarray(correction.badPixelMask, dtype=np.uint8),
                                  name="BPMASK"))

    hdul = fits.HDUList(hdus)
    for hdu in hdul[1:]:
        hdu.add_checksum()
    hdul.writeto(path, overwrite=True)


def loadFits(path: str | Path) -> PersistenceModel:
    """Read a FITS file written by :func:`saveFits`.

    Raises
    ------
    KeyError
        If the ``MODEL`` card names a form this version does not know. Failing
        is the right answer: a file written by a later model form cannot be
        interpreted by guessing.
    """
    with fits.open(path, memmap=False) as hdul:
        primary = hdul[0]
        modelName = primary.header.get("MODEL")
        if modelName not in MODEL_REGISTRY:
            raise KeyError(
                f"{path}: unknown persistence model {modelName!r}; "
                f"known forms are {sorted(MODEL_REGISTRY)}"
            )
        model = MODEL_REGISTRY[modelName].fromFitsHdus(hdul)

        alpha = np.asarray(hdul["ALPHA"].data, dtype=np.float32)
        weight = np.asarray(hdul["WEIGHT"].data, dtype=np.float32)
        frozen = np.asarray(hdul["FROZEN"].data, dtype=bool)
        badPixelMask = (np.asarray(hdul["BPMASK"].data, dtype=np.uint8)
                        if "BPMASK" in hdul else None)

        diagnostics: dict = {}
        for card in primary.header.cards:
            key = card.keyword
            if key in _RESERVED or key.startswith("NAXIS") or not key:
                continue
            if key == key.upper():
                if card.comment:
                    diagnostics[card.comment] = card.value
            else:
                diagnostics[key] = card.value

    return PersistenceModel(model=model, alpha=alpha, weight=weight,
                            badPixelMask=badPixelMask, frozen=frozen,
                            diagnostics=diagnostics)
