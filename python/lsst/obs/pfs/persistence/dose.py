"""Doses: the charge a read-out exposure collected, from its ``postISRCCD``.

NIR ISR never flat-fields, so a ``postISRCCD`` image is the collected charge,
e-. ISR stamps the reads it used and how it combined them (``H4READ0``,
``H4READ1``, ``H4UTRWT``), so the release a state predicts over exactly those
reads can be taken off the dose (`~lsst.obs.pfs.persistence.engine.Exposure`
with a ``ramp``): the same quantity the correction subtracts. A dose does not
know when its ramp's read 0 started on the camera's clock; `Dose.ramp` is
given that time.

A hidden exposure (exposed on other arms, never read on n) captures at the
camera's idle efficiency, `IDLE_EFFICIENCY`, relative to a read-out one.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Sequence, Tuple

import numpy as np

from ..raw import trueFrameTime
from .engine import RampReads

__all__ = ("DOSE_MASK_PLANES", "IDLE_EFFICIENCY", "Dose")

#: ``postISRCCD`` mask planes where a dose is unusable: the model is not
#: advanced there and the state is flagged. ``RATE_UNSTABLE`` is not one: it
#: marks ramps tilted by release, which is signal.
DOSE_MASK_PLANES = ("BAD", "SAT", "CR", "NO_DATA")

#: Capture efficiency of an exposure a camera does not read, relative to a
#: read-out one, by spectrograph (the hidden-dose policy).
IDLE_EFFICIENCY = {1: 0.87, 2: 0.65, 3: 0.53, 4: 0.73}


def _card(metadata, key: str, visit):
    value = metadata.get(key)
    if value is None:
        raise RuntimeError(f"visit {visit}: no {key} card; which reads ISR used is unknown")
    return value


@dataclass(frozen=True)
class Dose:
    """The charge a read-out exposure collected, and the reads that formed it.

    Attributes
    ----------
    visit : `int`
        Visit number.
    charge : `np.ndarray`
        ``(H, W)`` float32, e-.
    mask : `np.ndarray`
        ``(H, W)`` bool, True where the dose is unusable (`DOSE_MASK_PLANES`).
    reads : `tuple` [`int`]
        The reads the estimator used: ``r0 + 1 .. r1`` for UTR (ISR's cube is
        anchored at read ``r0``), ``(r0, r1)`` for CDS.
    estimator : `str`
        ``"utr"`` or ``"cds"``.
    frame : `float`
        The true frame, s.
    """

    visit: int
    charge: np.ndarray
    mask: np.ndarray
    reads: Tuple[int, ...]
    estimator: str
    frame: float

    @classmethod
    def fromExposure(cls, exposure, maskPlanes: Sequence[str] = DOSE_MASK_PLANES) -> "Dose":
        """The dose in a ``postISRCCD``.

        Raises
        ------
        RuntimeError
            If the header lacks the cards giving the reads ISR used or the
            frame.
        """
        metadata = exposure.getMetadata()
        visit = metadata.get("W_VISIT")
        r0 = int(_card(metadata, "H4READ0", visit))
        r1 = int(_card(metadata, "H4READ1", visit))
        utr = bool(_card(metadata, "H4UTRWT", visit))
        reads = tuple(range(r0 + 1, r1 + 1)) if utr else (r0, r1)
        frame = trueFrameTime(metadata, f"the postISRCCD of visit {visit}")
        mask = exposure.mask
        planes = [plane for plane in maskPlanes if plane in mask.getMaskPlaneDict()]
        unusable = (mask.array & mask.getPlaneBitMask(planes)) != 0
        return cls(visit=int(visit), charge=np.asarray(exposure.image.array, dtype=np.float32),
                   mask=unusable, reads=reads, estimator="utr" if utr else "cds", frame=frame)

    @property
    def shape(self) -> Tuple[int, int]:
        return self.charge.shape

    def ramp(self, read0: float) -> RampReads:
        """The reads that formed this dose, with read 0 starting at ``read0`` (MJD)."""
        return RampReads(read0=read0, frame=self.frame, reads=self.reads, estimator=self.estimator,
                         width=self.shape[1])

    def scaled(self, factor: float) -> "Dose":
        """This dose times ``factor`` (e.g. a template for a hidden exposure)."""
        return replace(self, charge=np.asarray(factor*self.charge, dtype=np.float32))
