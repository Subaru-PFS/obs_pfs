"""Doses: the charge a read-out exposure collected, from its ``postISRCCD``.

NIR ISR never flat-fields, so a ``postISRCCD`` image is the collected charge,
e-. ISR stamps the reads it used and how it combined them (``H4READ0``,
``H4READ1``, ``H4UTRWT``), so the release a state predicts over exactly those
reads can be taken off the dose (`~lsst.obs.pfs.persistence.engine.Exposure`
with a ``ramp``): the same quantity the correction subtracts. A dose does not
know when its ramp's read 0 started on the camera's clock; `Dose.ramp` is
given that time.

A pixel BAD in one ramp only (a flag raised by the readout, an ASIC glitch
or telegraph noise, or a cosmic ray, whose value ISR replaces) still saw the
light its neighbours saw: `Dose.withFill` gives it the charge interpolated
along the trace (image y) from the nearest usable pixels above and below. The
camera's static BAD set (defects), and pixels with no usable value (SAT,
NO_DATA), stay masked.

A hidden exposure (exposed on other arms, never read on n) captures at the
camera's idle efficiency, `IDLE_EFFICIENCY`, relative to a read-out one.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Optional, Sequence, Tuple

import numpy as np

from ..raw import trueFrameTime
from .engine import RampReads

__all__ = ("DOSE_MASK_PLANES", "UNFILLABLE_PLANES", "MAX_FILL_GAP", "MAX_ONE_OFF_FRACTION",
           "IDLE_EFFICIENCY", "Dose")

#: ``postISRCCD`` mask planes where a pixel's own value is not its dose.
#: ``RATE_UNSTABLE`` is not one: it marks ramps tilted by release, which is
#: signal.
DOSE_MASK_PLANES = ("BAD", "SAT", "CR", "NO_DATA")
#: Planes whose pixels are never filled: no estimate of their light is safe.
UNFILLABLE_PLANES = ("SAT", "NO_DATA")
#: The longest run of masked pixels along the trace that is filled.
MAX_FILL_GAP = 4
#: The largest fraction of a frame BAD beyond the static set that a dose may
#: carry before it is refused (typically 0.02-0.5%).
MAX_ONE_OFF_FRACTION = 0.02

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
        ``(H, W)`` bool, True where the dose is unusable: not illuminated.
    reads : `tuple` [`int`]
        The reads the estimator used: ``r0 + 1 .. r1`` for UTR (ISR's cube is
        anchored at read ``r0``), ``(r0, r1)`` for CDS.
    estimator : `str`
        ``"utr"`` or ``"cds"``.
    frame : `float`
        The true frame, s.
    fillable : `np.ndarray`, optional
        ``(H, W)`` bool, True where a masked pixel may be filled (BAD or CR,
        not `UNFILLABLE_PLANES`); `None` if not known.
    filled : `np.ndarray`, optional
        ``(H, W)`` bool, True where the charge was filled (`withFill`).
    """

    visit: int
    charge: np.ndarray
    mask: np.ndarray
    reads: Tuple[int, ...]
    estimator: str
    frame: float
    fillable: Optional[np.ndarray] = None
    filled: Optional[np.ndarray] = None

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
        unusable = _planes(mask, maskPlanes)
        fillable = unusable & ~_planes(mask, UNFILLABLE_PLANES)
        return cls(visit=int(visit), charge=np.asarray(exposure.image.array, dtype=np.float32),
                   mask=unusable, reads=reads, estimator="utr" if utr else "cds", frame=frame,
                   fillable=fillable)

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

    def oneOffFraction(self, static: np.ndarray) -> float:
        """The fraction of the frame fillable here but not in ``static``, the camera's static set."""
        return float(np.mean(self.fillable & ~static))

    def withFill(self, static: np.ndarray, maxGap: int = MAX_FILL_GAP) -> "Dose":
        """This dose with its pixels BAD in this ramp only filled along the trace.

        A fillable pixel not in ``static`` gets the charge interpolated
        linearly between the nearest usable pixels above and below it in its
        image column, if the run of unusable pixels between them is at most
        ``maxGap`` long; it is then no longer masked, and is ``filled``.
        Pixels in ``static``, unfillable ones, longer runs and runs reaching
        the frame's edge stay masked.
        """
        target = self.fillable & ~static
        good = ~self.mask
        height = self.shape[0]
        rows = np.arange(height, dtype=np.int32)[:, np.newaxis]
        above = np.maximum.accumulate(np.where(good, rows, -1), axis=0)
        below = np.minimum.accumulate(np.where(good, rows, height)[::-1], axis=0)[::-1]
        fill = target & (above >= 0) & (below < height) & (below - above - 1 <= maxGap)
        charge = self.charge.copy()
        if fill.any():
            ys, xs = np.nonzero(fill)
            lo, hi = above[ys, xs], below[ys, xs]
            weight = (ys - lo)/(hi - lo)
            charge[ys, xs] = (1.0 - weight)*self.charge[lo, xs] + weight*self.charge[hi, xs]
        return replace(self, charge=charge, mask=self.mask & ~fill, filled=fill)


def _planes(mask, names: Sequence[str]) -> np.ndarray:
    """Where ``mask`` has any of the planes ``names`` (those it defines)."""
    planes = [plane for plane in names if plane in mask.getMaskPlaneDict()]
    return (mask.array & mask.getPlaneBitMask(planes)) != 0
