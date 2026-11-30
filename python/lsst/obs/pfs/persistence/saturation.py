"""A lower-bound dose for saturated pixels, from the raw reads before they saturated.

ISR flags a pixel SAT when any read of its ramp is above the top of the
linearity calib's fitted range (``fitMax``), and interpolates over it: the
``postISRCCD`` value there is not a measurement, and for a bright star it is
several times too low. The raw reads before the pixel left the range do hold
its rate.

`measureSaturation` takes a ladder of reads (`readLadder`: 1, 2, 4, ... and the
last), each less read 0, at the SAT pixels only: their charge, linearised,
while within the range. Read 0's reference-pixel offsets and the dark are left
in, which costs tens of ADU against 1e4 or more. Nothing here depends on when
the light was on, so the result is kept (`SaturationReads`) and reused.

`lowerBound` then gives each pixel ``max(rate x light, top)``: the rate between
two reads within the range and after the light started (or over the light
before a single such read), taken over the light's seconds in the ramp, and
never less than the charge at the top of the range, which a SAT pixel reached
by definition. A pixel above the range from its first lit read gets the top.
Read k samples image column x at ``(k + x/W)*frame`` after read 0 starts
(`~lsst.obs.pfs.raw.PfsRaw.readTime`).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Tuple

import numpy as np

from .state import SECONDS_PER_DAY

__all__ = ("SaturationReads", "readLadder", "measureSaturation", "lowerBound")


def readLadder(nRead: int) -> Tuple[int, ...]:
    """The reads a ramp of ``nRead`` is sampled at: 1, 2, 4, ... and the last (0-indexed)."""
    if nRead < 2:
        raise ValueError(f"a ramp needs at least two reads, got {nRead}")
    reads = [1]
    while 2*reads[-1] < nRead - 1:
        reads.append(2*reads[-1])
    if reads[-1] != nRead - 1:
        reads.append(nRead - 1)
    return tuple(reads)


@dataclass(frozen=True)
class SaturationReads:
    """What a ramp's raw reads hold at its SAT pixels.

    Attributes
    ----------
    y, x : `np.ndarray`
        ``(nPixel,)`` image row and column of each pixel.
    reads : `np.ndarray`
        ``(nLadder,)`` the reads sampled, 0-indexed, ascending.
    charge : `np.ndarray`
        ``(nLadder, nPixel)`` float32, e-: each read less read 0, linearised.
    unsaturated : `np.ndarray`
        ``(nLadder, nPixel)`` bool: this read and every earlier one sampled
        are within the linearity range.
    top : `np.ndarray`
        ``(nPixel,)`` float32, e-: the charge at the top of the range.
    nRead : `int`
        Reads in the ramp.
    width : `int`
        Image width, for the column phase of a read.
    """

    y: np.ndarray
    x: np.ndarray
    reads: np.ndarray
    charge: np.ndarray
    unsaturated: np.ndarray
    top: np.ndarray
    nRead: int
    width: int

    def __len__(self) -> int:
        return len(self.y)


def measureSaturation(readImage: Callable[[int], np.ndarray], saturated: np.ndarray, fitMax: np.ndarray,
                      linearise: Callable[[np.ndarray], np.ndarray], gain: float,
                      nRead: int) -> SaturationReads:
    """The ladder of raw reads at a ramp's saturated pixels.

    Parameters
    ----------
    readImage : callable
        ``readImage(k)`` gives raw read k (0-indexed) as an ``(H, W)`` image, ADU.
    saturated : `np.ndarray`
        ``(H, W)`` bool, the pixels ISR flagged SAT.
    fitMax : `np.ndarray`
        ``(H, W)`` the top of the linearity range, ADU above read 0.
    linearise : callable
        ``linearise(frame)`` linearises an ``(H, W)`` frame of ADU above read 0.
    gain : `float`
        e- per ADU.
    nRead : `int`
        Reads in the ramp.

    Returns
    -------
    reads : `SaturationReads`
    """
    saturated = np.asarray(saturated, dtype=bool)
    ys, xs = np.nonzero(saturated)
    ladder = readLadder(nRead)
    charge = np.zeros((len(ladder), len(ys)), dtype=np.float32)
    within = np.zeros((len(ladder), len(ys)), dtype=bool)
    limit = np.asarray(fitMax)[ys, xs]
    top = np.asarray(gain*np.asarray(linearise(np.asarray(fitMax, dtype=np.float32)))[ys, xs],
                     dtype=np.float32)
    if len(ys):
        zero = np.asarray(readImage(0), dtype=np.float32)
        for i, k in enumerate(ladder):
            frame = np.asarray(readImage(k), dtype=np.float32) - zero
            within[i] = frame[ys, xs] <= limit
            charge[i] = gain*np.asarray(linearise(frame))[ys, xs]
    unsaturated = np.logical_and.accumulate(within, axis=0)
    return SaturationReads(y=ys, x=xs, reads=np.asarray(ladder, dtype=int), charge=charge,
                           unsaturated=unsaturated, top=top, nRead=int(nRead), width=saturated.shape[1])


def _overlap(lo: np.ndarray, hi: np.ndarray, on: float, off: float) -> np.ndarray:
    """Seconds ``[lo, hi]`` shares with ``[on, off]``."""
    return np.clip(np.minimum(hi, off) - np.maximum(lo, on), 0.0, None)


def lowerBound(reads: SaturationReads, read0: float, frame: float, start: float,
               duration: float) -> np.ndarray:
    """The lower-bound dose of each saturated pixel.

    Parameters
    ----------
    reads : `SaturationReads`
        From `measureSaturation`.
    read0 : `float`
        MJD read 0 started, on the camera's clock.
    frame : `float`
        The true frame, s.
    start : `float`
        MJD the light started.
    duration : `float`
        Seconds of light.

    Returns
    -------
    bound : `np.ndarray`
        ``(nPixel,)`` float32, e-.
    """
    nPixel = len(reads)
    top = np.asarray(reads.top, dtype=float)
    if nPixel == 0:
        return np.zeros(0, dtype=np.float32)
    on = (start - read0)*SECONDS_PER_DAY
    off = on + duration
    phase = np.asarray(reads.x, dtype=float)/reads.width
    # Read 0 heads the ladder: no charge, and always within the range.
    numbers = np.concatenate([[0], np.asarray(reads.reads, dtype=float)])
    times = (numbers[:, None] + phase[None, :])*frame
    charge = np.concatenate([np.zeros((1, nPixel)), np.asarray(reads.charge, dtype=float)])
    usable = np.concatenate([np.ones((1, nPixel), dtype=bool), np.asarray(reads.unsaturated, dtype=bool)])
    pixel = np.arange(nPixel)

    last = usable.sum(axis=0) - 1
    # The earliest usable read after the light started, if it is before the last; else read 0.
    lit = usable & (times >= on) & (np.arange(len(numbers))[:, None] < last[None, :])
    first = np.where(lit.any(axis=0), np.argmax(lit, axis=0), 0)

    seconds = _overlap(times[first, pixel], times[last, pixel], on, off)
    gained = charge[last, pixel] - charge[first, pixel]
    light = _overlap(times[0], (reads.nRead - 1 + phase)*frame, on, off)
    measured = (last > 0) & (seconds > 0.0)
    rate = np.where(measured, gained/np.where(measured, seconds, 1.0), 0.0)
    return np.asarray(np.maximum(rate*light, top), dtype=np.float32)
