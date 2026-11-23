"""When the light starts in a ramp, measured from its first raw reads.

Read j samples image column x at ``read0 + (j + x/W)*frame``, so the step from
read j to read j + 1 holds ``clip(j + 1 + x/W - on, 0, 1) - clip(j + 1 + x/W -
off, 0, 1)`` of a full read's light when the light runs from ``on`` to ``off``
frames after the start of read 0 (`lightFractions`). The column at which a step
starts to brighten therefore places the light within the ramp to a few
hundredths of a frame, which no header does: `~lsst.obs.pfs.persistence.timing.
HeaderTiming` uses it to tell a ramp's read 0 from the grid point a frame away.

The steps are of raw reads, so each read and channel carries its own offset.
`columnSignals` removes it, per step, as the median of the unlit pixels of each
channel (128 image rows) within a bin of columns, and gives the median step of
the bin's lit pixels. Lit and unlit pixels are chosen from the ramp's own
reduced image, so by the light they saw over the whole exposure and not by what
the first reads do. `fitOnset` then fits one ``on`` and ``off`` to all the bins,
each with its own baseline (hot pixels, release) and plateau.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

__all__ = ("Onset", "lightFractions", "columnSignals", "fitOnset", "measureOnset", "ONSET_READS",
           "DIRTY_PLANES")

#: Reads of a ramp the onset is measured from: the light of a shutter-timed
#: ramp starts 1-3 frames after read 0, and the plateau after it fixes the level.
ONSET_READS = 9

#: ``postISRCCD`` mask planes a pixel must be clear of to be used.
DIRTY_PLANES = ("BAD", "SAT", "CR", "NO_DATA", "SUSPECT", "UNSTABLE", "RATE_UNSTABLE", "ASIC_GLITCH", "IPC",
                "LINEARITY_DEFECT", "DARK_DEFECT", "INTRP", "EDGE")

#: A bin's lit and unlit pixels: at or above, and at or below, these percentiles
#: of the reduced image over the bin's clean pixels.
_LIT_PERCENTILE = 98.0
_UNLIT_PERCENTILE = 30.0
#: Lit pixels a bin needs, and unlit ones a channel needs for its own offset.
_MIN_LIT = 100
_MIN_UNLIT = 50

#: The scan for (on, off), coarse to fine: (step in frames, half-width about the best so far).
_SCAN = ((0.1, None), (0.01, 0.15), (0.002, 0.015))
#: The shortest light, in frames, the coarse scan tries.
_SHORTEST = 0.2


@dataclass(frozen=True)
class Onset:
    """The light in a ramp's first reads.

    Attributes
    ----------
    on : `float`
        Frames from the start of read 0 to the start of the light.
    off : `float`
        Frames from the start of read 0 to its end; beyond the reads fitted
        if the light outlasts them.
    plateau : `float`
        The lit pixels' step per fully lit read, ADU (median over bins).
    rms : `float`
        The fit's residual per step and bin, ADU.
    nReads : `int`
        Reads the fit used.
    """

    on: float
    off: float
    plateau: float
    rms: float
    nReads: int


def lightFractions(on: float, off: float, nDelta: int, centres: np.ndarray) -> np.ndarray:
    """The fraction of a full read's light in each step, for each column phase.

    Parameters
    ----------
    on, off : `float`
        Frames from the start of read 0 to the start and end of the light.
    nDelta : `int`
        Steps: step j runs from read j to read j + 1.
    centres : `np.ndarray`
        ``(nBin,)`` column phases ``x/W``.

    Returns
    -------
    fractions : `np.ndarray`
        ``(nDelta, nBin)``.
    """
    edge = np.arange(nDelta)[:, None] + 1.0 + np.asarray(centres, dtype=float)[None, :]
    return np.clip(edge - on, 0.0, 1.0) - np.clip(edge - off, 0.0, 1.0)


def columnSignals(deltas: np.ndarray, reference: np.ndarray, clean: np.ndarray, nBin: int = 32,
                  channelRows: int = 128) -> np.ndarray:
    """The lit pixels' step per column bin, with each read's and channel's offset removed.

    Parameters
    ----------
    deltas : `np.ndarray`
        ``(nDelta, H, W)`` steps between successive raw reads.
    reference : `np.ndarray`
        ``(H, W)`` the ramp's reduced image: what each pixel saw over the
        exposure.
    clean : `np.ndarray`
        ``(H, W)`` bool, the pixels to use.
    nBin : `int`
        Bins of image columns (the readout direction).
    channelRows : `int`
        Image rows per readout channel.

    Returns
    -------
    signal : `np.ndarray`
        ``(nDelta, nBin)``; NaN for a bin with too few lit pixels.
    """
    nDelta, height, width = deltas.shape
    bins = (np.arange(width)*nBin)//width
    signal = np.full((nDelta, nBin), np.nan)
    for b in range(nBin):
        cols = np.flatnonzero(bins == b)
        columns = slice(cols[0], cols[-1] + 1)
        use = clean[:, columns]
        if use.sum() < _MIN_LIT:
            continue
        level = reference[:, columns]
        high, low = np.percentile(level[use], [_LIT_PERCENTILE, _UNLIT_PERCENTILE])
        lit = use & (level >= high)
        unlit = use & (level <= low)
        if lit.sum() < _MIN_LIT or not unlit.any():
            continue
        for j in range(nDelta):
            step = np.array(deltas[j][:, columns], dtype=float)
            whole = np.median(step[unlit])
            for row in range(0, height, channelRows):
                channel = slice(row, row + channelRows)
                dark = unlit[channel]
                # A channel with too few unlit pixels takes the bin's offset.
                step[channel] -= np.median(step[channel][dark]) if dark.sum() >= _MIN_UNLIT else whole
            signal[j, b] = np.median(step[lit])
    return signal


def _costs(signal: np.ndarray, centres: np.ndarray, ons: np.ndarray, offs: np.ndarray):
    """(residual sum of squares, median plateau) of each (on, off), fitting each bin's line.

    A bin's model is ``baseline + plateau*fraction``. A pair whose median
    plateau, over the bins it lights unevenly, is not positive costs infinity
    (light adds charge), as does one that lights every bin evenly.
    """
    nDelta = signal.shape[0]
    edge = np.arange(nDelta)[None, :, None] + 1.0 + centres[None, None, :]
    model = (np.clip(edge - ons[:, None, None], 0.0, 1.0) - np.clip(edge - offs[:, None, None], 0.0, 1.0))
    model = model - model.mean(axis=1, keepdims=True)
    data = signal - signal.mean(axis=0, keepdims=True)
    norm = np.sum(model*model, axis=1)
    cross = np.sum(model*data[None], axis=1)
    even = norm <= 1e-12
    plateau = np.where(even, 0.0, cross/np.where(even, 1.0, norm))
    cost = np.sum(data*data) - np.sum(plateau*cross, axis=1)
    middle = np.zeros(len(ons))
    some = ~np.all(even, axis=1)
    middle[some] = np.ma.median(np.ma.array(plateau[some], mask=even[some]), axis=1).filled(0.0)
    return np.where(middle > 0.0, cost, np.inf), middle


def fitOnset(signal: np.ndarray) -> Onset:
    """Fit when the light starts and ends to the steps of every column bin.

    Parameters
    ----------
    signal : `np.ndarray`
        ``(nDelta, nBin)`` from `columnSignals`; a bin with a NaN is skipped.

    Returns
    -------
    onset : `Onset`
        ``nReads`` is ``nDelta + 1``.

    Raises
    ------
    ValueError
        If there are fewer than three steps, or no bin has a signal.
    """
    signal = np.asarray(signal, dtype=float)
    nDelta, nBin = signal.shape
    if nDelta < 3:
        raise ValueError(f"an onset needs at least three steps between reads, got {nDelta}")
    good = np.all(np.isfinite(signal), axis=0)
    if not good.any():
        raise ValueError("no column bin has a signal to fit an onset to")
    centres = ((np.arange(nBin) + 0.5)/nBin)[good]
    data = signal[:, good]

    best = None
    for step, span in _SCAN:
        if best is None:
            ons, offs = np.meshgrid(np.arange(0.0, nDelta, step),
                                    np.arange(_SHORTEST, nDelta + 1.5 + 2*step, 2*step), indexing="ij")
        else:
            ons, offs = np.meshgrid(np.arange(best[1] - span, best[1] + span, step),
                                    np.arange(best[2] - span, best[2] + span, step), indexing="ij")
        keep = offs >= ons + (_SHORTEST if best is None else step)
        ons, offs = ons[keep], offs[keep]
        costs, plateaus = _costs(data, centres, ons, offs)
        i = int(np.argmin(costs))
        if best is None or costs[i] < best[0]:
            best = (float(costs[i]), float(ons[i]), float(offs[i]), float(plateaus[i]))
    cost, on, off, plateau = best
    if not np.isfinite(cost):
        # No (on, off) has a positive plateau: the reads hold no onset. Report the flat fit.
        centred = data - data.mean(axis=0, keepdims=True)
        return Onset(on=0.0, off=float(nDelta + 1.5), plateau=0.0,
                     rms=float(np.sqrt(np.mean(centred*centred))), nReads=nDelta + 1)
    return Onset(on=on, off=off, plateau=plateau, rms=float(np.sqrt(max(cost, 0.0)/data.size)),
                 nReads=nDelta + 1)


def measureOnset(reads: np.ndarray, reference: np.ndarray, clean: np.ndarray, nBin: int = 32,
                 channelRows: int = 128) -> Optional[Onset]:
    """The light's start and end from a ramp's first raw reads.

    Parameters
    ----------
    reads : `np.ndarray`
        ``(nRead, H, W)`` the ramp's first raw reads, from read 0, as images
        (readout along x).
    reference : `np.ndarray`
        ``(H, W)`` the ramp's reduced image.
    clean : `np.ndarray`
        ``(H, W)`` bool, the pixels to use.
    nBin, channelRows : `int`
        As for `columnSignals`.

    Returns
    -------
    onset : `Onset` or `None`
        `None` if no column bin has lit pixels enough.
    """
    signal = columnSignals(np.diff(np.asarray(reads), axis=0), reference, clean, nBin=nBin,
                           channelRows=channelRows)
    if not np.all(np.isfinite(signal), axis=0).any():
        return None
    return fitOnset(signal)
