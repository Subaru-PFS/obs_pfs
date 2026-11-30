"""The persistence engine: carry a trap state through events, predict release.

A detector's history is a time-ordered list of events on its camera's clock:

- `Exposure`: illumination delivering a dose; read out (measured) or hidden
  (templated or zero), at a capture efficiency;
- `Idle`: time passing in the dark (also implied between any two events);
- `Reset`: a reset of the array, which a model may act on;
- `Interrupt`: a warm-up (the traps empty) or a leak (the state is no longer
  reliable).

Decay is the engine's: every class decays as ``exp(-dt/tau)`` and releases
``m (1 - exp(-dt/tau))`` over ``dt``. Illumination is the model's
(`~lsst.obs.pfs.persistence.models.PersistenceModelForm.illuminate`).

A measured dose is the charge a ramp collected, which includes release from
earlier exposures. The engine predicts that release from the state at the
ramp's read 0 exactly as the correction does (same reads, same estimator,
per column phase) and passes only the remainder to the model, so the doses
stay model-independent.

ISR forms an image from a ramp as either a UTR fit or a CDS difference. Both
are linear in the cumulative charge at the reads, so the release image of a
state over a ramp is ``sum_class trapped * G(column)``, with a kernel ``G``
(`rampImageKernel`) computed once per ramp.

Everything is pixel-local, so the frame is processed in bands of rows, on
several threads if asked (numpy releases the GIL in the array work), with
results identical to the whole frame on one thread.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from typing import Callable, Iterable, Mapping, Optional, Tuple, Union

import numpy as np

from .grids import expandParameters
from .models import ModelFormBase
from .state import DOSE_SOURCES, SECONDS_PER_DAY, IntegratedVisit, PersistenceState

__all__ = ("FLAG_DOSE_MASKED", "FLAG_UNMODELLED", "FLAG_DOSE_INVALID", "FLAG_DOSE_FILLED", "FLAG_DOSE_BOUND",
           "ESTIMATORS",
           "RampReads", "Exposure", "Idle", "Reset", "Interrupt", "Event", "utrWeights",
           "rampImage", "predict", "rampImageKernel", "advance", "DEFAULT_BAND_ROWS")

#: State flag: a dose pixel was masked (the camera's static BAD set, SAT, NO_DATA,
#: or a BAD run too long to fill), so it was not illuminated.
FLAG_DOSE_MASKED = 1
#: State flag: a model parameter is NaN (no value, e.g. a `LabelGrid` pixel in no
#: group) or the model is BAD here, so it was not illuminated. Infinite values are
#: values (e.g. no saturation).
FLAG_UNMODELLED = 2
#: State flag: a dose pixel was not finite, so it was not illuminated.
FLAG_DOSE_INVALID = 4
#: State flag: a dose pixel was BAD in that ramp only and its charge was filled
#: from its neighbours along the trace; it was illuminated with that estimate.
FLAG_DOSE_FILLED = 8
#: State flag: a dose pixel saturated, and its charge was a lower bound from the reads
#: before it did; it was illuminated with that bound.
FLAG_DOSE_BOUND = 16

#: How ISR forms an image from a ramp's reads.
ESTIMATORS = ("utr", "cds")

#: Rows per band unless the caller says otherwise: small bands stay in cache (16 rows
#: is ~2x faster than 256 for both SUMEXP and TRAP).
DEFAULT_BAND_ROWS = 16

#: Events may precede the state by this much (days) and still count as at
#: its time: float MJDs carry ~1 us of absolute precision.
_TIME_TOLERANCE = 1.0e-9


def utrWeights(nRead: int) -> np.ndarray:
    """UTR read weights for ``nRead`` equally spaced reads (RHL Eq. 4.24).

    The same weights as `PfsIsrTask.calcUTRWeights`: applied to cumulative
    reads they give the rate per read.
    """
    if nRead < 2:
        raise ValueError(f"UTR needs at least 2 reads, got {nRead}")
    k = np.arange(nRead, dtype=float)
    n = float(nRead)
    return (12.0*k - 6.0*(n - 1.0))/(n*(n*n - 1.0))


def rampImage(cumulative: np.ndarray, estimator: str) -> np.ndarray:
    """The image ISR forms from cumulative charge at a ramp's reads.

    Parameters
    ----------
    cumulative : `np.ndarray`
        ``(..., nRead)`` cumulative charge at the reads the estimator uses.
    estimator : `str`
        ``"utr"``: the UTR rate per read times ``nRead - 1``; ``"cds"``: the
        last read minus the first.
    """
    if estimator == "utr":
        return np.tensordot(cumulative, utrWeights(cumulative.shape[-1]), axes=([-1], [0])) \
            * (cumulative.shape[-1] - 1)
    if estimator == "cds":
        return cumulative[..., -1] - cumulative[..., 0]
    raise ValueError(f"estimator must be one of {ESTIMATORS}, got {estimator!r}")


@dataclass(frozen=True)
class RampReads:
    """The reads of a ramp that formed an image, and when they were taken.

    Read ``k`` samples image column ``x`` at ``read0 + (k + x/width)*frame``
    (`lsst.obs.pfs.raw.PfsRaw.readTime`).

    Attributes
    ----------
    read0 : `float`
        MJD at which read 0 starts, on the camera's clock.
    frame : `float`
        The true frame, s.
    reads : `tuple` [`int`]
        The reads the estimator uses, ascending: for ISR's UTR, reads
        ``r0 + 1 .. r1``; for CDS, ``(r0, r1)``.
    estimator : `str`
        One of `ESTIMATORS`.
    width : `int`
        Image width, pixels.
    """

    read0: float
    frame: float
    reads: Tuple[int, ...]
    estimator: str
    width: int = 4096

    def __post_init__(self) -> None:
        reads = tuple(int(r) for r in self.reads)
        object.__setattr__(self, "reads", reads)
        if self.estimator not in ESTIMATORS:
            raise ValueError(f"estimator must be one of {ESTIMATORS}, got {self.estimator!r}")
        if self.estimator == "cds" and len(reads) != 2:
            raise ValueError(f"CDS uses two reads, got {reads}")
        if len(reads) < 2 or reads[0] < 0 or np.any(np.diff(reads) <= 0):
            raise ValueError(f"reads must be at least two ascending indices, got {reads}")
        if not self.frame > 0.0:
            raise ValueError(f"frame must be positive, got {self.frame}")

    def readTimes(self, fromMjd: Optional[float] = None) -> np.ndarray:
        """``(nRead, width)`` seconds from ``fromMjd`` (default: read 0's start)."""
        offset = 0.0 if fromMjd is None else (self.read0 - fromMjd)*SECONDS_PER_DAY
        phase = np.arange(self.width, dtype=float)/self.width
        return (np.asarray(self.reads, dtype=float)[:, None] + phase[None, :])*self.frame + offset


def predict(trapped: np.ndarray, tau: np.ndarray, times: np.ndarray) -> np.ndarray:
    """Cumulative release in the dark from the state's time to each of ``times``.

    Parameters
    ----------
    trapped : `np.ndarray`
        ``(nClass, ...)`` trapped charge, e-; with per-column ``times`` the
        last axis is image columns.
    tau : `np.ndarray`
        ``(nClass,)`` s.
    times : `np.ndarray`
        ``(nRead,)`` seconds from the state's time, or ``(nRead, W)`` per
        image column.

    Returns
    -------
    cumulative : `np.ndarray`
        ``trapped.shape[1:] + (nRead,)``, e-.
    """
    times = np.asarray(times, dtype=float)
    tau = np.asarray(tau, dtype=float)
    if times.ndim == 1:
        kernel = -np.expm1(-times[None, :]/tau[:, None])                 # (nClass, nRead)
        return np.einsum("c...,ck->...k", trapped, kernel)
    kernel = -np.expm1(-times[None, :, :]/tau[:, None, None])            # (nClass, nRead, W)
    return np.einsum("c...x,ckx->...xk", trapped, kernel)


def rampImageKernel(tau: np.ndarray, ramp: RampReads, fromMjd: float) -> np.ndarray:
    """``G`` with the release image of a state over a ramp = ``sum_c trapped[c] * G[c]``.

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nClass,)`` s.
    ramp : `RampReads`
        The reads and estimator.
    fromMjd : `float`
        The time the state is valid at; it decays in the dark from there.

    Returns
    -------
    kernel : `np.ndarray`
        ``(nClass, ramp.width)``.
    """
    times = ramp.readTimes(fromMjd)
    if np.any(times < -_TIME_TOLERANCE*SECONDS_PER_DAY):
        raise ValueError("the ramp's reads precede the state")
    times = np.maximum(times, 0.0)
    cumulative = -np.expm1(-times[None, :, :]/np.asarray(tau, dtype=float)[:, None, None])
    return rampImage(np.moveaxis(cumulative, 1, -1), ramp.estimator)


@dataclass
class Exposure:
    """Illumination delivering a dose.

    Attributes
    ----------
    visit : `int`
        Visit number.
    start : `float`
        MJD the illumination starts, on the camera's clock.
    duration : `float`
        Seconds of illumination, constant over the window.
    charge : `np.ndarray` or `None`
        ``(H, W)`` dose, e-: for a measured dose the image ISR formed from
        ``ramp``. `None` for a zero dose.
    source : `str`
        One of `DOSE_SOURCES`.
    efficiency : `float`
        Capture efficiency relative to a read-out exposure: 1 when read out,
        the camera's idle capture efficiency when hidden.
    ramp : `RampReads`, optional
        How a measured dose was formed; the release predicted over these
        reads is removed from it. `None` takes the dose as new light.
    mask : `np.ndarray`, optional
        ``(H, W)`` bool, True where the dose is unusable: not illuminated,
        flagged `FLAG_DOSE_MASKED`.
    filled : `np.ndarray`, optional
        ``(H, W)`` bool, True where the charge is an estimate filled from the
        pixel's neighbours: illuminated, flagged `FLAG_DOSE_FILLED`.
    bounded : `np.ndarray`, optional
        ``(H, W)`` bool, True where the pixel saturated and the charge is a
        lower bound: illuminated, flagged `FLAG_DOSE_BOUND`.
    """

    visit: int
    start: float
    duration: float
    charge: Optional[np.ndarray]
    source: str
    efficiency: float = 1.0
    ramp: Optional[RampReads] = None
    mask: Optional[np.ndarray] = None
    filled: Optional[np.ndarray] = None
    bounded: Optional[np.ndarray] = None

    def __post_init__(self) -> None:
        if self.source not in DOSE_SOURCES:
            raise ValueError(f"source must be one of {DOSE_SOURCES}, got {self.source!r}")
        if self.charge is None and self.source != "zero":
            raise ValueError(f"a {self.source} dose needs a charge image")
        if self.duration < 0.0:
            raise ValueError(f"duration must not be negative, got {self.duration}")
        if not self.efficiency >= 0.0:
            raise ValueError(f"efficiency must not be negative, got {self.efficiency}")
        if self.ramp is not None and self.ramp.read0 > self.start + _TIME_TOLERANCE:
            raise ValueError(f"visit {self.visit}: the illumination starts before read 0")

    @property
    def time(self) -> float:
        """When the event begins: read 0 for a measured dose, else the illumination."""
        return self.start if self.ramp is None else min(self.start, self.ramp.read0)


@dataclass
class Idle:
    """Time in the dark: the traps decay, and the release is flushed."""

    start: float
    duration: float

    @property
    def time(self) -> float:
        return self.start


@dataclass
class Reset:
    """A reset of the array, e.g. the reset frame at a ramp's start."""

    time: float
    kind: str = "ramp"


#: Interrupt kinds: a warm-up empties the traps; a leak makes the state unreliable.
INTERRUPT_KINDS = ("warmup", "start", "leak")


@dataclass
class Interrupt:
    """An event the model does not describe."""

    time: float
    kind: str

    def __post_init__(self) -> None:
        if self.kind not in INTERRUPT_KINDS:
            raise ValueError(f"interrupt kind must be one of {INTERRUPT_KINDS}, got {self.kind!r}")


Event = Union[Exposure, Idle, Reset, Interrupt]


def advance(state: PersistenceState, model, events: Iterable[Event], until: float,
            bandRows: int = DEFAULT_BAND_ROWS, threads: int = 1) -> PersistenceState:
    """Carry a state through events to a later time.

    Parameters
    ----------
    state : `PersistenceState`
        The starting state; not modified.
    model : `~lsst.obs.pfs.persistence.types.PersistenceModel`
        The model; its form's classes must be the state's.
    events : iterable of `Exposure`, `Idle`, `Reset`, `Interrupt`
        Taken in time order; none may precede the state.
    until : `float`
        MJD to carry the state to, after every event.
    bandRows : `int`
        Rows per band; the result does not depend on it.
    threads : `int`
        Bands processed at once; the result does not depend on it.

    Returns
    -------
    state : `PersistenceState`
        At ``until``, with the integrated visits appended and flags set.
    """
    form = model.form
    if not np.array_equal(np.asarray(form.tau, dtype=float), state.tau):
        raise ValueError(f"the model's classes {form.tau} are not the state's {state.tau}")
    if model.badPixelMask is not None and model.badPixelMask.shape != state.shape:
        raise ValueError(f"model BAD mask is {model.badPixelMask.shape}, the state {state.shape}")
    ordered = sorted(events, key=lambda event: event.time)
    if ordered and ordered[0].time < state.mjd - _TIME_TOLERANCE:
        raise ValueError(f"an event at MJD {ordered[0].time} precedes the state at {state.mjd}")
    if bandRows < 1 or threads < 1:
        raise ValueError(f"bandRows and threads must be positive, got {bandRows}, {threads}")

    out = state.copy()
    for event in ordered:
        _decayTo(out, event.time)
        if isinstance(event, Exposure):
            _expose(out, model, event, bandRows, threads)
        elif isinstance(event, Idle):
            _decayTo(out, event.start + event.duration/SECONDS_PER_DAY)
        elif isinstance(event, Reset):
            _reset(out, model, event, bandRows, threads)
        elif isinstance(event, Interrupt):
            _interrupt(out, event)
        else:
            raise TypeError(f"unknown event {event!r}")
    _decayTo(out, until)
    return out


def _bands(height: int, bandRows: int) -> Iterable[slice]:
    for start in range(0, height, bandRows):
        yield slice(start, min(start + bandRows, height))


def _forBands(height: int, bandRows: int, threads: int, work: Callable[[slice], None]) -> None:
    """``work`` on every band of rows; bands touch disjoint rows, so any order is safe."""
    bands = list(_bands(height, bandRows))
    if threads == 1 or len(bands) == 1:
        for rows in bands:
            work(rows)
        return
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for _ in pool.map(work, bands):
            pass


def _decayFactor(tau: np.ndarray, dt: float) -> np.ndarray:
    return np.exp(-dt/tau)[:, None, None]


def _decayTo(state: PersistenceState, mjd: float) -> None:
    """Decay ``state`` in place in the dark to ``mjd``."""
    dt = (mjd - state.mjd)*SECONDS_PER_DAY
    if dt < -_TIME_TOLERANCE*SECONDS_PER_DAY:
        raise ValueError(f"cannot decay backwards: state at MJD {state.mjd}, asked for {mjd}")
    if dt > 0.0:
        state.trapped *= _decayFactor(state.tau, dt)
    state.mjd = max(state.mjd, mjd)


def _unmodelled(model, params: Mapping[str, np.ndarray], rows: slice, shape: Tuple[int, int]
                ) -> np.ndarray:
    """``(nRows, W)`` True where a parameter has no value (NaN) or the model is BAD."""
    bad = np.zeros((rows.stop - rows.start, shape[1]), dtype=bool)
    for values in params.values():
        bad |= np.isnan(values).reshape((-1,) + bad.shape).any(axis=0)
    if model.badPixelMask is not None:
        bad |= model.badPixelMask[rows] != 0
    return bad


def _onPixels(function, trapped: np.ndarray, params: Mapping[str, np.ndarray],
              use: np.ndarray, *images: np.ndarray) -> np.ndarray:
    """``function`` on the pixels where ``use`` is True, gathered into one row.

    Forms are pixel-local, so a pixel gets the same result in a row of
    gathered pixels as in its band, and parameters undefined elsewhere never
    reach the form. A boolean gather leaves any leading axis innermost in
    memory, which slows the forms several times, so they get C-ordered copies.

    Returns
    -------
    trapped : `np.ndarray`
        ``(nClass, use.sum())``.
    """
    gathered = {name: np.ascontiguousarray(values[..., use][..., None, :])
                for name, values in params.items()}
    rows = [np.ascontiguousarray(image[use][None, :]) for image in images]
    return function(np.ascontiguousarray(trapped[:, use][:, None, :]), *rows, gathered)[:, 0, :]


def _expose(state: PersistenceState, model, event: Exposure, bandRows: int, threads: int) -> None:
    form = model.form
    tau = state.tau
    shape = state.shape
    end = event.start + event.duration/SECONDS_PER_DAY
    if event.charge is None:
        _decayTo(state, end)
        state.visits.append(IntegratedVisit(event.visit, event.source))
        return
    if event.charge.shape != shape:
        raise ValueError(f"visit {event.visit}: dose is {event.charge.shape}, the state {shape}")
    for name in ("mask", "filled", "bounded"):
        plane = getattr(event, name)
        if plane is not None and plane.shape != shape:
            raise ValueError(f"visit {event.visit}: {name} is {plane.shape}, the state {shape}")

    kernel = None if event.ramp is None else rampImageKernel(tau, event.ramp, state.mjd)
    toStart = _decayFactor(tau, (event.start - state.mjd)*SECONDS_PER_DAY)
    overExposure = _decayFactor(tau, event.duration)

    def illuminate(t, light, p):
        return form.illuminate(t, light, event.duration, p)

    def work(rows: slice) -> None:
        trapped = np.asarray(state.trapped[:, rows], dtype=float)
        illumination = np.asarray(event.charge[rows], dtype=float)
        if kernel is not None:
            illumination = illumination - np.einsum("cyx,cx->yx", trapped, kernel)
        trapped *= toStart

        invalid = ~np.isfinite(illumination)
        masked = np.zeros_like(invalid) if event.mask is None else np.asarray(event.mask[rows], dtype=bool)
        params = expandParameters(form.parameters, shape, rows)
        unmodelled = _unmodelled(model, params, rows, shape)
        use = ~(invalid | masked | unmodelled)
        illumination = event.efficiency*np.where(use, np.maximum(np.where(invalid, 0.0, illumination),
                                                                 0.0), 0.0)

        result = trapped*overExposure
        if use.any():
            result[:, use] = _onPixels(illuminate, trapped, params, use, illumination)
        state.trapped[:, rows] = result
        flags = state.flags[rows]
        flags[invalid] |= FLAG_DOSE_INVALID
        flags[masked] |= FLAG_DOSE_MASKED
        flags[unmodelled] |= FLAG_UNMODELLED
        if event.filled is not None:
            flags[np.asarray(event.filled[rows], dtype=bool)] |= FLAG_DOSE_FILLED
        if event.bounded is not None:
            flags[np.asarray(event.bounded[rows], dtype=bool)] |= FLAG_DOSE_BOUND

    _forBands(shape[0], bandRows, threads, work)
    state.mjd = end
    state.visits.append(IntegratedVisit(event.visit, event.source))


def _reset(state: PersistenceState, model, event: Reset, bandRows: int, threads: int) -> None:
    form = model.form
    # The base form's reset is the identity; skip the parameter expansion.
    if type(form).reset is ModelFormBase.reset:
        return
    shape = state.shape

    def reset(t, p):
        return form.reset(t, event.kind, p)

    def work(rows: slice) -> None:
        trapped = np.asarray(state.trapped[:, rows], dtype=float)
        params = expandParameters(form.parameters, shape, rows)
        use = ~_unmodelled(model, params, rows, shape)
        if use.any():
            trapped[:, use] = _onPixels(reset, trapped, params, use)
        state.trapped[:, rows] = trapped

    _forBands(shape[0], bandRows, threads, work)


def _interrupt(state: PersistenceState, event: Interrupt) -> None:
    record = {"mjd": event.time, "kind": event.kind}
    if event.kind in ("warmup", "start"):
        state.trapped[:] = 0.0
        state.flags[:] = 0
        state.provenance.setdefault("interrupts", []).append(record)
    else:
        state.provenance.setdefault("unreliable", []).append(record)
