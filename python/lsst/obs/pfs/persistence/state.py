"""The trap-state engine: capture, decay, and release of trapped charge.

The detector is modelled as a set of independent trap populations, one per
time constant, at every pixel. A population of size ``n`` with time constant
``tau``, illuminated so that charge is captured at rate ``c`` (electrons per
second), evolves as

.. math::

    dn/dt = c - n/\\tau

and releases charge into the pixel at rate ``n/tau``. Integrating over an
interval :math:`\\Delta` gives the two closed forms this module implements:

.. math::

    n(t+\\Delta) &= n(t) e^{-\\Delta/\\tau} + c\\tau(1 - e^{-\\Delta/\\tau}) \\\\
    Q(\\Delta)   &= n(t)(1 - e^{-\\Delta/\\tau}) + c(\\Delta - \\tau(1 - e^{-\\Delta/\\tau}))

Carrying the *state* rather than a stimulus history is what lets an arbitrary
sequence of science, twilight, arc and flat exposures be integrated forward
without special-casing any of them: each exposure only needs to know the
populations it inherited and its own illumination.

The closed forms are exact for piecewise-constant illumination and stable for
any interval, so the multi-hour gaps between observing blocks cost one step,
not one step per read.

The model here is the unsaturated limit, linear in the illumination. The
saturating form, in which capture slows as the traps fill, belongs in a model
subclass rather than here; this module is the propagator, not the model.
"""

from __future__ import annotations

import copy
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

__all__ = ("advance", "TrapState", "SECONDS_PER_DAY", "PersistenceState", "IntegratedVisit",
           "DOSE_SOURCES")

#: Days to seconds. Read times come from FITS MJDs; the engine works in seconds.
SECONDS_PER_DAY = 86400.0

#: Below this ratio of interval to time constant, evaluate the capture-release
#: lag by series rather than by differencing. ``x - (1 - exp(-x))`` cancels to
#: leading order, so the direct form loses roughly ``log10(1/x)`` digits: at
#: ``x = 1e-8`` nothing survives. The series is truncated at a term of order
#: ``x**5``, so it is good to ~1e-20 relative at the crossover.
_SERIES_CUTOFF = 1.0e-3


def _relaxation(x: np.ndarray) -> np.ndarray:
    """``1 - exp(-x)``, accurate as ``x`` approaches zero."""
    return -np.expm1(-x)


def _lag(x: np.ndarray) -> np.ndarray:
    """``x - 1 + exp(-x)``, accurate as ``x`` approaches zero.

    This is the dimensionless part of the charge that was captured during an
    interval but has not yet been released: it rises as ``x**2/2`` for short
    intervals and approaches ``x - 1`` for long ones.
    """
    x = np.asarray(x, dtype=float)
    small = x < _SERIES_CUTOFF
    if not np.any(small):
        return x + np.expm1(-x)
    # Horner form of x**2/2 - x**3/6 + x**4/24 - x**5/120.
    series = x*x*(1.0/2.0 + x*(-1.0/6.0 + x*(1.0/24.0 - x/120.0)))
    return np.where(small, series, x + np.expm1(-x))


def advance(
    trapped: np.ndarray,
    tau: np.ndarray,
    dt: float,
    capture: Optional[np.ndarray] = None,
    saturation: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Propagate trap populations over one interval of constant illumination.

    Parameters
    ----------
    trapped : `np.ndarray`
        ``(nComponents, ...)`` trapped charge, in electrons. The leading axis
        is the time constant; any trailing axes are pixel axes. Not modified.
    tau : `np.ndarray`
        Time constants in seconds, broadcasting against ``trapped``. A plain
        ``(nComponents,)`` array is reshaped to broadcast over the trailing
        pixel axes.
    dt : `float`
        Interval in seconds. Must not be negative.
    capture : `np.ndarray`, optional
        Rate at which charge enters the traps, in electrons per second,
        broadcasting against ``trapped``. This is the model's capture
        efficiency times the pixel's illumination rate. `None` means no
        illumination, the case for a dark or an idle detector.
    saturation : `np.ndarray`, optional
        Rate, in reciprocal seconds, at which capture is suppressed as the
        traps fill -- the ``c/N`` of ``dn/dt = c(1 - n/N) - n/tau``, where
        ``N`` is the trap density. `None` or zero gives unsaturated capture,
        linear in illumination.

        Saturation costs nothing analytically: the equation rearranges to
        ``c - n(1/tau + c/N)``, still linear in ``n``, so it is the same
        closed form with a shortened effective time constant *during
        illumination*. Release is unaffected -- charge still leaves at
        ``n/tau`` -- so a dark interval behaves exactly as before, which
        matters because the correction itself only ever runs on dark
        intervals.

    Returns
    -------
    trapped : `np.ndarray`
        Populations at the end of the interval.
    released : `np.ndarray`
        Charge released from each population during the interval, in
        electrons. Whether that charge lands in the pixel or is flushed by a
        reset is the caller's business; see `TrapState.expose` and
        `TrapState.idle`.
    """
    trapped = np.asarray(trapped, dtype=float)
    tau = np.asarray(tau, dtype=float)
    if tau.ndim == 1 and trapped.ndim > 1:
        tau = tau.reshape((-1,) + (1,)*(trapped.ndim - 1))
    if np.any(tau <= 0.0):
        raise ValueError("time constants must be positive")
    if dt < 0.0:
        raise ValueError(f"interval must not be negative, got {dt}")
    if tau.shape[0] != trapped.shape[0]:
        raise ValueError(
            f"got {trapped.shape[0]} trap populations but {tau.shape[0]} time constants"
        )

    if capture is not None:
        capture = np.asarray(capture, dtype=float)
    if saturation is not None:
        saturation = np.asarray(saturation, dtype=float)
        if np.any(saturation < 0.0):
            raise ValueError("saturation rate must not be negative")
        if not np.any(saturation > 0.0):
            saturation = None

    if saturation is None:
        # Unsaturated: capture is independent of how full the traps are.
        x = dt/tau
        relax = _relaxation(x)                  # 1 - exp(-x)
        decayed = trapped*np.exp(-x)
        released = trapped*relax
        if capture is not None:
            decayed = decayed + capture*tau*relax
            released = released + capture*tau*_lag(x)
        return decayed, released

    # Saturated. The equation is still linear in the population, with an
    # effective time constant that is shorter than tau while illuminated:
    #     dn/dt = c - n/tauEff,   1/tauEff = 1/tau + saturation
    # so the population relaxes toward nInf = c*tauEff instead of c*tau.
    # Release still happens at n/tau, so integrating n/tau over the interval
    # gives the charge that actually reached the pixel.
    source = np.zeros_like(trapped) if capture is None else capture
    tauEff = 1.0/(1.0/tau + saturation)
    y = dt/tauEff
    relaxEff = _relaxation(y)
    infinite = source*tauEff
    decayed = infinite + (trapped - infinite)*np.exp(-y)
    # The integral of n dt is nInf*dt + (n0 - nInf)*tauEff*(1 - exp(-y)).
    # Written that way it differences two nearly equal terms when the
    # interval is short against tauEff, so it is regrouped as
    # nInf*tauEff*(y - (1 - exp(-y))) + n0*tauEff*(1 - exp(-y)), and the
    # first bracket is exactly the series-stabilised _lag.
    integral = infinite*tauEff*_lag(y) + trapped*tauEff*relaxEff
    released = integral/tau
    return decayed, released


@dataclass
class TrapState:
    """Trap populations at a moment in time, with the clock that dates them.

    The distinction the two propagation methods draw is the one piece of
    physics the caller must not get wrong. Between exposures the detector is
    idling and being reset, so released charge is flushed and never reaches
    the science image, but the populations still drain. During an exposure the
    released charge accumulates in the well and *is* the persistence signal.
    The populations evolve identically either way.

    Parameters
    ----------
    trapped : `np.ndarray`
        ``(nComponents, ...)`` trapped charge in electrons.
    tau : `np.ndarray`
        ``(nComponents,)`` time constants in seconds.
    mjd : `float`
        The time these populations are valid at, in days.
    """

    trapped: np.ndarray
    tau: np.ndarray
    mjd: float

    @property
    def nComponents(self) -> int:
        """Number of trap populations (`int`)."""
        return len(self.tau)

    def idle(self, dt: float, capture: Optional[np.ndarray] = None) -> None:
        """Advance by ``dt`` seconds, discarding the released charge.

        Use between exposures: the detector is resetting, so whatever the
        traps release is flushed rather than collected.
        """
        self.trapped, _ = advance(self.trapped, self.tau, dt, capture=capture)
        self.mjd += dt/SECONDS_PER_DAY

    def expose(self, dt: float, capture: Optional[np.ndarray] = None) -> np.ndarray:
        """Advance by ``dt`` seconds, returning the charge released into the pixel.

        Use while the detector is integrating.

        Returns
        -------
        released : `np.ndarray`
            Charge released during the interval, summed over trap populations
            — the persistence signal accumulated in this interval, in
            electrons.
        """
        self.trapped, released = advance(self.trapped, self.tau, dt, capture=capture)
        self.mjd += dt/SECONDS_PER_DAY
        return released.sum(axis=0)

    def idleTo(self, mjd: float, capture: Optional[np.ndarray] = None) -> None:
        """Idle forward to an absolute time, in days.

        Raises
        ------
        ValueError
            If ``mjd`` precedes the current time. Time runs forward; going
            backwards means the history was assembled out of order.
        """
        # Differencing two MJDs near 60000 leaves about a microsecond of
        # absolute precision, which is nine orders of magnitude below the
        # 10.9 s read cadence and so irrelevant to the result.
        dt = (mjd - self.mjd)*SECONDS_PER_DAY
        if dt < 0.0:
            raise ValueError(
                f"cannot propagate backwards: state is at MJD {self.mjd}, asked for {mjd}"
            )
        self.idle(dt, capture=capture)
        self.mjd = mjd

    def copy(self) -> "TrapState":
        """An independent copy, so a trial propagation cannot disturb the original."""
        return TrapState(trapped=self.trapped.copy(), tau=self.tau.copy(), mjd=self.mjd)


#: How a visit's dose entered a state: read from its ``postISRCCD``, built
#: from a template (hidden exposures), or taken as zero.
DOSE_SOURCES = ("measured", "templated", "zero")


@dataclass(frozen=True)
class IntegratedVisit:
    """A visit a state integrated, and where its dose came from.

    Attributes
    ----------
    visit : `int`
        Visit number.
    source : `str`
        One of `DOSE_SOURCES`.
    """

    visit: int
    source: str

    def __post_init__(self) -> None:
        if self.source not in DOSE_SOURCES:
            raise ValueError(f"dose source must be one of {DOSE_SOURCES}, got {self.source!r}")
        object.__setattr__(self, "visit", int(self.visit))


def _packageVersion() -> str:
    from .io import packageVersion
    return packageVersion()


@dataclass
class PersistenceState:
    """Trapped charge per class per pixel of one detector, at one moment.

    Stored by `~lsst.obs.pfs.persistence.io.saveState` (the store quantises
    the trapped charge at 0.1 e-), with what is needed to tell how it was
    built.

    Attributes
    ----------
    trapped : `np.ndarray`
        ``(nClass, H, W)`` float32, e-. Converted to float32 on construction.
    tau : `np.ndarray`
        ``(nClass,)`` time constants of the classes, s, ascending.
    mjd : `float`
        The time the state is valid at, on this camera's clock.
    spectrograph : `int`
        The n camera, 1-4.
    modelTag : `str`
        The model and parameter version that built it.
    doseTag : `str`
        The reductions its doses came from.
    checkpoint : `str`, optional
        Store-relative path of the checkpoint it started from; `None` for a
        start from empty traps.
    visits : `list` [`IntegratedVisit`]
        The visits it integrated since that start, in time order.
    flags : `np.ndarray`
        ``(H, W)`` uint8 per-pixel flags (bits set by the engine); zero by
        default.
    provenance : `dict` [`str`, `object`]
        Anything else worth recording (JSON-serialisable): e.g. the hidden
        fraction of the dose, reasons the state is unreliable.
    obsPfsVersion : `str`
        The obs_pfs version that built it; the current one by default.
    """

    trapped: np.ndarray
    tau: np.ndarray
    mjd: float
    spectrograph: int
    modelTag: str
    doseTag: str
    checkpoint: Optional[str] = None
    visits: List[IntegratedVisit] = field(default_factory=list)
    flags: Optional[np.ndarray] = None
    provenance: Dict[str, Any] = field(default_factory=dict)
    obsPfsVersion: str = field(default_factory=_packageVersion)

    def __post_init__(self) -> None:
        self.trapped = np.asarray(self.trapped, dtype=np.float32)
        self.tau = np.asarray(self.tau, dtype=float)
        if self.trapped.ndim != 3:
            raise ValueError(f"trapped must be (nClass, H, W), got {self.trapped.shape}")
        if self.tau.shape != (self.trapped.shape[0],):
            raise ValueError(f"{self.trapped.shape[0]} classes but tau is {self.tau.shape}")
        if self.flags is None:
            self.flags = np.zeros(self.shape, dtype=np.uint8)
        else:
            self.flags = np.asarray(self.flags, dtype=np.uint8)
            if self.flags.shape != self.shape:
                raise ValueError(f"flags are {self.flags.shape} but the image is {self.shape}")
        self.mjd = float(self.mjd)
        self.spectrograph = int(self.spectrograph)
        self.visits = list(self.visits)

    @property
    def shape(self) -> Tuple[int, int]:
        """``(H, W)`` of the image (`tuple`)."""
        return self.trapped.shape[1:]

    @property
    def nClass(self) -> int:
        """Number of trap classes (`int`)."""
        return len(self.tau)

    def copy(self) -> "PersistenceState":
        """An independent copy."""
        return PersistenceState(
            trapped=self.trapped.copy(), tau=self.tau.copy(), mjd=self.mjd,
            spectrograph=self.spectrograph, modelTag=self.modelTag, doseTag=self.doseTag,
            checkpoint=self.checkpoint, visits=list(self.visits), flags=self.flags.copy(),
            provenance=copy.deepcopy(self.provenance), obsPfsVersion=self.obsPfsVersion)
