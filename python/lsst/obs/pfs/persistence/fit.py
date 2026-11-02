"""Fit capture coefficients from dose-and-decay sequences.

The available data is a single short flat -- the stimulus exposure -- preceded by a dark
so the traps start empty, followed by a long run of darks that watch the
charge come back out. With the time constants held fixed, the charge released
in any interval is *linear* in the trapped populations, so the fit is a
non-negative linear solve. That is a deliberate choice for the first pass:
freeing the time constants makes it nonlinear and multi-modal, and there is no
point paying that price before the linear version has been seen to work.

The other thing the fitter owes its caller is honesty about coverage. A
component whose decay is over before sampling begins contributes a column of
zeros to the design matrix; least squares will happily assign it whatever
amplitude best absorbs the noise. Such components are detected from the
design matrix, held at zero, and reported as frozen.

What is frozen is a property of the sampling, not of the detector. A sequence
whose first dark begins a minute or more after the stimulus exposure cannot see the fast
components at all. The way to reach them is not a longer illumination but an earlier
first sample, and one is already available for free: the stimulus ramp keeps
reading after the lamps go out or the shutter closes, so its trailing reads
watch the decay from a few seconds onward. Feeding those reads in as samples
-- with the stimulus end taken at lamp-off rather than at the end of the ramp
-- is what will constrain the 10 s component and below.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

from .state import _relaxation

__all__ = ("releaseBasis", "trappedFromStimulus", "alphaFromTrapped",
           "fitTrapped", "TrappedFit")

#: A component whose design-matrix column carries less than this fraction of
#: the largest column's norm is treated as unmeasured.
#:
#: The test is total leverage over the sampled window -- the column norm --
#: not peak amplitude. The two differ sharply, and only leverage separates the
#: cases cleanly. On a sequence that starts sampling ~74 s after the stimulus exposure and
#: runs for five hours, peak amplitude puts the 10 s component within a factor
#: of three of the 10000 s one, because a fast component is briefly large;
#: column norm separates them by a factor of ~70, because the fast component
#: is large in only a handful of the 1450 samples. A component below this cut
#: cannot be measured no matter how many samples are taken, and left in the
#: fit it simply absorbs noise.
MIN_COLUMN_FRACTION = 1.0e-2


@dataclass
class TrappedFit:
    """The outcome of :func:`fitTrapped`.

    Attributes
    ----------
    trapped : `np.ndarray`
        ``(nComponents,)`` fitted populations at the end of the stimulus, in
        electrons. Zero where ``frozen``.
    frozen : `np.ndarray`
        ``(nComponents,)`` bool. True where the data could not constrain the
        component, so it was held at zero rather than fitted.
    darkCurrent : `float`, optional
        Fitted dark current in electrons per second, or `None` if it was not
        included in the fit.
    residualRms : `float`
        RMS of the weighted residuals, in electrons.
    conditionNumber : `float`
        Condition number of the solved design matrix. Large values mean the
        surviving components are poorly separated by this sampling.
    nPoints : `int`
        Number of samples used.
    """

    trapped: np.ndarray
    frozen: np.ndarray
    darkCurrent: Optional[float]
    residualRms: float
    conditionNumber: float
    nPoints: int


def releaseBasis(tau: np.ndarray, startTime: np.ndarray, endTime: np.ndarray) -> np.ndarray:
    """Fraction of each trap population released in each interval.

    The design matrix of the linear fit: entry ``(s, i)`` is the fraction of
    population ``i`` that emerges during sample ``s``, so ``basis @ trapped``
    is the charge released in each interval.

    With no illumination after the stimulus a population decays freely, and
    the fraction released between ``a`` and ``b`` is
    ``exp(-a/tau) - exp(-b/tau)``. That difference cancels catastrophically
    when the interval is short compared with the time constant, so it is
    evaluated as ``exp(-a/tau)*(1 - exp(-(b-a)/tau))``.

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nComponents,)`` time constants in seconds.
    startTime, endTime : `np.ndarray`
        ``(nSamples,)`` interval edges, seconds since the end of the stimulus.

    Returns
    -------
    basis : `np.ndarray`
        ``(nSamples, nComponents)``, every entry in ``[0, 1]``.
    """
    tau = np.asarray(tau, dtype=float)
    startTime = np.asarray(startTime, dtype=float)
    endTime = np.asarray(endTime, dtype=float)
    if startTime.shape != endTime.shape:
        raise ValueError(
            f"interval edges disagree: {startTime.shape} starts, {endTime.shape} ends"
        )
    if np.any(endTime <= startTime):
        raise ValueError("every interval must end after it starts")
    if np.any(startTime < 0.0):
        raise ValueError("interval edges are measured from the end of the stimulus "
                         "and must not be negative")
    if np.any(tau <= 0.0):
        raise ValueError(f"time constants must be positive, got {tau}")

    a = startTime[:, None]/tau[None, :]
    width = (endTime - startTime)[:, None]/tau[None, :]
    return np.exp(-a)*_relaxation(width)


def trappedFromStimulus(
    tau: np.ndarray,
    alpha: np.ndarray,
    rate: float,
    duration: float,
    trapDensity: Optional[float] = None,
) -> np.ndarray:
    """Populations left by a stimulus of constant illumination on empty traps.

    Unsaturated, this is ``alpha*rate*tau*(1 - exp(-duration/tau))`` -- the
    capture-and-decay balance reached during the stimulus exposure. Requires
    the traps to have started empty, which is what the dark before the
    stimulus exposure is for.

    With ``trapDensity`` set, capture slows as the traps fill:
    ``dn/dt = c(1 - n/N) - n/tau`` with ``c = alpha*rate``. That stays linear
    in ``n``, so the result is the same expression with a shortened effective
    time constant ``1/tauEff = 1/tau + c/N``. The consequence that matters is
    that the trapped population is then **not** proportional to the
    illumination rate -- which is the whole point, because every fit so far
    has shown the released charge growing sub-linearly with dose and has had
    to absorb that somewhere illegitimate.

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nComponents,)`` time constants in seconds.
    alpha : `np.ndarray`
        ``(nComponents,)`` capture coefficients, dimensionless.
    rate : `float`
        Illumination rate during the stimulus, electrons per second.
    duration : `float`
        Stimulus duration in seconds.
    trapDensity : `float`, optional
        Trap density ``N`` in electrons, the population at which capture
        stops. `None` means unsaturated capture, linear in the rate.

    Returns
    -------
    trapped : `np.ndarray`
        ``(nComponents,)`` trapped charge in electrons.
    """
    tau = np.asarray(tau, dtype=float)
    alpha = np.asarray(alpha, dtype=float)
    if trapDensity is None:
        return alpha*rate*tau*_relaxation(duration/tau)
    if not trapDensity > 0.0:
        raise ValueError(f"trap density must be positive, got {trapDensity}")
    capture = alpha*rate
    tauEff = 1.0/(1.0/tau + capture/trapDensity)
    return capture*tauEff*_relaxation(duration/tauEff)


def alphaFromTrapped(
    tau: np.ndarray, trapped: np.ndarray, rate: float, duration: float
) -> np.ndarray:
    """Invert :func:`trappedFromStimulus` to recover capture coefficients.

    Raises
    ------
    ValueError
        If the stimulus was absent, in which case nothing about capture can
        be recovered from it.
    """
    tau = np.asarray(tau, dtype=float)
    trapped = np.asarray(trapped, dtype=float)
    if rate <= 0.0 or duration <= 0.0:
        raise ValueError(
            f"cannot recover capture coefficients from rate={rate} duration={duration}"
        )
    return trapped/(rate*tau*_relaxation(duration/tau))


def fitTrapped(
    tau: np.ndarray,
    startTime: np.ndarray,
    endTime: np.ndarray,
    charge: np.ndarray,
    weight: Optional[np.ndarray] = None,
    includeDarkCurrent: bool = False,
    minColumnFraction: float = MIN_COLUMN_FRACTION,
    cumulative: bool = False,
) -> TrappedFit:
    """Fit trapped populations to measured released charge.

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nComponents,)`` time constants in seconds.
    startTime, endTime : `np.ndarray`
        ``(nSamples,)`` interval edges, seconds since the end of the stimulus.
    charge : `np.ndarray`
        ``(nSamples,)`` charge measured in each interval, in electrons.
    weight : `np.ndarray`, optional
        ``(nSamples,)`` relative weights. `None` weights every sample equally.
    includeDarkCurrent : `bool`
        Solve for a constant dark current alongside the populations. Off by
        default, because a constant is nearly degenerate with the longest time
        constant over any finite window: prefer measuring the dark current
        from the exposure *before* the stimulus exposure, where no persistence is present,
        and subtracting it. Use this only when that is unavailable.
    minColumnFraction : `float`
        Components whose design-matrix column norm falls below this fraction
        of the largest column's are held at zero and reported frozen.
    cumulative : `bool`
        Fit the *accumulated* release rather than the charge in each interval.
        ``charge`` is then the running total, matching how the chained darks
        are plotted and inspected. Usually what you want, because it is the
        quantity with the recognisable shape and the fit is then judged on the
        same curve the eye is judging.

        It is not more robust, though: accumulating turns a single bad read
        into a step that shifts every later sample, so the accumulated fit is
        *more* exposed to one bad interval than a per-interval fit, where it
        is a lone outlier. Fit per-interval when hunting a bad read.

    Returns
    -------
    result : `TrappedFit`
    """
    from scipy.optimize import nnls

    tau = np.asarray(tau, dtype=float)
    charge = np.asarray(charge, dtype=float)
    basis = releaseBasis(tau, startTime, endTime)
    if cumulative:
        # The accumulated release is the running sum of the per-interval
        # release, so the design matrix accumulates the same way.
        basis = np.cumsum(basis, axis=0)
    if charge.shape != (basis.shape[0],):
        raise ValueError(
            f"got {charge.shape} charge samples for {basis.shape[0]} intervals"
        )

    # Components that have already decayed away carry no leverage; keeping
    # them lets the solver hand them whatever best fits the noise.
    columnScale = np.linalg.norm(basis, axis=0)
    live = columnScale > minColumnFraction*columnScale.max() if columnScale.max() > 0 \
        else np.zeros(len(tau), dtype=bool)
    frozen = ~live

    trapped = np.zeros(len(tau))
    darkCurrent = 0.0 if includeDarkCurrent else None
    conditionNumber = np.inf
    residualRms = 0.0

    columns = [basis[:, live]]
    if includeDarkCurrent:
        columns.append((np.asarray(endTime, dtype=float)
                        - np.asarray(startTime, dtype=float))[:, None])
    if includeDarkCurrent and cumulative:
        columns[-1] = np.cumsum(columns[-1], axis=0)
    design = np.hstack(columns)

    if design.shape[1] > 0:
        if weight is not None:
            weight = np.asarray(weight, dtype=float)
            if weight.shape != charge.shape:
                raise ValueError(
                    f"weight shape {weight.shape} does not match charge {charge.shape}"
                )
            if np.any(weight < 0.0):
                raise ValueError("weights must not be negative")
            root = np.sqrt(weight)
            design = design*root[:, None]
            target = charge*root
        else:
            target = charge

        solution, residualNorm = nnls(design, target)
        trapped[live] = solution[:live.sum()]
        if includeDarkCurrent:
            darkCurrent = float(solution[-1])
        residualRms = float(residualNorm/np.sqrt(len(target))) if len(target) else 0.0
        conditionNumber = float(np.linalg.cond(design))

    return TrappedFit(
        trapped=trapped,
        frozen=frozen,
        darkCurrent=darkCurrent,
        residualRms=residualRms,
        conditionNumber=conditionNumber,
        nPoints=int(basis.shape[0]),
    )
