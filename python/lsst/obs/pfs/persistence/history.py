"""Integrate an exposure history into the trap state that follows it.

Shared by `PersistenceStateTask` and ``bin.src/makePersistenceState.py`` so the
pipeline and the command line cannot drift apart on the one piece of
bookkeeping that is easy to get wrong: what happens to released charge between
exposures.

While the detector integrates, released charge lands in the well and is part
of that exposure's image. Between exposures the detector is idling and being
reset, so the traps keep draining but what they release is flushed. The
populations evolve identically either way; only the destination of the charge
differs. Both are `TrapState.idle` here, because this function builds the
state a *later* exposure inherits -- none of the charge released during the
history belongs to it.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence

import numpy as np

from .grids import expandParameters
from .state import SECONDS_PER_DAY, TrapState

__all__ = ("Stimulus", "integrateHistory")


@dataclass
class Stimulus:
    """One exposure of the history.

    Attributes
    ----------
    mjd : `float`
        Start of the exposure, in days.
    duration : `float`
        Integration time in seconds -- the ramp duration, not the shutter
        time, unless the illumination really did stop early.
    charge : `np.ndarray`
        ``(H, W)`` charge the pixel collected, in electrons, before flat
        fielding.
    """

    mjd: float
    duration: float
    charge: np.ndarray


def integrateHistory(
    form,
    history: Sequence[Stimulus],
    targetMjd: float,
    maxRate: Optional[float] = None,
) -> TrapState:
    """Propagate trap populations through a history up to ``targetMjd``.

    Parameters
    ----------
    form : `~lsst.obs.pfs.persistence.models.PersistenceModelForm`
        Model form, supplying the time constants, the update during
        illumination and its parameters.
    history : sequence of `Stimulus`
        The exposures preceding the target, in any order; sorted here.
    targetMjd : `float`
        Start of the ramp the state is wanted at.
    maxRate : `float`, optional
        Reject per-pixel rates above this, in electrons per second. Cosmic
        rays and unmasked defects in the history would otherwise be read as
        enormous trap-filling stimuli.

    Returns
    -------
    state : `TrapState`
        Populations at ``targetMjd``, in electrons.

    Raises
    ------
    ValueError
        If the history is empty, or if any of it starts after ``targetMjd``.
        Both mean the caller assembled the wrong set, and integrating anyway
        would silently produce a state for a different moment.
    """
    if not history:
        raise ValueError("cannot integrate an empty exposure history")

    ordered = sorted(history, key=lambda item: item.mjd)
    late = [item.mjd for item in ordered if item.mjd > targetMjd]
    if late:
        raise ValueError(
            f"history contains {len(late)} exposure(s) starting after the target "
            f"MJD {targetMjd}; the earliest is {min(late)}"
        )

    tau = np.asarray(form.tau, dtype=float)
    shape = ordered[0].charge.shape
    state = TrapState(
        trapped=np.zeros((len(tau),) + shape, dtype=float),
        tau=tau,
        mjd=ordered[0].mjd,
    )
    params = expandParameters(form.parameters, shape)

    for item in ordered:
        state.idleTo(item.mjd)
        if item.duration <= 0.0:
            continue
        charge = np.asarray(item.charge, dtype=float)
        bad = ~np.isfinite(charge) | (charge < 0.0)
        if maxRate is not None:
            bad |= charge > maxRate*item.duration
        if bad.any():
            charge = np.where(bad, 0.0, charge)
        state.trapped = form.illuminate(state.trapped, charge, item.duration, params)
        state.mjd += item.duration/SECONDS_PER_DAY

    state.idleTo(targetMjd)
    return state
