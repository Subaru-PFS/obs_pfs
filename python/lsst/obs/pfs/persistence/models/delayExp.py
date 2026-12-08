"""Delayed exponentials: the linear ladder of PIPE2D-1734, applied per pixel.

Charge is captured into independent trap classes at a fixed fraction of the
charge the pixel collects, scaled by a per-pixel profile. Class ``i``'s new
charge starts to decay only a fraction ``fMid_i`` of the way through the
exposure: over a duration ``T`` delivering ``Q`` at a constant rate, with
``x = T/tau`` and ``y = (1 - fMid) x``,

.. math:: n(T) = n(0) e^{-x}
          + f s Q \\left[f_{mid} e^{-y} + (1 - f_{mid}) (1 - e^{-y})/y\\right]

where ``f`` is the class's fraction and ``s`` the pixel's profile. At
``fMid = 1`` (PIPE2D-1734's ``delay1_00`` calibration) the exposure's charge is
kept whole, ``n(T) = n(0) e^{-x} + f s Q``; at ``fMid = 0`` and ``s = 1`` the
form is `SumOfExponentials`.

PIPE2D-1734 applies this to (fibre, row) cells of extracted spectra,
``H4Persistence1DBasicModel.step`` in drp_stella; here each pixel is a cell,
and the profile, a function of (fibre, row) there, is a per-pixel parameter.
"""

from __future__ import annotations

from typing import Mapping

import numpy as np

from ..grids import Parameter
from .base import ModelFormBase, _relaxOverX
from .registry import registerModel

__all__ = ("DelayedExponentials",)


@registerModel
class DelayedExponentials(ModelFormBase):
    """Capture linear in illumination, delayed in decay, scaled per pixel.

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nClass,)`` time constants, s, strictly ascending.
    fraction : `~lsst.obs.pfs.persistence.grids.Parameter`
        Capture fraction per class, dimensionless, non-negative: values
        ``(nClass,)`` followed by the grid's unit axes.
    fMid : `~lsst.obs.pfs.persistence.grids.Parameter`
        Per class, the fraction of an exposure before its new charge starts
        to decay, in [0, 1]: values ``(nClass,)`` followed by the unit axes.
    profile : `~lsst.obs.pfs.persistence.grids.Parameter`
        Scale of the capture at each pixel, non-negative: the grid's unit
        axes only.
    """

    modelName = "DELAYEXP"
    version = 1
    parameterNames = ("fraction", "fMid", "profile")

    def __init__(self, tau: np.ndarray, fraction: Parameter, fMid: Parameter,
                 profile: Parameter) -> None:
        super().__init__(tau, fraction=fraction, fMid=fMid, profile=profile)

    def _validate(self) -> None:
        self._requireLeadingShape("fraction", (self.nClass,))
        self._requireLeadingShape("fMid", (self.nClass,))
        self._requireLeadingShape("profile", ())
        for name, low, high in (("fraction", 0.0, np.inf), ("fMid", 0.0, 1.0), ("profile", 0.0, np.inf)):
            values = np.asarray(self.parameters[name].values, dtype=float)
            values = values[~np.isnan(values)]
            if np.any(values < low) or np.any(values > high):
                raise ValueError(f"{type(self).__name__} parameter {name!r} must lie in [{low}, {high}]")

    def illuminate(self, trapped: np.ndarray, illumination: np.ndarray, duration: float,
                   params: Mapping[str, np.ndarray]) -> np.ndarray:
        """See `PersistenceModelForm.illuminate`."""
        if duration < 0.0:
            raise ValueError(f"duration must not be negative, got {duration}")
        tau = self.tau.reshape((-1,) + (1,)*(np.ndim(trapped) - 1))
        x = duration/tau
        fMid = params["fMid"]
        y = (1.0 - fMid)*x
        kept = fMid*np.exp(-y) + (1.0 - fMid)*_relaxOverX(y)
        return trapped*np.exp(-x) + params["fraction"]*params["profile"]*illumination*kept
