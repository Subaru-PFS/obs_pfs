"""A power-law persistence form, as a constrained sum of exponentials.

Release decaying as a power law in time is what a distribution of trap time
constants produces: classes holding charge in proportion to ``tau**(1 - index)``
release, after an impulse, as ``t**-index`` across the range the grid spans.
So this form keeps the tau grid and the linear capture of `SumOfExponentials`
and only fixes how capture is shared between the classes, with two parameters
per unit however many classes the grid carries.

A finite illumination fills classes with ``tau`` much shorter than it to
equilibrium while longer ones fill linearly, which bends the decay at
``tau ~ duration``; that is physical.

The grid must extend well past the sampled window for a shallow index: a
shallow decay is dominated by the longest time constants.
"""

from __future__ import annotations

from typing import Any, Mapping

import numpy as np

from ..grids import Parameter
from .base import ModelFormBase, linearIlluminate
from .registry import registerModel

__all__ = ("PowerLaw",)


@registerModel
class PowerLaw(ModelFormBase):
    """Capture shared across a tau grid as a power law.

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nClass,)`` time constants, s, strictly ascending; log-spaced
        samples a power law evenly.
    amplitude : `~lsst.obs.pfs.persistence.grids.Parameter`
        Total capture fraction, summed over classes; one value per unit.
    index : `~lsst.obs.pfs.persistence.grids.Parameter`
        Decay index of the released rate after an impulse; one value per
        unit. ``index = 1`` shares capture equally between classes.
    """

    modelName = "POWERLAW"
    version = 1
    parameterNames = ("amplitude", "index")

    def __init__(self, tau: np.ndarray, amplitude: Parameter, index: Parameter) -> None:
        super().__init__(tau, amplitude=amplitude, index=index)

    def _validate(self) -> None:
        self._requireLeadingShape("amplitude", ())
        self._requireLeadingShape("index", ())

    def weights(self, index: Any) -> np.ndarray:
        """Share of the capture in each class, ``tau**(1 - index)`` normalised.

        Classes holding ``tau**-p`` release as ``t**-(1 + p)``, so the
        exponent ``1 - index`` makes ``index`` the decay index of the released
        rate, the measured quantity. Normalising to unit sum keeps
        ``amplitude`` the total capture whatever the index.

        Parameters
        ----------
        index : `float` or `np.ndarray`
            Decay index, any shape.

        Returns
        -------
        weights : `np.ndarray`
            ``(nClass,) + index.shape``, summing to 1 over the first axis.
        """
        index = np.asarray(index, dtype=float)
        weights = self.tau.reshape((-1,) + (1,)*index.ndim)**(1.0 - index)
        return weights/np.sum(weights, axis=0)

    def illuminate(self, trapped: np.ndarray, illumination: np.ndarray, duration: float,
                   params: Mapping[str, np.ndarray]) -> np.ndarray:
        """See `PersistenceModelForm.illuminate`."""
        alpha = params["amplitude"]*self.weights(params["index"])
        return linearIlluminate(trapped, self.tau, alpha, illumination, duration)
