"""The linear ladder: a sum of exponentials with a free capture fraction per class.

Charge is captured into independent trap classes, each with its own time
constant, at a rate proportional to the illumination:

.. math:: dn_i/dt = \\alpha_i \\phi - n_i/\\tau_i

with :math:`\\phi` the rate the pixel collects charge. Capture does not slow
as the traps fill, so the form is linear in the illumination, and it is the
linear limit every other plugin must reproduce.

Reference: Tulloch & George, JATIS 5, 036004 (2019),
doi:10.1117/1.JATIS.5.3.036004.
"""

from __future__ import annotations

from typing import Mapping

import numpy as np

from ..grids import Parameter
from .base import ModelFormBase, linearIlluminate
from .registry import registerModel

__all__ = ("SumOfExponentials",)


@registerModel
class SumOfExponentials(ModelFormBase):
    """Capture linear in illumination, release exponential in time.

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nClass,)`` time constants, s, strictly ascending.
    alpha : `~lsst.obs.pfs.persistence.grids.Parameter`
        Capture fraction per class, dimensionless: values ``(nClass,)``
        followed by the grid's unit axes.
    """

    modelName = "SUMEXP"
    version = 1
    parameterNames = ("alpha",)

    def __init__(self, tau: np.ndarray, alpha: Parameter) -> None:
        super().__init__(tau, alpha=alpha)

    def _validate(self) -> None:
        self._requireLeadingShape("alpha", (self.nClass,))

    def illuminate(self, trapped: np.ndarray, illumination: np.ndarray, duration: float,
                   params: Mapping[str, np.ndarray]) -> np.ndarray:
        """See `PersistenceModelForm.illuminate`."""
        return linearIlluminate(trapped, self.tau, params["alpha"], illumination, duration)
