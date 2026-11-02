"""The Tulloch & George sum-of-exponentials persistence form.

Charge is captured into several independent trap populations, each with its
own time constant, at a rate proportional to the illumination:

.. math:: c_i = \\alpha_i \\phi

with :math:`\\phi` the rate at which the pixel is collecting charge. This is
the unsaturated limit — capture does not slow as the traps fill — which is the
right starting point for the stimulus exposure levels available, and is linear in
:math:`\\alpha`, so fitting it with the time constants held fixed is a linear
solve.

Reference: Tulloch & George, JATIS 5, 036004 (2019),
doi:10.1117/1.JATIS.5.3.036004.
"""

from __future__ import annotations

from typing import Any, Optional

import numpy as np
from astropy.io import fits

__all__ = ("SumOfExponentials",)


class SumOfExponentials:
    """Capture linear in illumination, release exponential in time.

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nComponents,)`` time constants in seconds, strictly ascending.
        Order is part of the file format: coefficient planes are written in
        this order and read back positionally.
    """

    modelName = "SUMEXP"

    def __init__(self, tau: np.ndarray) -> None:
        tau = np.asarray(tau, dtype=float)
        if tau.ndim != 1 or tau.size == 0:
            raise ValueError(f"tau must be a non-empty 1-d array, got shape {tau.shape}")
        if np.any(tau <= 0.0):
            raise ValueError(f"time constants must be positive, got {tau}")
        if np.any(np.diff(tau) <= 0.0):
            raise ValueError(f"time constants must be strictly ascending, got {tau}")
        self.tau = tau

    def __repr__(self) -> str:
        return f"SumOfExponentials(tau={self.tau!r})"

    @property
    def nComponents(self) -> int:
        """Number of trap populations (`int`)."""
        return len(self.tau)

    @property
    def nParameters(self) -> int:
        """One free capture coefficient per component (`int`)."""
        return len(self.tau)

    def captureRate(
        self,
        alpha: np.ndarray,
        illumination: Any,
        trapped: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        """Capture rate per population; see `DecayModel.captureRate`.

        ``trapped`` is accepted and ignored: capture is unsaturated here.
        """
        alpha = np.asarray(alpha, dtype=float)
        illumination = np.asarray(illumination, dtype=float)
        if alpha.ndim == 1 and illumination.ndim > 0:
            alpha = alpha.reshape((-1,) + (1,)*illumination.ndim)
        return alpha*illumination

    def toFitsHdus(self, correction: Any) -> list:
        """One ``TAU`` HDU holding the time constants."""
        hdu = fits.ImageHDU(data=np.asarray(self.tau, dtype=np.float64), name="TAU")
        hdu.header["COMMENT"] = "Trap release time constants, seconds, ascending"
        return [hdu]

    @classmethod
    def fromFitsHdus(cls, hdus: list) -> "SumOfExponentials":
        """Rebuild from the ``TAU`` HDU."""
        return cls(tau=np.asarray(hdus["TAU"].data, dtype=float))
