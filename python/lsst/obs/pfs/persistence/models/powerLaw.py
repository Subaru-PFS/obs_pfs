"""A power-law persistence form, as a constrained sum of exponentials.

Release decaying as a power law in time is not a rival functional family to
the sum of exponentials: it is what a *distribution* of trap release times
produces. Traps with time constants distributed as

.. math:: dn/d\\tau \\propto \\tau^{-\\mathrm{index}}

release charge as a power law in time across the range the grid spans. So this
form keeps the same tau grid and the same state engine, and only changes how
capture is distributed across the components.

What it buys is conditioning. The free-amplitude form has one parameter per
component per pixel -- five or nine numbers, fitted from a decay curve that
constrains only the components the sampling can see. This form has **two**
parameters per pixel regardless of how many components the grid carries, which
is the difference between a per-pixel fit that is solvable over 16.7 million
pixels and one that is not. It is also the natural form to test against a
detector whose decay is known to follow a single power law beyond ~1000 s.

The trade is rigidity: a real detector need not follow one power law across
four decades, and where it does not, the free-amplitude
:class:`~lsst.obs.pfs.persistence.models.sumOfExponentials.SumOfExponentials`
will fit better. Fit both and compare residuals; that comparison is the point
of having a model registry at all.
"""

from __future__ import annotations

from typing import Any, Optional

import numpy as np
from astropy.io import fits

__all__ = ("PowerLaw",)


class PowerLaw:
    """Capture distributed across a tau grid as a power law.

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nComponents,)`` time constants in seconds, strictly ascending.
        Log-spaced is the sensible choice: a power law is scale-free, so
        equal ratios rather than equal differences sample it evenly.

    Notes
    -----
    The coefficient vector is ``(amplitude, index)``:

    ``amplitude``
        Overall capture efficiency, dimensionless, in the same units as
        ``SumOfExponentials``' per-component alpha.
    ``index``
        Power-law index of the released rate: an impulsive stimulus decays as
        ``t**-index``. ``index = 1`` weights every component equally; larger
        values tilt capture toward short time constants and so toward faster
        decay.
    """

    modelName = "POWERLAW"

    #: The coefficient vector is (amplitude, index).
    nParameters = 2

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
        return f"PowerLaw(tau={self.tau!r})"

    @property
    def nComponents(self) -> int:
        """Number of trap populations on the grid (`int`)."""
        return len(self.tau)

    def weights(self, index: Any) -> np.ndarray:
        """Relative capture weight of each component.

        ``tau**(1 - index)``, normalised to unit sum.

        The exponent is ``1 - index`` rather than ``-index`` so that ``index``
        is the decay index of the *released rate*, which is the quantity
        actually measured. An impulsive stimulus leaves trapped populations
        proportional to the capture weights, and populations going as
        ``tau**-p`` release as ``t**-(1+p)`` -- verified numerically to be
        exact and straight in log-log to better than 1% over the grid
        interior. Setting ``p = index - 1`` therefore makes the released rate
        go as ``t**-index``.

        A *finite* illumination breaks this: components with ``tau`` much shorter than
        the illumination reach equilibrium while longer ones fill only linearly, which
        puts a knee at ``tau ~ illumination`` and bends the decay away from a pure
        power law. That is physical, not an artefact, and it is why the illumination
        duration has to be carried through the fit rather than assumed.

        Normalising to unit sum keeps ``amplitude`` meaning the same thing
        whatever the index or grid length; without it a change of index would
        silently rescale total capture and the two parameters would not be
        separable.
        """
        index = np.asarray(index, dtype=float)
        shape = (-1,) + (1,)*index.ndim
        w = self.tau.reshape(shape)**(1.0 - index)
        return w/np.sum(w, axis=0)

    def captureRate(
        self,
        alpha: np.ndarray,
        illumination: Any,
        trapped: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        """Capture rate per component; see `DecayModel.captureRate`.

        ``alpha`` is ``(2,)`` or ``(2, H, W)`` holding amplitude and index.
        ``trapped`` is accepted and ignored: capture is unsaturated here.
        """
        alpha = np.asarray(alpha, dtype=float)
        if alpha.shape[0] != self.nParameters:
            raise ValueError(
                f"PowerLaw takes {self.nParameters} parameters (amplitude, index), "
                f"got {alpha.shape[0]}"
            )
        amplitude, index = alpha[0], alpha[1]
        illumination = np.asarray(illumination, dtype=float)
        capture = self.weights(index)*np.asarray(amplitude)
        if capture.ndim == 1 and illumination.ndim > 0:
            capture = capture.reshape((-1,) + (1,)*illumination.ndim)
        return capture*illumination

    def toFitsHdus(self, correction: Any) -> list:
        """One ``TAU`` HDU holding the grid."""
        hdu = fits.ImageHDU(data=np.asarray(self.tau, dtype=np.float64), name="TAU")
        hdu.header["COMMENT"] = "Trap release time constants, seconds, ascending"
        hdu.header["COMMENT"] = "Coefficients are (amplitude, index), not per-component"
        return [hdu]

    @classmethod
    def fromFitsHdus(cls, hdus: list) -> "PowerLaw":
        """Rebuild from the ``TAU`` HDU."""
        return cls(tau=np.asarray(hdus["TAU"].data, dtype=float))
