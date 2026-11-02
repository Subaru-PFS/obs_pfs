"""The DecayModel protocol — shared across all persistence model forms."""

from __future__ import annotations

from typing import Any, Optional, Protocol, runtime_checkable

import numpy as np


@runtime_checkable
class DecayModel(Protocol):
    """Protocol implemented by every concrete persistence model form.

    The Tulloch & George sum of exponentials is the starting point, not the
    answer, so the form is a plug-in: concrete models live in this subpackage
    and register themselves via :func:`registerModel`. The ``MODEL`` card in
    the PRIMARY header names the class, which lets a later form read files
    written by an earlier one instead of requiring a migration.

    What varies between forms is how illumination fills the traps. Once the
    capture rate is known, propagation is common to all of them and belongs to
    :mod:`lsst.obs.pfs.persistence.state`, not here.
    """

    modelName: str  #: e.g. "SUMEXP"; written into the FITS PRIMARY header.
    tau: np.ndarray  #: (nComponents,) time constants in seconds, ascending.

    #: Length of the coefficient vector. Not always the number of components:
    #: a constrained form such as PowerLaw spans the whole grid with two
    #: parameters, which is what makes a per-pixel fit tractable.
    nParameters: int

    def captureRate(
        self,
        alpha: np.ndarray,
        illumination: Any,
        trapped: Optional[np.ndarray] = None,
    ) -> np.ndarray:
        """Rate at which charge enters each trap population.

        Parameters
        ----------
        alpha : `np.ndarray`
            Capture coefficients, either ``(nComponents,)`` or
            ``(nComponents, H, W)``.
        illumination : `float` or `np.ndarray`
            Rate at which charge is being collected in the pixel, in electrons
            per second.
        trapped : `np.ndarray`, optional
            Current trap populations. Unused by a linear form; a saturating
            form needs it, which is why it is in the protocol.

        Returns
        -------
        capture : `np.ndarray`
            ``(nComponents, ...)`` capture rate in electrons per second,
            ready to hand to :func:`~lsst.obs.pfs.persistence.state.advance`.
        """

    def toFitsHdus(self, correction: Any) -> list:
        """Serialize the form's own parameters to FITS HDUs.

        Inserted after the PRIMARY HDU and before the standard image HDUs.
        ``correction`` is the surrounding `PersistenceModel`, so the form can
        reach whatever arrays it owns.
        """

    @classmethod
    def fromFitsHdus(cls, hdus: list) -> "DecayModel":
        """Rebuild the model from the HDU list written by :meth:`toFitsHdus`.

        The full list is passed in, including the PRIMARY and the standard
        HDUs; the form picks out what it owns.
        """
