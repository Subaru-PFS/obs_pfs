"""The persistence model plugin interface.

A model form supplies what happens to the trapped charge while a pixel is
illuminated (`PersistenceModelForm.illuminate`), an optional change at a reset,
and its own parameters, each on a grid. Decay between illuminations is common
to every form and belongs to the engine (:mod:`..state`): each class decays as
``exp(-dt/tau)``.

Forms are registered by their ``modelName``, the ``MODEL`` card of a model
file, which also carries the form's ``version``.
"""

from __future__ import annotations

from typing import Any, ClassVar, Dict, Mapping, Protocol, Tuple, runtime_checkable

import numpy as np
from astropy.io import fits

from ..grids import Parameter, nativeArray, parametersFromHdus, parametersToHdus

__all__ = ("SHARED_TAU", "PersistenceModelForm", "ModelFormBase", "checkTau",
           "linearIlluminate")

#: The shared grid of trap classes, s: two per decade from 3.16 s to 3.16e5 s
#: plus a pedestal at 3.16e6 s.
SHARED_TAU = np.concatenate([10.0**np.arange(0.5, 5.51, 0.5), [10.0**6.5]])

#: Below this ratio of duration to time constant, ``(1 - exp(-x))/x`` is
#: evaluated by its series: the direct form loses ~log10(1/x) digits.
_SERIES_CUTOFF = 1.0e-3


@runtime_checkable
class PersistenceModelForm(Protocol):
    """What every model plugin provides."""

    modelName: str  #: the model file's ``MODEL`` card, e.g. "SUMEXP"
    version: int  #: the model file's ``MODELVER`` card
    tau: np.ndarray  #: ``(nClass,)`` time constants, s, ascending
    parameters: Mapping[str, Parameter]  #: the form's parameters, on their grids

    def illuminate(self, trapped: np.ndarray, illumination: np.ndarray, duration: float,
                   params: Mapping[str, np.ndarray]) -> np.ndarray:
        """Trapped charge after ``duration`` s of constant illumination.

        Parameters
        ----------
        trapped : `np.ndarray`
            ``(nClass, nRows, nCols)`` trapped charge, e-, for one band of
            pixels, at the start of the illumination. Not modified.
        illumination : `np.ndarray`
            ``(nRows, nCols)`` charge the illumination delivers to each pixel
            over the whole duration, e-.
        duration : `float`
            Seconds, non-negative; 0 is an impulse.
        params : `dict` [`str`, `np.ndarray`]
            This form's parameters expanded to the same pixels
            (`~lsst.obs.pfs.persistence.grids.expandParameters`).

        Returns
        -------
        trapped : `np.ndarray`
            ``(nClass, nRows, nCols)`` at the end of the illumination,
            including the decay of the charge already trapped. Pixel-local.
        """

    def reset(self, trapped: np.ndarray, kind: str,
              params: Mapping[str, np.ndarray]) -> np.ndarray:
        """Trapped charge after a reset of the array; ``trapped`` is not modified."""

    def toFitsHdus(self) -> list:
        """The form's own HDUs: everything after the model file's PRIMARY."""

    @classmethod
    def fromFitsHdus(cls, hdus: fits.HDUList) -> "PersistenceModelForm":
        """Rebuild the form from a model file's HDUs."""


def checkTau(tau: Any) -> np.ndarray:
    """``tau`` as a float64 array, checked non-empty, positive and ascending."""
    tau = np.asarray(tau, dtype=float)
    if tau.ndim != 1 or tau.size == 0:
        raise ValueError(f"tau must be a non-empty 1-d array, got shape {tau.shape}")
    if np.any(tau <= 0.0):
        raise ValueError(f"time constants must be positive, got {tau}")
    if np.any(np.diff(tau) <= 0.0):
        raise ValueError(f"time constants must be strictly ascending, got {tau}")
    return tau


class ModelFormBase:
    """Plumbing shared by forms: tau, parameter bookkeeping, identity reset, HDUs.

    A subclass sets ``modelName``, ``version`` and ``parameterNames``,
    implements ``illuminate``, and checks its parameters' shapes in
    ``_validate``. Its HDUs are a ``TAU`` HDU followed by one HDU per
    parameter (`~lsst.obs.pfs.persistence.grids.parametersToHdus`).

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nClass,)`` time constants, s, strictly ascending.
    **parameters : `~lsst.obs.pfs.persistence.grids.Parameter`
        Exactly the names in ``parameterNames``.
    """

    modelName: ClassVar[str]
    version: ClassVar[int]
    parameterNames: ClassVar[Tuple[str, ...]]

    def __init__(self, tau: np.ndarray, **parameters: Parameter) -> None:
        self.tau = checkTau(tau)
        if set(parameters) != set(self.parameterNames):
            raise ValueError(f"{type(self).__name__} takes parameters {self.parameterNames}, "
                             f"got {tuple(parameters)}")
        for name, parameter in parameters.items():
            if not isinstance(parameter, Parameter):
                raise TypeError(f"parameter {name!r} must be a Parameter, got {type(parameter)}")
        self.parameters: Dict[str, Parameter] = {name: parameters[name]
                                                 for name in self.parameterNames}
        self._validate()

    def __repr__(self) -> str:
        grids = ", ".join(f"{name}={p.grid}" for name, p in self.parameters.items())
        return f"{type(self).__name__}(nClass={self.nClass}, {grids})"

    @property
    def nClass(self) -> int:
        """Number of trap classes (`int`)."""
        return len(self.tau)

    def _validate(self) -> None:
        """Check the parameters' leading shapes; raise `ValueError` if wrong."""

    def _requireLeadingShape(self, name: str, shape: Tuple[int, ...]) -> None:
        got = self.parameters[name].leadingShape
        if got != shape:
            raise ValueError(f"{type(self).__name__} parameter {name!r} needs leading axes {shape}, "
                             f"got {got}")

    def illuminate(self, trapped: np.ndarray, illumination: np.ndarray, duration: float,
                   params: Mapping[str, np.ndarray]) -> np.ndarray:
        """See `PersistenceModelForm.illuminate`."""
        raise NotImplementedError

    def reset(self, trapped: np.ndarray, kind: str,
              params: Mapping[str, np.ndarray]) -> np.ndarray:
        """No change at a reset."""
        return trapped

    def toFitsHdus(self) -> list:
        """A ``TAU`` HDU, then one HDU per parameter."""
        tauHdu = fits.ImageHDU(data=np.asarray(self.tau, dtype=np.float64), name="TAU")
        tauHdu.header["COMMENT"] = "Trap class time constants, seconds, ascending"
        return [tauHdu] + parametersToHdus(self.parameters)

    @classmethod
    def fromFitsHdus(cls, hdus: fits.HDUList) -> "ModelFormBase":
        """Rebuild from the HDUs `toFitsHdus` wrote."""
        tau = nativeArray(hdus["TAU"].data)
        return cls(tau, **parametersFromHdus(hdus, cls.parameterNames))


def _relaxOverX(x: np.ndarray) -> np.ndarray:
    """``(1 - exp(-x))/x``, 1 at ``x = 0``, accurate as ``x`` approaches zero."""
    x = np.asarray(x, dtype=float)
    small = x < _SERIES_CUTOFF
    # Horner form of 1 - x/2 + x**2/6 - x**3/24 + x**4/120.
    series = 1.0 + x*(-1.0/2.0 + x*(1.0/6.0 + x*(-1.0/24.0 + x/120.0)))
    if np.all(small):
        return series
    direct = -np.expm1(-x)/np.where(small, 1.0, x)
    return np.where(small, series, direct)


def linearIlluminate(trapped: np.ndarray, tau: np.ndarray, alpha: np.ndarray,
                     illumination: np.ndarray, duration: float) -> np.ndarray:
    """Unsaturated capture: class i fills at ``alpha_i`` times the collection rate.

    With ``dn/dt = alpha Q/T - n/tau`` over a duration ``T`` delivering
    ``Q``, and ``x = T/tau``,

    .. math:: n(T) = n(0) e^{-x} + \\alpha Q (1 - e^{-x})/x

    which is the impulse ``n(0) + alpha Q`` at ``T = 0``. This is the linear
    limit every plugin must reduce to.

    Parameters
    ----------
    trapped : `np.ndarray`
        ``(nClass, ...)`` trapped charge, e-. Not modified.
    tau : `np.ndarray`
        ``(nClass,)`` time constants, s.
    alpha : `np.ndarray`
        Capture fraction per class, broadcasting against ``trapped``.
    illumination : `np.ndarray`
        Charge delivered over the duration, e-, broadcasting against the
        pixel axes.
    duration : `float`
        Seconds, non-negative.
    """
    if duration < 0.0:
        raise ValueError(f"duration must not be negative, got {duration}")
    tau = np.asarray(tau, dtype=float).reshape((-1,) + (1,)*(np.ndim(trapped) - 1))
    x = duration/tau
    return trapped*np.exp(-x) + alpha*illumination*_relaxOverX(x)
