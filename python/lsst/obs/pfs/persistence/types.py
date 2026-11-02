"""The fitted persistence model: coefficients, coverage, and diagnostics."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, Optional

import numpy as np

__all__ = ("PersistenceModel",)


@dataclass
class PersistenceModel:
    """A fitted persistence correction for one detector.

    Produced by :mod:`~lsst.obs.pfs.persistence.fit`, persisted by
    :mod:`~lsst.obs.pfs.persistence.io`, and consumed by
    :mod:`~lsst.obs.pfs.persistence.apply`.

    Coefficients are **either** a single set of scalars shared by the whole
    detector **or** a per-pixel plane per component, and both forms behave
    identically everywhere else. That is not generality for its own sake: full
    illumination of the detector is not available. The fibers light a small
    part of it at a time, and area is filled in over separate defocused and
    dithered epochs, so coverage accumulates. Starting global and upgrading
    coefficients to planes as coverage arrives has to work without a change of
    file format or of anything downstream.

    Attributes
    ----------
    model : `DecayModel`
        The model form — an instance of a class in
        ``models.MODEL_REGISTRY``. Carries the time constants and the capture
        law. Typed loosely to avoid an import cycle; duck-typed at runtime.
    alpha : `np.ndarray`
        Capture coefficients, dimensionless. ``(nComponents,)`` for a global
        fit or ``(nComponents, H, W)`` for a per-pixel one.
    weight : `np.ndarray`
        Same shape as ``alpha``. Accumulated illumination weight behind each
        coefficient — how much the data actually constrained it. This is what
        makes it possible to tell a measured coefficient from an inherited
        default, so it is not optional.
    badPixelMask : `np.ndarray`, optional
        ``(H, W)`` uint8. `None` for a global fit, which has no pixel axes.
    frozen : `np.ndarray`
        ``(nComponents,)`` bool. True where the data could not constrain the
        component and its coefficient was held rather than fitted. Recording
        this beats returning a number that looks fitted and is not.
    diagnostics : `dict`
        Scalar fit-quality summary, round-tripped through the FITS header.
    """

    model: Any
    alpha: np.ndarray
    weight: np.ndarray
    badPixelMask: Optional[np.ndarray] = None
    frozen: np.ndarray = None  # type: ignore[assignment]
    diagnostics: Dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.alpha = np.asarray(self.alpha, dtype=np.float32)
        self.weight = np.asarray(self.weight, dtype=np.float32)

        # Ask the model how many coefficients it takes: a constrained form
        # spans the tau grid with fewer parameters than it has components.
        nParameters = getattr(self.model, "nParameters", len(self.model.tau))
        if self.alpha.shape[0] != nParameters:
            raise ValueError(
                f"{type(self.model).__name__} takes {nParameters} coefficients "
                f"but alpha has {self.alpha.shape[0]}"
            )
        if self.weight.shape != self.alpha.shape:
            raise ValueError(
                f"weight shape {self.weight.shape} does not match alpha {self.alpha.shape}"
            )
        if self.alpha.ndim not in (1, 3):
            raise ValueError(
                f"alpha must be (nComponents,) or (nComponents, H, W), got {self.alpha.shape}"
            )

        if self.frozen is None:
            self.frozen = np.zeros(nParameters, dtype=bool)
        else:
            self.frozen = np.asarray(self.frozen, dtype=bool)
            if self.frozen.shape != (nParameters,):
                raise ValueError(
                    f"frozen must be ({nParameters},), got {self.frozen.shape}"
                )

        if self.badPixelMask is not None:
            self.badPixelMask = np.asarray(self.badPixelMask, dtype=np.uint8)
            if self.isPerPixel and self.badPixelMask.shape != self.alpha.shape[1:]:
                raise ValueError(
                    f"badPixelMask shape {self.badPixelMask.shape} does not match "
                    f"the coefficient planes {self.alpha.shape[1:]}"
                )

    @property
    def isPerPixel(self) -> bool:
        """Whether coefficients vary across the detector (`bool`)."""
        return self.alpha.ndim == 3

    @property
    def nComponents(self) -> int:
        """Number of trap populations (`int`)."""
        return self.alpha.shape[0]

    @property
    def tau(self) -> np.ndarray:
        """Time constants in seconds (`np.ndarray`)."""
        return self.model.tau

    @classmethod
    def readFits(cls, path: str) -> "PersistenceModel":
        """Read from FITS; adapter for the butler ``PersistenceModel`` storage class."""
        from .io import loadFits
        return loadFits(path)

    def writeFits(self, path: str) -> None:
        """Write to FITS; adapter for the butler ``PersistenceModel`` storage class."""
        from .io import saveFits
        saveFits(path, self)
