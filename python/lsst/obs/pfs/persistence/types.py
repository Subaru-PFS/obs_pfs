"""The persistence model of one detector: a plugin form plus the engine's own fields."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, Optional

import numpy as np

from .grids import Parameter

__all__ = ("PersistenceModel",)


@dataclass
class PersistenceModel:
    """A persistence model for one detector, as its model file holds it.

    The form owns its parameters and their serialisation; the fields here are
    the engine's.

    Attributes
    ----------
    form : `~lsst.obs.pfs.persistence.models.PersistenceModelForm`
        The model plugin, with its parameters on their grids.
    weight : `~lsst.obs.pfs.persistence.grids.Parameter`, optional
        Coverage weight: how much data constrained the parameters, on any
        grid. Tells a measured coefficient from an inherited default.
    badPixelMask : `np.ndarray`, optional
        ``(H, W)`` uint8, nonzero where the model must not be applied.
    frozen : `dict` [`str`, `np.ndarray`]
        Per parameter name, bool shaped like that parameter's values: True
        where the value was held rather than fitted.
    provenance : `dict` [`str`, `object`]
        JSON-serialisable record of where the parameters came from (fit sets,
        fitter version, date).
    """

    form: Any
    weight: Optional[Parameter] = None
    badPixelMask: Optional[np.ndarray] = None
    frozen: Dict[str, np.ndarray] = field(default_factory=dict)
    provenance: Dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.weight is not None and not isinstance(self.weight, Parameter):
            raise TypeError(f"weight must be a Parameter, got {type(self.weight)}")
        if self.badPixelMask is not None:
            self.badPixelMask = np.asarray(self.badPixelMask, dtype=np.uint8)
            if self.badPixelMask.ndim != 2:
                raise ValueError(f"badPixelMask must be (H, W), got {self.badPixelMask.shape}")
        frozen = {}
        for name, flags in self.frozen.items():
            if name not in self.form.parameters:
                raise ValueError(f"frozen flags for {name!r}, which {self.modelName} does not have")
            flags = np.asarray(flags, dtype=bool)
            shape = self.form.parameters[name].values.shape
            if flags.shape != shape:
                raise ValueError(f"frozen flags for {name!r} are {flags.shape}, "
                                 f"its values {shape}")
            frozen[name] = flags
        self.frozen = frozen

    @property
    def modelName(self) -> str:
        """The form's name, the ``MODEL`` card (`str`)."""
        return self.form.modelName

    @property
    def tau(self) -> np.ndarray:
        """Time constants of the form's trap classes, s (`np.ndarray`)."""
        return self.form.tau

    @classmethod
    def readFits(cls, path: str) -> "PersistenceModel":
        """Read from FITS; adapter for the butler ``PersistenceModel`` storage class."""
        from .io import loadFits
        return loadFits(path)

    def writeFits(self, path: str) -> None:
        """Write to FITS; adapter for the butler ``PersistenceModel`` storage class."""
        from .io import saveFits
        saveFits(path, self)
