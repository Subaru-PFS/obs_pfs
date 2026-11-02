"""Persistence model forms, looked up by the name in the FITS ``MODEL`` card."""

from __future__ import annotations

from typing import Dict, Type

from .base import DecayModel

__all__ = ("DecayModel", "MODEL_REGISTRY", "registerModel", "SumOfExponentials",
           "PowerLaw")

#: Model name -> class, populated by :func:`registerModel` at import time.
MODEL_REGISTRY: Dict[str, Type[DecayModel]] = {}


def registerModel(cls: Type[DecayModel]) -> Type[DecayModel]:
    """Register a model form under its ``modelName``.

    Returns the class, so it can be used as a decorator.

    Raises
    ------
    ValueError
        If the name is already taken. Replacing a registered form silently
        would make an existing file decode as a different model, which is
        worse than refusing to import.
    """
    name = cls.modelName
    existing = MODEL_REGISTRY.get(name)
    if existing is not None and existing is not cls:
        raise ValueError(f"model name {name!r} is already registered to {existing!r}")
    if existing is cls:
        raise ValueError(f"model {cls!r} is already registered under {name!r}")
    MODEL_REGISTRY[name] = cls
    return cls


from .sumOfExponentials import SumOfExponentials  # noqa: E402
from .powerLaw import PowerLaw  # noqa: E402

registerModel(SumOfExponentials)
registerModel(PowerLaw)
