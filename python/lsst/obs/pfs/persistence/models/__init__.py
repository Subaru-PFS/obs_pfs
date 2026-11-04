"""Persistence model forms, looked up by the name in the model file's ``MODEL`` card."""

from __future__ import annotations

from typing import Dict, Type

from .base import (SHARED_TAU, ModelFormBase, PersistenceModelForm, checkTau,
                   linearIlluminate)

__all__ = ("SHARED_TAU", "PersistenceModelForm", "ModelFormBase", "checkTau",
           "linearIlluminate", "MODEL_REGISTRY", "registerModel", "SumOfExponentials",
           "PowerLaw")

#: Model name -> class, populated by :func:`registerModel` at import time.
MODEL_REGISTRY: Dict[str, Type[PersistenceModelForm]] = {}


def registerModel(cls: Type[PersistenceModelForm]) -> Type[PersistenceModelForm]:
    """Register a model form under its ``modelName``.

    Returns the class, so it can be used as a decorator.

    Raises
    ------
    ValueError
        If the name is already registered: replacing a registered form would
        make an existing file decode as a different model.
    """
    name = cls.modelName
    existing = MODEL_REGISTRY.get(name)
    if existing is not None:
        raise ValueError(f"model name {name!r} is already registered to {existing!r}")
    MODEL_REGISTRY[name] = cls
    return cls


from .sumOfExponentials import SumOfExponentials  # noqa: E402
from .powerLaw import PowerLaw  # noqa: E402

registerModel(SumOfExponentials)
registerModel(PowerLaw)
