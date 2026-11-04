"""The registry of persistence model forms, keyed by the model file's ``MODEL`` card."""

from __future__ import annotations

from typing import Dict, Type

__all__ = ("MODEL_REGISTRY", "registerModel")

#: Model name -> form class. Each plugin module registers its forms at import.
MODEL_REGISTRY: Dict[str, Type] = {}


def registerModel(cls: Type) -> Type:
    """Register a model form under its ``modelName``; usable as a class decorator.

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
