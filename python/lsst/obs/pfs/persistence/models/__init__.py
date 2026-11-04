"""Persistence model forms, looked up by the name in the model file's ``MODEL`` card.

A plugin is one module (or subpackage) of this package that registers its
forms with `registerModel` when imported. Every public module here is
imported with the package, so adding a plugin needs no edit to common code.
"""

from __future__ import annotations

import importlib
import pkgutil
from typing import Iterable, List

from .registry import MODEL_REGISTRY, registerModel
from .base import (SHARED_TAU, ModelFormBase, PersistenceModelForm, checkTau,
                   linearIlluminate)

__all__ = ("SHARED_TAU", "PersistenceModelForm", "ModelFormBase", "checkTau",
           "linearIlluminate", "MODEL_REGISTRY", "registerModel", "importPlugins",
           "SumOfExponentials", "PowerLaw")


def importPlugins(packageName: str, path: Iterable[str]) -> List[str]:
    """Import every public module of a package, so its forms register.

    Parameters
    ----------
    packageName : `str`
        The package's import name.
    path : iterable of `str`
        The package's ``__path__``.

    Returns
    -------
    names : `list` [`str`]
        The modules imported, sorted; those starting with ``_`` are skipped.
    """
    names = sorted(f"{packageName}.{info.name}" for info in pkgutil.iter_modules(list(path))
                   if not info.name.startswith("_"))
    for name in names:
        importlib.import_module(name)
    return names


importPlugins(__name__, __path__)

from .sumOfExponentials import SumOfExponentials  # noqa: E402
from .powerLaw import PowerLaw  # noqa: E402
