"""Predict the persistence signal in a ramp and remove it.

The correction lands in ``makeNirExposure`` on the linearized cumulative cube,
before it is differenced into deltas. Two constraints shape this module:

* **Linear space.** Trapped charge released into the well adds to the
  photocharge, and that addition is linear only after the nonlinearity has
  been undone. Subtracting before linearization would apply a linear
  correction to a nonlinearly-transformed quantity.
* **Memory.** A 4096x4096x100 ramp is 6.7 GB, and the surrounding code already
  peaks around 22 GB. The subtraction therefore walks reads and works in
  place, in the style of ``PfsIsrTask.subtractDarkCube``; it never builds a
  second cube.

Landing here also puts the correction ahead of cosmic-ray detection, whose
outlier population is known to be contaminated by persistence echoes.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

from .state import TrapState

__all__ = ("predictCube", "subtractPersistence")


def _checkReadTimes(readTimes: np.ndarray) -> np.ndarray:
    readTimes = np.asarray(readTimes, dtype=float)
    if readTimes.ndim != 1 or readTimes.size == 0:
        raise ValueError(f"readTimes must be a non-empty 1-d array, got {readTimes.shape}")
    if readTimes[0] <= 0.0:
        raise ValueError(
            f"read times are measured from the ramp start and must be positive, "
            f"got {readTimes[0]}"
        )
    if np.any(np.diff(readTimes) <= 0.0):
        raise ValueError("read times must be strictly increasing")
    return readTimes


def predictCube(
    state: TrapState,
    readTimes: np.ndarray,
    capture: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Cumulative persistence signal at each read of a ramp.

    Materializes the whole cube, so this is for diagnostics and tests. The
    production path is :func:`subtractPersistence`, which never holds more
    than one read at a time.

    Parameters
    ----------
    state : `TrapState`
        Trap populations at the start of the ramp. **Advanced in place** to
        the end of the ramp; pass ``state.copy()`` to keep the original.
    readTimes : `np.ndarray`
        ``(N,)`` seconds from the ramp start to the completion of each read,
        strictly increasing — see `PfsRaw.readTimes`.
    capture : `np.ndarray`, optional
        ``(nComponents, ...)`` capture rate during this ramp, from the model's
        ``captureRate``. This is the light the exposure is *itself*
        collecting, some of which is trapped and released again before the
        ramp ends. A second-order effect, and `None` omits it.

    Returns
    -------
    cube : `np.ndarray`
        ``(..., N)`` cumulative persistence charge, in the units of the
        trapped populations.
    """
    readTimes = _checkReadTimes(readTimes)
    pixelShape = state.trapped.shape[1:]
    cube = np.zeros(pixelShape + (len(readTimes),), dtype=float)

    total = np.zeros(pixelShape, dtype=float)
    previous = 0.0
    for k, time in enumerate(readTimes):
        total += state.expose(time - previous, capture=capture)
        cube[..., k] = total
        previous = time
    return cube


def subtractPersistence(
    cube: np.ndarray,
    state: TrapState,
    readTimes: np.ndarray,
    capture: Optional[np.ndarray] = None,
    gain: float = 1.0,
) -> None:
    """Subtract the predicted persistence from a cumulative ramp, in place.

    One read at a time and no transient ramp-sized buffer, matching
    ``PfsIsrTask.subtractDarkCube``.

    Parameters
    ----------
    cube : `np.ndarray`
        ``(H, W, N)`` cumulative ramp — the time axis is last, as everywhere
        between ramp ingest and the delta conversion. Modified in place, and
        its dtype is preserved.
    state : `TrapState`
        Trap populations at the start of the ramp. **Advanced in place** to
        the end of the ramp, so it can be carried forward to the next
        exposure; pass ``state.copy()`` to keep the original.
    readTimes : `np.ndarray`
        ``(N,)`` seconds from the ramp start, strictly increasing.
    capture : `np.ndarray`, optional
        Capture rate during this ramp; see :func:`predictCube`.
    gain : `float`
        Electrons per ADU. The model is fitted in electrons while the ramp at
        this point is still in ADU, so the prediction is divided by the gain
        before subtraction — the same conversion, in the same direction, that
        the dark subtraction makes.
    """
    readTimes = _checkReadTimes(readTimes)
    if cube.shape[-1] != len(readTimes):
        raise ValueError(
            f"cube has {cube.shape[-1]} reads but {len(readTimes)} read times were given"
        )
    pixelShape = state.trapped.shape[1:]
    if cube.shape[:-1] != pixelShape:
        raise ValueError(
            f"cube pixel shape {cube.shape[:-1]} does not match the trap state {pixelShape}"
        )
    if not gain > 0.0:
        raise ValueError(f"gain must be positive, got {gain}")

    total = np.zeros(pixelShape, dtype=float)
    scratch = np.empty(pixelShape, dtype=cube.dtype)
    previous = 0.0
    for k, time in enumerate(readTimes):
        total += state.expose(time - previous, capture=capture)
        # Down-cast into a reused buffer so the strided write below stays in
        # the cube's own dtype and costs one allocation for the whole ramp.
        np.divide(total, gain, out=scratch, casting="unsafe")
        cube[..., k] -= scratch
        previous = time
