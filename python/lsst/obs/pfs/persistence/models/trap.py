"""The trap population: saturating capture with redistribution.

Each pixel holds trap classes ``j`` with emission times ``tau_j``. While the
pixel collects charge at rate :math:`\\phi`, class ``j`` holds trapped charge
:math:`m_j` obeying

.. math::

    dm_j/dt = \\phi c_j u_j S^{\\alpha - 1} - m_j/\\tau_j, \\qquad
    u_j = 1 - m_j/N_j, \\qquad S = \\sum_k c_k u_k \\Big/ \\sum_k c_k

and releases :math:`m_j/\\tau_j`. The parameters, each on its own grid:

- ``capture`` (:math:`c_j`): the fraction of the collected charge class ``j``
  captures while the traps are empty;
- ``dsat``: the capacity in dose units, e-: class ``j`` holds at most
  :math:`N_j = d_{sat} c_j t_j \\sum_k c_k / \\sum_k c_k t_k` with the tilt
  :math:`t_j = \\tau_j^\\beta`, so that :math:`\\sum_j N_j = d_{sat} \\sum_j c_j`;
  infinite for no saturation;
- ``alpha``: 1, the classes fill independently; 0, the capture rate is fixed
  and redistributed over the free traps, so the charge the full classes
  cannot take goes into the others;
- ``beta``: the tilt of the capacity with tau; negative gives the slow
  classes less room, so they fill first;
- ``responseScale``: multiplies capture and capacity alike, so it scales the
  release without changing its shape.

Without saturation the form is linear: `SumOfExponentials` with
``alpha_j = responseScale * capture_j``.

Through an illumination of duration ``T`` the form takes ``n`` equal steps,
``n = ceil(T/maxStep)`` held between ``minSteps`` and ``maxSteps``. In each
step the capture rate is held at its value at the step's start, every class
relaxes exactly toward it, and capture takes no class past its capacity (a
class already above it, which these parameters cannot produce, only decays).
These are the steps the research fits use (``TrapModel.flash`` in the
trapModel research code), so a fit's parameters give its own predictions. The
step count depends only on the duration, and every sum over classes is taken
in a fixed order, so a pixel's result does not depend on the pixels processed
with it, to the last bit. A zero duration is the limit of the same steps with
no decay during them.
"""

from __future__ import annotations

import re
from typing import Any, Mapping, Optional, Tuple

import numpy as np
from astropy.io import fits

from ..grids import BlockGrid, Parameter, nativeArray, parametersFromHdus
from .base import SHARED_TAU, ModelFormBase, checkTau
from .registry import registerModel

__all__ = ("TrapPopulation",)

#: Classes of a research parameter file that does not record its own: five
#: per decade from 10**0.5 s to 10**6.5 s.
RESEARCH_DEFAULT_TAU = 10.0**np.arange(0.5, 6.51, 0.2)


def _classSum(values: np.ndarray) -> np.ndarray:
    """Sum over the leading (class) axis, adding the classes in order.

    numpy's reduction order depends on the array's layout, so a pixel in a
    band and the same pixel gathered into a row can differ in the last bit;
    adding one class at a time gives the same bits for any layout.
    """
    total = np.array(values[0], dtype=float)
    for slab in values[1:]:
        total += slab
    return total


@registerModel
class TrapPopulation(ModelFormBase):
    """A finite trap population per pixel, filled with redistribution.

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nClass,)`` time constants, s, strictly ascending.
    capture : `~lsst.obs.pfs.persistence.grids.Parameter`
        Low-dose capture fraction per class, dimensionless: values
        ``(nClass,)`` followed by the grid's unit axes.
    dsat : `~lsst.obs.pfs.persistence.grids.Parameter`
        Capacity in dose units, e-, positive; infinite for no saturation.
    alpha : `~lsst.obs.pfs.persistence.grids.Parameter`
        Redistribution exponent: 1, independent classes; 0, a fixed capture
        rate shared among the free traps.
    beta : `~lsst.obs.pfs.persistence.grids.Parameter`
        Tilt of the capacity with tau.
    responseScale : `~lsst.obs.pfs.persistence.grids.Parameter`
        Scale of capture and capacity together, non-negative.
    maxStep : `float`
        Longest integration step through an illumination, s.
    minSteps, maxSteps : `int`
        Fewest and most steps through one illumination.
    """

    modelName = "TRAP"
    version = 1
    parameterNames = ("capture", "dsat", "alpha", "beta", "responseScale")

    #: Floor on the free fraction ``S`` in the redistribution factor
    #: ``S**(alpha - 1)``, which grows without bound as the traps fill.
    MIN_FREE = 1.0e-6

    def __init__(self, tau: np.ndarray, capture: Parameter, dsat: Parameter, alpha: Parameter,
                 beta: Parameter, responseScale: Parameter, maxStep: float = 0.5, minSteps: int = 4,
                 maxSteps: int = 200) -> None:
        self.maxStep = float(maxStep)
        self.minSteps = int(minSteps)
        self.maxSteps = int(maxSteps)
        super().__init__(tau, capture=capture, dsat=dsat, alpha=alpha, beta=beta,
                         responseScale=responseScale)

    def _validate(self) -> None:
        self._requireLeadingShape("capture", (self.nClass,))
        for name in ("dsat", "alpha", "beta", "responseScale"):
            self._requireLeadingShape(name, ())
        # NaN marks a pixel in no group of a LabelGrid; comparisons with it are False.
        if np.any(self.parameters["capture"].values < 0.0):
            raise ValueError("capture fractions must not be negative")
        if np.any(self.parameters["dsat"].values <= 0.0):
            raise ValueError("dsat must be positive (infinite for no saturation)")
        if np.any(self.parameters["responseScale"].values < 0.0):
            raise ValueError("responseScale must not be negative")
        if not (np.isfinite(self.maxStep) and self.maxStep > 0.0):
            raise ValueError(f"maxStep must be positive and finite, got {self.maxStep}")
        if not 1 <= self.minSteps <= self.maxSteps:
            raise ValueError(f"need 1 <= minSteps <= maxSteps, got {self.minSteps}, {self.maxSteps}")

    def nSteps(self, duration: float) -> int:
        """Integration steps through an illumination of ``duration`` s."""
        return int(np.clip(np.ceil(duration/self.maxStep), self.minSteps, self.maxSteps))

    def capacity(self, params: Mapping[str, np.ndarray]) -> np.ndarray:
        """The most charge each class can hold, e-.

        Parameters
        ----------
        params : `dict` [`str`, `np.ndarray`]
            This form's parameters expanded to pixels
            (`~lsst.obs.pfs.persistence.grids.expandParameters`).

        Returns
        -------
        capacity : `np.ndarray`
            ``(nClass, ...)``: infinite where ``dsat`` is, zero for a class
            that captures nothing.
        """
        return self._capacity(params["capture"]*params["responseScale"], params["dsat"], params["beta"])

    def _classAxis(self, ndim: int) -> np.ndarray:
        return self.tau.reshape((-1,) + (1,)*(ndim - 1))

    def _capacity(self, capture: np.ndarray, dsat: np.ndarray, beta: np.ndarray) -> np.ndarray:
        # The tilt's scale cancels in the normalisation; tau is taken relative
        # to the grid's geometric middle to keep tau**beta near one.
        middle = np.sqrt(self.tau[0]*self.tau[-1])
        weighted = capture*(self._classAxis(capture.ndim)/middle)**beta
        total = _classSum(weighted)
        norm = np.divide(_classSum(capture), total, out=np.zeros_like(total), where=total > 0.0)
        # An undefined dsat (NaN) leaves the capacity, and so the state, undefined.
        unlimited = np.isposinf(dsat)
        capacity = np.where(unlimited, 0.0, dsat)*weighted*norm
        return np.where(unlimited, np.inf, capacity)

    def illuminate(self, trapped: np.ndarray, illumination: np.ndarray, duration: float,
                   params: Mapping[str, np.ndarray]) -> np.ndarray:
        """See `PersistenceModelForm.illuminate`."""
        if not duration >= 0.0:
            raise ValueError(f"duration must not be negative, got {duration}")
        # Every step works class by class on the per-class arrays, so they are
        # made C-ordered (classes outermost) whatever layout they arrive in:
        # the engine's gathered rows have the class axis innermost, which runs
        # several times slower.
        capture = np.multiply(params["capture"], params["responseScale"], order="C")
        capacity = self._capacity(capture, params["dsat"], params["beta"])
        exponent = params["alpha"] - 1.0
        total = _classSum(capture)
        invTotal = np.divide(1.0, total, out=np.zeros_like(total), where=total > 0.0)
        # 1/N, zero where the capacity is unlimited; a class with no capacity
        # captures nothing, whatever its fill.
        invCapacity = np.divide(1.0, capacity, out=np.zeros_like(capacity),
                                where=(capacity > 0.0) & np.isfinite(capacity))

        nSteps = self.nSteps(duration)
        x = (duration/nSteps)/self._classAxis(np.ndim(trapped))
        decay = np.exp(-x)
        # The fraction of a step's capture still held at its end, (1 - e^-x)/x.
        held = -np.expm1(-x)/np.where(x > 0.0, x, 1.0) if duration > 0.0 else np.ones_like(x)
        dose = np.maximum(illumination, 0.0)/nSteps

        trapped = np.array(trapped, dtype=float, order="C")
        gain = np.empty_like(trapped)
        ceiling = np.empty_like(trapped)
        for _ in range(nSteps):
            np.multiply(trapped, invCapacity, out=gain)
            np.subtract(1.0, gain, out=gain)
            np.clip(gain, 0.0, 1.0, out=gain)
            gain *= capture
            free = _classSum(gain)*invTotal
            gain *= dose*np.maximum(free, self.MIN_FREE)**exponent
            gain *= held
            trapped *= decay
            np.maximum(capacity, trapped, out=ceiling)
            trapped += gain
            np.minimum(trapped, ceiling, out=trapped)
        return trapped

    def toFitsHdus(self) -> list:
        """The base HDUs, with the integration settings on ``TAU``."""
        hdus = super().toFitsHdus()
        header = hdus[0].header
        header["STEPMAX"] = (self.maxStep, "longest integration step through a light, s")
        header["NSTEPMIN"] = (self.minSteps, "fewest integration steps through a light")
        header["NSTEPMAX"] = (self.maxSteps, "most integration steps through a light")
        return hdus

    @classmethod
    def fromFitsHdus(cls, hdus: fits.HDUList) -> "TrapPopulation":
        """Rebuild from the HDUs `toFitsHdus` wrote."""
        header = hdus["TAU"].header
        return cls(nativeArray(hdus["TAU"].data), **parametersFromHdus(hdus, cls.parameterNames),
                   maxStep=header["STEPMAX"], minSteps=header["NSTEPMIN"], maxSteps=header["NSTEPMAX"])

    @classmethod
    def fromResearchParameters(cls, research: Mapping[str, Any], shape: Tuple[int, int] = (4096, 4096),
                               tau: Optional[np.ndarray] = SHARED_TAU, **kwargs: Any) -> "TrapPopulation":
        """The form of a research fit's parameter file (applyTrap's ``--trap-params`` npz).

        Parameters
        ----------
        research : `dict` [`str`, `np.ndarray`]
            The file's arrays: ``c0`` .. ``c<n-1>``, the capture per class in
            each of ``n`` equal regions of image x (image column ``x`` is in
            region ``(x*n)//W``); ``best``, (dsat, alpha, beta); and ``tau``,
            the classes (`RESEARCH_DEFAULT_TAU` when absent). Other arrays
            are ignored.
        shape : `tuple` of `int`
            ``(H, W)`` of the image the parameters cover.
        tau : `np.ndarray`, optional
            The classes to carry, by default the engine's shared grid: a
            research class not on it must capture nothing, and a class of it
            the research grid lacks is empty. `None` keeps the research grid.
        **kwargs
            Integration settings (``maxStep``, ``minSteps``, ``maxSteps``).

        Raises
        ------
        ValueError
            If a capturing class is not on ``tau``, or the regions do not
            tile the image's width.
        """
        names = sorted((key for key in research if re.fullmatch(r"c\d+", key)), key=lambda key: int(key[1:]))
        if names != [f"c{r}" for r in range(len(names))] or not names:
            raise ValueError(f"need capture arrays c0, c1, ..., got {names}")
        regions = np.array([np.asarray(research[name], dtype=float) for name in names])
        researchTau = np.asarray(research["tau"], dtype=float) if "tau" in research else RESEARCH_DEFAULT_TAU
        if regions.shape[1] != researchTau.size:
            raise ValueError(f"{regions.shape[1]} capture values per region for {researchTau.size} classes")
        nRegion = len(regions)

        if tau is None:
            tau = checkTau(researchTau)
            capture = regions.T
        else:
            tau = checkTau(tau)
            capture = np.zeros((tau.size, nRegion))
            for k, value in enumerate(researchTau):
                match = np.nonzero(np.isclose(tau, value, rtol=1e-9, atol=0.0))[0]
                if match.size:
                    capture[match[0]] = regions[:, k]
                elif np.any(regions[:, k] != 0.0):
                    raise ValueError(f"research class tau = {value:g} s captures charge but is not "
                                     f"one of {tau}")

        height, width = shape
        whole = BlockGrid(height, width)
        if np.all(regions == regions[0]):
            captureParameter = Parameter(capture[:, :1].reshape(-1, 1, 1), whole)
        elif width % nRegion == 0:
            captureParameter = Parameter(capture.reshape(-1, 1, nRegion), BlockGrid(height, width//nRegion))
        else:
            raise ValueError(f"{nRegion} regions of image x do not tile a width of {width}")

        dsat, alpha, beta = (float(value) for value in np.asarray(research["best"], dtype=float))

        def scalar(value: float) -> Parameter:
            return Parameter(np.full((1, 1), value), whole)

        return cls(tau, capture=captureParameter, dsat=scalar(dsat), alpha=scalar(alpha), beta=scalar(beta),
                   responseScale=scalar(1.0), **kwargs)
