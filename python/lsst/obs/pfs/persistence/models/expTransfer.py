"""Exponential classes with a transfer at each illumination (EXPTRANSFER).

Trapped charge sits in classes of fixed emission time ``tau_j``; between
illuminations it only decays, which is the engine's part. An illumination
delivering a dose ``D`` over ``L`` seconds changes the classes in three steps:

1. the charge already trapped decays through the exposure,
   ``a_j -> a_j exp(-L/tau_j)``;
2. redistribution: a fraction ``rho_j D/(D + Dr)`` of each class leaves it and
   is put back in the shape of the illumination's own capture spectrum. Charge
   is conserved: slowly releasing charge is re-emitted sooner;
3. capture: class ``j`` gains ``amplitude D c_j f_j(L) exp(kappa_j S/(S + S0))``,
   where ``f_j(L) = (1 - exp(-x))/x`` with ``x = L/tau_j`` is the fraction of
   charge captured steadily over ``L`` still trapped at its end, and ``S`` is
   the charge stored after step 1, so stored charge changes how new charge is
   shared between classes.

``c`` is the impulse capture per e- of the *set* whose lamp length is nearest
``L`` in log: each set is the spectrum fitted to flashes of one length. The
shape redistributed charge takes is ``c f(L)`` normalised, the spectrum
stored at the end of the illumination.

The fraction moved depends on the whole exposure's dose and is not additive:
two halves of an exposure would move more than the whole. An exposure is one
event, and the engine calls `ExpTransfer.illuminate` once per exposure.

With ``rho = 0`` (or ``Dr`` infinite) and ``kappa = 0`` the form is
`~lsst.obs.pfs.persistence.models.SumOfExponentials` with
``alpha = amplitude c``.

The research model is expModel's ``transfer.py`` (x-run fits B, C, F, Cs, Fs;
its model D, which loses the moved charge, is not this form).
`ExpTransfer.fromResearch` converts a fit's result.
"""

from __future__ import annotations

from typing import Any, Mapping, Optional, Tuple

import numpy as np
from astropy.io import fits

from ..grids import BlockGrid, Parameter, nativeArray, parametersFromHdus
from .base import ModelFormBase, checkTau, linearIlluminate
from .registry import registerModel

__all__ = ("ExpTransfer", "RESEARCH_LAMP", "KAPPA_GROUP_EDGES")

#: Lamp length, s, of each research spectrum set: the x-runs and the IIS sets.
RESEARCH_LAMP = {"x03s_01": 3.0, "x10s_03": 9.0, "x30s_01": 30.0,
                 "3 s": 3.0, "10 s": 9.0, "30 s": 30.0, "120 s": 120.0}

#: Research fits share one kappa per tau group: below 100 s, 100 s to 1e4 s, above.
KAPPA_GROUP_EDGES = (100.0, 1.0e4)


def _fill(tau: np.ndarray, duration: float) -> np.ndarray:
    """``(1 - exp(-x))/x``, ``x = duration/tau``: steadily captured charge still trapped at the end."""
    return linearIlluminate(np.zeros(len(tau)), tau, 1.0, 1.0, duration)


def _sumClasses(values: np.ndarray) -> np.ndarray:
    """Sum over the leading (class) axis, in class order whatever the memory layout.

    ``values.sum(axis=0)`` adds in a different order when the class axis is
    innermost in memory, which changes the last bit; a pixel's result must not
    depend on how its band was gathered.
    """
    total = values[0]
    for plane in values[1:]:
        total = total + plane
    return total


@registerModel
class ExpTransfer(ModelFormBase):
    """Exponential decay between illuminations, a transfer at each.

    Parameters
    ----------
    tau : `np.ndarray`
        ``(nClass,)`` time constants, s, strictly ascending.
    setDurations : `np.ndarray`
        ``(nSet,)`` lamp length of each capture spectrum, s, positive and
        strictly ascending. An illumination uses the set nearest its duration
        in log.
    capture : `~lsst.obs.pfs.persistence.grids.Parameter`
        Impulse capture per e- of dose, per set and class: values
        ``(nSet, nClass)`` followed by the grid's unit axes. Non-negative, and
        every set's spectrum has charge in it.
    rho : `~lsst.obs.pfs.persistence.grids.Parameter`
        ``(nClass,)``: the fraction of each class redistributed by a dose far
        above ``Dr``, in [0, 1].
    Dr : `~lsst.obs.pfs.persistence.grids.Parameter`
        Dose, e-, at which half of ``rho`` is redistributed; positive, infinite
        for none.
    kappa : `~lsst.obs.pfs.persistence.grids.Parameter`
        ``(nClass,)``: log of the capture factor once the stored charge is far
        above ``S0``; finite.
    S0 : `~lsst.obs.pfs.persistence.grids.Parameter`
        Stored charge, e-, at which the capture factor is half on; positive.
    amplitude : `~lsst.obs.pfs.persistence.grids.Parameter`
        Scale on capture (the detector's response at the pixel); non-negative.

    Any parameter may be NaN (no value): the engine does not illuminate there.
    """

    modelName = "EXPTRANSFER"
    version = 1
    parameterNames = ("capture", "rho", "Dr", "kappa", "S0", "amplitude")

    def __init__(self, tau: np.ndarray, setDurations: np.ndarray, capture: Parameter, rho: Parameter,
                 Dr: Parameter, kappa: Parameter, S0: Parameter, amplitude: Parameter) -> None:
        setDurations = np.asarray(setDurations, dtype=float)
        if setDurations.ndim != 1 or setDurations.size == 0:
            raise ValueError(f"setDurations must be a non-empty 1-d array, got shape {setDurations.shape}")
        if not np.all(np.isfinite(setDurations) & (setDurations > 0.0)):
            raise ValueError(f"set durations must be positive and finite, got {setDurations}")
        if np.any(np.diff(setDurations) <= 0.0):
            raise ValueError(f"set durations must be strictly ascending, got {setDurations}")
        self.setDurations = setDurations
        super().__init__(tau, capture=capture, rho=rho, Dr=Dr, kappa=kappa, S0=S0, amplitude=amplitude)

    @property
    def nSet(self) -> int:
        """Number of capture spectra (`int`)."""
        return len(self.setDurations)

    def _validate(self) -> None:
        self._requireLeadingShape("capture", (self.nSet, self.nClass))
        for name in ("rho", "kappa"):
            self._requireLeadingShape(name, (self.nClass,))
        for name in ("Dr", "S0", "amplitude"):
            self._requireLeadingShape(name, ())
        values = {name: parameter.values for name, parameter in self.parameters.items()}
        # Comparisons with NaN are False, so undefined values pass every check.
        capture = values["capture"]
        if np.any(capture < 0.0) or np.any(np.isinf(capture)):
            raise ValueError("capture must be non-negative and finite")
        if np.any(capture.sum(axis=1) <= 0.0):
            raise ValueError("every set's capture spectrum must hold some charge")
        if np.any(values["rho"] < 0.0) or np.any(values["rho"] > 1.0):
            raise ValueError("rho must lie in [0, 1]")
        for name in ("Dr", "S0"):
            if np.any(values[name] <= 0.0):
                raise ValueError(f"{name} must be positive")
        if np.any(np.isinf(values["kappa"])):
            raise ValueError("kappa must be finite")
        if np.any(values["amplitude"] < 0.0) or np.any(np.isinf(values["amplitude"])):
            raise ValueError("amplitude must be non-negative and finite")

    def setIndex(self, duration: float) -> int:
        """The set an illumination of ``duration`` s uses: nearest in log, the shortest for an impulse."""
        if duration < 0.0:
            raise ValueError(f"duration must not be negative, got {duration}")
        if duration == 0.0:
            return 0
        return int(np.argmin(np.abs(np.log(duration/self.setDurations))))

    def illuminate(self, trapped: np.ndarray, illumination: np.ndarray, duration: float,
                   params: Mapping[str, np.ndarray]) -> np.ndarray:
        """See `PersistenceModelForm.illuminate` and the module's three steps."""
        if duration < 0.0:
            raise ValueError(f"duration must not be negative, got {duration}")
        trapped = np.asarray(trapped, dtype=float)
        illumination = np.asarray(illumination, dtype=float)
        perClass = (-1,) + (1,)*(trapped.ndim - 1)
        decayed = trapped*np.exp(-duration/self.tau.reshape(perClass))
        stored = _sumClasses(decayed)

        spectrum = params["capture"][self.setIndex(duration)]*_fill(self.tau, duration).reshape(perClass)
        moving = params["rho"]*(illumination/(illumination + params["Dr"]))
        moved = _sumClasses(moving*decayed)
        factor = np.exp(params["kappa"]*(stored/(stored + params["S0"])))
        captured = params["amplitude"]*illumination*spectrum*factor
        return decayed*(1.0 - moving) + moved*(spectrum/_sumClasses(spectrum)) + captured

    def toFitsHdus(self) -> list:
        """``TAU``, ``SETDUR`` (the set durations, s), then one HDU per parameter."""
        hdus = super().toFitsHdus()
        setHdu = fits.ImageHDU(data=np.asarray(self.setDurations, dtype=np.float64), name="SETDUR")
        setHdu.header["COMMENT"] = "Lamp length of each capture spectrum, seconds, ascending"
        return hdus[:1] + [setHdu] + hdus[1:]

    @classmethod
    def fromFitsHdus(cls, hdus: fits.HDUList) -> "ExpTransfer":
        """Rebuild from the HDUs `toFitsHdus` wrote."""
        return cls(nativeArray(hdus["TAU"].data), nativeArray(hdus["SETDUR"].data),
                   **parametersFromHdus(hdus, cls.parameterNames))

    @classmethod
    def fromResearch(cls, result: Mapping[str, Any], tau: np.ndarray,
                     shape: Tuple[int, int] = (4096, 4096), amplitude: Optional[Parameter] = None,
                     lamp: Mapping[str, float] = RESEARCH_LAMP) -> "ExpTransfer":
        """The form from one research transfer fit, every parameter global.

        Parameters
        ----------
        result : mapping
            One model's entry of a research fit's results (``transfer-n<d>.json``):
            ``kind``; ``c``, set name -> charge stored at lamp-off per e- of a
            flash of that set's lamp length, per class; ``scale``, the
            per-position amplitudes; and, when the kind has them, ``rho`` (per
            class), ``Dr``, ``kappa`` (one per tau group, `KAPPA_GROUP_EDGES`)
            and ``S0``.
        tau : `np.ndarray`
            ``(nClass,)`` the classes the fit was evaluated on.
        shape : `tuple` of `int`
            ``(H, W)`` of the image the global parameters cover.
        amplitude : `~lsst.obs.pfs.persistence.grids.Parameter`, optional
            The amplitude, e.g. per position or column. By default it is 1
            everywhere and the geometric mean of the fit's scales goes into
            the spectra.
        lamp : mapping
            Set name -> lamp length, s.

        Raises
        ------
        ValueError
            For model D (it loses the moved charge), an unknown set, two sets
            of one lamp length, or a per-class value off the grid.
        """
        tau = checkTau(tau)
        nClass = len(tau)
        if result.get("kind") == "D":
            raise ValueError("research model D loses the redistributed charge; EXPTRANSFER conserves it")
        names = list(result["c"])
        unknown = [name for name in names if name not in lamp]
        if unknown:
            raise ValueError(f"no lamp length for research sets {unknown}")
        durations = np.array([lamp[name] for name in names], dtype=float)
        order = np.argsort(durations, kind="stable")
        durations = durations[order]
        if np.any(np.diff(durations) <= 0.0):
            raise ValueError(f"two research sets share a lamp length: {dict(zip(names, durations))}")
        spectra = [np.asarray(result["c"][names[i]], dtype=float) for i in order]
        if any(spectrum.shape != (nClass,) for spectrum in spectra):
            raise ValueError(f"research spectra must have {nClass} classes")
        capture = np.array([spectrum/_fill(tau, length) for spectrum, length in zip(spectra, durations)])

        grid = BlockGrid(*shape)

        def globalParameter(value: Any) -> Parameter:
            value = np.asarray(value, dtype=float)
            return Parameter(value.reshape(value.shape + (1, 1)), grid)

        if amplitude is None:
            scales = np.array(list(result["scale"].values()), dtype=float)
            capture = capture*np.exp(np.mean(np.log(scales)))
            amplitude = globalParameter(1.0)

        rho = np.asarray(result.get("rho", np.zeros(nClass)), dtype=float)
        if rho.shape != (nClass,):
            raise ValueError(f"research rho must have {nClass} classes, got {rho.shape}")
        Dr = float(result["Dr"]) if "rho" in result else np.inf
        if "kappa" in result:
            group = np.searchsorted(np.array(KAPPA_GROUP_EDGES), tau, side="right")
            kappa = np.asarray(result["kappa"], dtype=float)[group]
            S0 = float(result["S0"])
        else:
            kappa = np.zeros(nClass)
            S0 = np.inf
        return cls(tau, durations, capture=globalParameter(capture), rho=globalParameter(rho),
                   Dr=globalParameter(Dr), kappa=globalParameter(kappa), S0=globalParameter(S0),
                   amplitude=amplitude)
