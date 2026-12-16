"""Correction of charge-transfer inefficiency (CTI) in the PFS CCDs

The b and r (and m, which is the r CCD) CCDs lose charge to traps in the
parallel transfer and release it into later rows, which shifts faint lines
away from the amplifier by up to ~0.1 pix (PIPE2D-2069). The traps are
described by a volume-driven model (`lsst.obs.pfs.cti.TrapModel`) per
amplifier and transfer direction, measured from arc exposure-time ladders.

The models are read from a JSON or YAML file (``CtiCorrectionConfig.filename``;
by default ``pfs/cti/ctiParams.json`` in this package; e.g., the ``ctiParams``
dataset written by drp_stella's ``FitCtiTask``), which has the form::

    {
        "chargeScale": 1000.0,
        "numExpress": 5,
        "devices": {
            "b1": {
                "parallel": {
                    "tau": [0.5], "beta": [0.2], "threshold": 10.0,
                    "apply": true,
                    "amps": {"0": {"density": [0.0046]}, ...}
                },
                "serial": {...}
            },
            ...
        }
    }

Devices are named by the CCD (the ``m`` arm uses the ``r`` CCD's models).
Models with ``"apply": false`` are not used.

The correction is applied to each amplifier's data region in the raw layout,
after overscan subtraction and before CCD assembly, in electrons.
The number of parallel (serial) transfers of a pixel is its row (column)
index in readout order in the raw segment, counting the rows (columns) read
before the data region.
"""

import json
import os
from types import SimpleNamespace
from typing import Dict, Optional

import numpy as np
import yaml

from lsst.pex.config import Config, Field
from lsst.pipe.base import Task
from lsst.utils import getPackageDir

from .cti import TrapModel

__all__ = ("readCtiModels", "makeCtiModels", "ampReadoutOrder", "CtiCorrectionConfig", "CtiCorrectionTask")


DIRECTIONS = ("parallel", "serial")


def ctiDeviceName(detectorName: str) -> str:
    """Name of the CCD, for looking up its CTI models

    The ``m`` arm uses the ``r`` CCD.

    Parameters
    ----------
    detectorName : `str`
        Name of the detector, e.g., ``b1``, ``m3``.

    Returns
    -------
    device : `str`
        Name of the CCD, e.g., ``b1``, ``r3``.
    """
    if detectorName.startswith("m"):
        return "r" + detectorName[1:]
    return detectorName


def readCtiModels(filename: str, onlyApplied: bool = True) -> Dict[str, Dict[str, Dict[int, TrapModel]]]:
    """Read CTI models from a JSON or YAML file

    Parameters
    ----------
    filename : `str`
        Name of the file: JSON, or YAML if the extension is ``.yaml`` or
        ``.yml`` (as written by the butler for the ``ctiParams`` dataset).
    onlyApplied : `bool`, optional
        Only read models flagged to be applied?

    Returns
    -------
    models : `dict` [`str`: `dict` [`str`: `dict` [`int`: `TrapModel`]]]
        Trap models, indexed by device (e.g., ``b1``), direction
        (``parallel`` or ``serial``) and amplifier index.
    """
    with open(filename) as fd:
        if os.path.splitext(filename)[1].lower() in (".yaml", ".yml"):
            params = yaml.safe_load(fd)
        else:
            params = json.load(fd)
    return makeCtiModels(params, onlyApplied)


def makeCtiModels(params: dict, onlyApplied: bool = True) -> Dict[str, Dict[str, Dict[int, TrapModel]]]:
    """Make CTI models from their parameters

    Parameters
    ----------
    params : `dict`
        Parameters of the CTI models, in the format described in the module
        documentation.
    onlyApplied : `bool`, optional
        Only make models flagged to be applied?

    Returns
    -------
    models : `dict` [`str`: `dict` [`str`: `dict` [`int`: `TrapModel`]]]
        Trap models, indexed by device (e.g., ``b1``), direction
        (``parallel`` or ``serial``) and amplifier index.
    """
    chargeScale = float(params.get("chargeScale", 1000.0))
    numExpress = int(params.get("numExpress", 5))
    models: Dict[str, Dict[str, Dict[int, TrapModel]]] = {}
    for device, directions in params["devices"].items():
        models[device] = {}
        for direction, values in directions.items():
            if direction not in DIRECTIONS:
                raise RuntimeError(f"Unrecognised CTI direction for {device}: {direction}")
            if onlyApplied and not values.get("apply", True):
                continue
            tau = np.atleast_1d(np.array(values["tau"], dtype=float))
            beta = np.broadcast_to(np.atleast_1d(np.array(values["beta"], dtype=float)), tau.shape).copy()
            threshold = float(values.get("threshold", 0.0))
            ampModels = {}
            for amp, ampValues in values["amps"].items():
                density = np.atleast_1d(np.array(ampValues["density"], dtype=float))
                if not np.all(np.isfinite(density)):
                    continue
                ampModels[int(amp)] = TrapModel(density, tau, beta, threshold, chargeScale, numExpress)
            models[device][direction] = ampModels
    return models


def ampReadoutOrder(amp) -> SimpleNamespace:
    """Readout order of an amplifier's raw segment

    Parameters
    ----------
    amp : `lsst.afw.cameraGeom.Amplifier`
        Amplifier.

    Returns
    -------
    reverseRows : `bool`
        Are the rows of the raw segment read out from the top (last row
        first)? This is the case if the parallel overscan is below the data.
    reverseColumns : `bool`
        Are the columns of the raw segment read out from the right (last
        column first)? This is the case if the serial overscan is to the left
        of the data.
    """
    data = amp.getRawDataBBox()
    serial = amp.getRawHorizontalOverscanBBox()
    parallel = amp.getRawVerticalOverscanBBox()
    reverseRows = parallel.getHeight() > 0 and parallel.getMinY() < data.getMinY()
    reverseColumns = serial.getWidth() > 0 and serial.getMinX() < data.getMinX()
    return SimpleNamespace(reverseRows=reverseRows, reverseColumns=reverseColumns)


class CtiCorrectionConfig(Config):
    """Configuration for CtiCorrectionTask"""

    filename = Field(
        dtype=str,
        default=os.path.join("pfs", "cti", "ctiParams.json"),
        doc="JSON file with the CTI models; relative paths are relative to the obs_pfs package",
    )
    doParallel = Field(dtype=bool, default=True, doc="Correct parallel CTI?")
    doSerial = Field(dtype=bool, default=False, doc="Correct serial CTI?")
    iterations = Field(dtype=int, default=3, doc="Number of iterations for inverting the trap model")
    requireModel = Field(
        dtype=bool,
        default=True,
        doc="Raise an exception if there's no model for a CCD (otherwise, log a warning)?",
    )


class CtiCorrectionTask(Task):
    """Correct an exposure's raw amplifier segments for CTI

    The correction is the inverse of the trap model: the serial correction
    (if any) is applied first, and then the parallel correction, the reverse
    of the order of the readout.
    """

    ConfigClass = CtiCorrectionConfig
    _DefaultName = "cti"

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._models: Optional[Dict[str, Dict[str, Dict[int, TrapModel]]]] = None

    @property
    def filename(self) -> str:
        """Full path to the JSON file with the CTI models"""
        filename = os.path.expandvars(self.config.filename)
        if not os.path.isabs(filename):
            filename = os.path.join(getPackageDir("obs_pfs"), filename)
        return filename

    @property
    def models(self) -> Dict[str, Dict[str, Dict[int, TrapModel]]]:
        """CTI models, indexed by device, direction and amplifier index"""
        if self._models is None:
            self._models = readCtiModels(self.filename)
        return self._models

    def getModels(self, detectorName: str) -> Optional[Dict[str, Dict[int, TrapModel]]]:
        """Get the CTI models for a detector

        Parameters
        ----------
        detectorName : `str`
            Name of the detector, e.g., ``b1``, ``m3``.

        Returns
        -------
        models : `dict` [`str`: `dict` [`int`: `TrapModel`]], or `None`
            Trap models, indexed by direction (``parallel`` or ``serial``) and
            amplifier index; or `None` if there is no model for the detector.
        """
        models = self.models.get(ctiDeviceName(detectorName))
        if models is None:
            message = f"No CTI model for {detectorName} in {self.filename}"
            if self.config.requireModel:
                raise RuntimeError(message)
            self.log.warning(message)
        return models

    def run(self, exposure, amp) -> bool:
        """Correct an amplifier's data region for CTI, in place

        The exposure must be in the raw layout, with the overscan subtracted.
        The pixel values are converted to electrons with the amplifier's gain
        for the correction, and converted back afterwards.

        The correction is computed on an array the size of the amplifier's
        raw segment, so that the number of transfers counts the rows (columns)
        read before the data region, as in the measurement of the models.
        Outside the data region the array is zero: the prescan and overscan
        are empty, and whatever ISR has done to them doesn't matter.

        Parameters
        ----------
        exposure : `lsst.afw.image.Exposure`
            Raw exposure, overscan-subtracted (ADU).
        amp : `lsst.afw.cameraGeom.Amplifier`
            Amplifier to correct.

        Returns
        -------
        corrected : `bool`
            Was a correction applied?
        """
        detector = exposure.getDetector()
        models = self.getModels(detector.getName())
        if models is None:
            return False
        ampIndex = [aa.getName() for aa in detector].index(amp.getName())
        serial = models.get("serial", {}).get(ampIndex) if self.config.doSerial else None
        parallel = models.get("parallel", {}).get(ampIndex) if self.config.doParallel else None
        if serial is None and parallel is None:
            return False

        order = ampReadoutOrder(amp)
        gain = amp.getGain()
        raw = amp.getRawBBox()
        dataBox = amp.getRawDataBBox()
        rows = slice(dataBox.getMinY() - raw.getMinY(), dataBox.getMaxY() + 1 - raw.getMinY())
        columns = slice(dataBox.getMinX() - raw.getMinX(), dataBox.getMaxX() + 1 - raw.getMinX())
        data = exposure.image[dataBox].array  # view
        electrons = np.zeros((raw.getHeight(), raw.getWidth()), dtype=np.float64)
        electrons[rows, columns] = data * gain
        if serial is not None:
            transposed = np.ascontiguousarray(electrons.T)
            transfers = np.arange(transposed.shape[0], dtype=float)
            serial.correct(transposed, transfers, order.reverseColumns, self.config.iterations)
            electrons = np.ascontiguousarray(transposed.T)
        if parallel is not None:
            transfers = np.arange(electrons.shape[0], dtype=float)
            parallel.correct(electrons, transfers, order.reverseRows, self.config.iterations)
        data[:] = electrons[rows, columns] / gain
        self.log.debug(
            "Corrected CTI for %s amp %s (%s)",
            detector.getName(),
            amp.getName(),
            ", ".join(
                name for name, model in (("serial", serial), ("parallel", parallel)) if model is not None
            ),
        )
        return True
