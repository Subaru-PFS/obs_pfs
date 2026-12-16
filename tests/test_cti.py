import json
import os
import pickle
import unittest

import numpy as np
import yaml

import lsst.utils.tests
from lsst.afw.image import ExposureF
from lsst.geom import Box2I

from lsst.obs.pfs.cti import TrapModel
from lsst.obs.pfs.ctiCorrection import (
    CtiCorrectionTask,
    ampReadoutOrder,
    ctiDeviceName,
    readCtiModels,
)
from lsst.obs.pfs.loadCamera import loadCamera

from testUtils import OBS_PFS_DIR, HAS_DRP_STELLA, requireDrpStella

if HAS_DRP_STELLA:
    from lsst.obs.pfs.isrTask import PfsIsrTask

CTI_FILENAME = os.path.join(OBS_PFS_DIR, "pfs", "cti", "ctiParams.json")


def referenceSimulate(
    image, transfers, density, tau, beta, threshold, chargeScale=1000.0, numExpress=5, maxTransfers=None
):
    """Pure-python implementation of TrapModel.simulate (rows in readout order)

    This is the implementation used to measure the trap models. ``transfers``
    is per row, or per pixel.
    """
    pixels = np.array(image, dtype=float)
    transfers = np.asarray(transfers, dtype=float)
    if transfers.ndim == 1:
        transfers = np.broadcast_to(transfers[:, None], pixels.shape)
    density = np.asarray(density, dtype=float)
    beta = np.asarray(beta, dtype=float)
    release = 1.0 - np.exp(-1.0 / np.asarray(tau, dtype=float))
    block = (transfers.max() if maxTransfers is None else maxTransfers) / numExpress

    def reachable(packet, species):
        level = np.clip(packet - threshold, 0.0, None) / chargeScale
        return density[species] * level ** beta[species]

    for express in range(numExpress):
        multiplier = np.clip(transfers - express * block, 0.0, block)
        occupancy = [reachable(pixels[0], ss) for ss in range(len(density))]
        for row in range(pixels.shape[0]):
            mult = multiplier[row]
            active = mult > 0
            safeMult = np.where(active, mult, 1.0)
            packet = pixels[row]
            for ss in range(len(density)):
                released = np.where(active, occupancy[ss] * release[ss], 0.0)
                occupancy[ss] = occupancy[ss] - released
                packet = packet + released * mult
                capture = np.clip(reachable(packet, ss) - occupancy[ss], 0.0, None)
                capture = np.where(active, np.minimum(capture, np.clip(packet, 0.0, None) / safeMult), 0.0)
                packet = packet - capture * mult
                occupancy[ss] = occupancy[ss] + capture
            pixels[row] = packet
    return pixels


MODELS = [
    dict(density=[0.004], tau=[0.5], beta=[0.1], threshold=10.0),
    dict(density=[0.003, 0.002], tau=[0.5, 2.0], beta=[0.2, 0.4], threshold=10.0),
    dict(density=[0.003], tau=[3.0], beta=[0.3], threshold=0.0),
]


class TrapModelTestCase(lsst.utils.tests.TestCase):
    """Tests of lsst.obs.pfs.cti.TrapModel"""

    def setUp(self):
        self.rng = np.random.RandomState(12345)
        self.numRows = 200
        self.numColumns = 30
        image = self.rng.normal(5.0, 4.0, (self.numRows, self.numColumns))
        image[50:53] += 5000.0  # bright line
        image[120, ::2] += 300.0  # faint line
        image[150:160] -= 30.0  # negative pixels
        self.image = image
        self.transfers = np.arange(self.numRows, dtype=float) + 7

    def makeModel(self, params):
        return TrapModel(
            np.array(params["density"], dtype=float),
            np.array(params["tau"], dtype=float),
            np.array(params["beta"], dtype=float),
            params["threshold"],
        )

    def testSimulate(self):
        """Test that simulate matches the reference implementation"""
        for params in MODELS:
            model = self.makeModel(params)
            for reverse in (False, True):
                with self.subTest(params=params, reverse=reverse):
                    image = self.image.copy()
                    model.simulate(image, self.transfers, reverse)
                    if reverse:
                        expected = referenceSimulate(self.image[::-1], self.transfers[::-1], **params)[::-1]
                    else:
                        expected = referenceSimulate(self.image, self.transfers, **params)
                    self.assertFloatsAlmostEqual(image, expected, atol=1.0e-10, rtol=0.0)
                    # Charge moves from the bright line into the rows read after it
                    line = slice(50, 53)
                    trail = slice(53, 60) if not reverse else slice(43, 50)
                    self.assertLess((image - self.image)[line].sum(), 0)
                    self.assertGreater((image - self.image)[trail].sum(), 0)

    def testPixelTransfers(self):
        """Test simulate with transfers for each pixel"""
        transfers = self.transfers[:, None] + 100.0 * np.arange(self.numColumns)[None, :]
        maxTransfers = transfers.max() + 1000.0
        for params in MODELS:
            model = self.makeModel(params)
            for reverse in (False, True):
                with self.subTest(params=params, reverse=reverse):
                    image = self.image.copy()
                    model.simulate(image, transfers, reverse, maxTransfers)
                    if reverse:
                        expected = referenceSimulate(
                            self.image[::-1], transfers[::-1], **params, maxTransfers=maxTransfers
                        )[::-1]
                    else:
                        expected = referenceSimulate(
                            self.image, transfers, **params, maxTransfers=maxTransfers
                        )
                    self.assertFloatsAlmostEqual(image, expected, atol=1.0e-10, rtol=0.0)

                    # Each column is independent, given the same maxTransfers
                    column = self.image[:, 3:4].copy()
                    model.simulate(column, transfers[:, 3].copy(), reverse, maxTransfers)
                    self.assertFloatsAlmostEqual(column[:, 0], image[:, 3], atol=1.0e-10, rtol=0.0)

                    # Inverse
                    truth = self.image + 50.0
                    corrected = truth.copy()
                    model.simulate(corrected, transfers, reverse, maxTransfers)
                    model.correct(corrected, transfers, reverse, 5, maxTransfers)
                    self.assertFloatsAlmostEqual(corrected, truth, atol=0.05, rtol=0.0)

    def testCorrect(self):
        """Test that correct inverts simulate

        The inverse is unique only if the pixels are well above the threshold
        (or there is no threshold).
        """
        truth = self.image + 50.0  # background well above the threshold
        truth[150:160] = 50.0
        for params in MODELS:
            model = self.makeModel(params)
            for dtype in (np.float64, np.float32):
                with self.subTest(params=params, dtype=np.dtype(dtype).name):
                    image = truth.astype(dtype)
                    model.simulate(image, self.transfers)
                    change = np.abs(image - truth).max()
                    self.assertGreater(change, 0.1)
                    model.correct(image, self.transfers, iterations=5)
                    self.assertFloatsAlmostEqual(image, truth, atol=0.01 * change, rtol=0.0)

    def testCorrectNearThreshold(self):
        """Test the correction of pixels near the threshold

        Different images can be read out to the same image when pixels are
        near the threshold, so the inverse isn't unique, but the corrected
        image must read out to the observed image.
        """
        for params in MODELS[:2]:
            model = self.makeModel(params)
            with self.subTest(params=params):
                observed = self.image.copy()
                model.simulate(observed, self.transfers)
                corrected = observed.copy()
                model.correct(corrected, self.transfers, iterations=30)
                readout = corrected.copy()
                model.simulate(readout, self.transfers)
                self.assertFloatsAlmostEqual(readout, observed, atol=0.05, rtol=0.0)

    def testNoTraps(self):
        """Test that a model without traps leaves the image unchanged"""
        model = TrapModel(np.zeros(1), np.ones(1), np.ones(1))
        image = self.image.copy()
        model.simulate(image, self.transfers)
        self.assertFloatsEqual(image, self.image)

    def testValidation(self):
        """Test validation of the parameters"""
        with self.assertRaises(Exception):
            TrapModel(np.ones(2), np.ones(1), np.ones(2))
        with self.assertRaises(Exception):
            TrapModel(np.ones(1), np.zeros(1), np.ones(1))
        model = self.makeModel(MODELS[0])
        with self.assertRaises(Exception):
            model.simulate(self.image.copy(), self.transfers[:-1])
        with self.assertRaises(Exception):
            model.simulate(self.image.copy(), np.zeros((self.numRows, self.numColumns - 1)))

    def testPickle(self):
        """Test that TrapModel can be pickled (for multiprocessing)"""
        model = self.makeModel(MODELS[1])
        copy = pickle.loads(pickle.dumps(model))
        for name in ("density", "tau", "beta"):
            self.assertFloatsEqual(getattr(copy, name), getattr(model, name))
        self.assertEqual(copy.threshold, model.threshold)
        self.assertEqual(copy.chargeScale, model.chargeScale)
        self.assertEqual(copy.numExpress, model.numExpress)


class CtiCorrectionTestCase(lsst.utils.tests.TestCase):
    """Tests of lsst.obs.pfs.ctiCorrection"""

    def setUp(self):
        self.camera = loadCamera()
        self.rng = np.random.RandomState(54321)

    def testReadModels(self):
        """Test reading the models shipped with obs_pfs"""
        models = readCtiModels(CTI_FILENAME)
        for arm in "br":
            for spectrograph in range(1, 5):
                device = f"{arm}{spectrograph}"
                self.assertIn(device, models)
                self.assertEqual(set(models[device]["parallel"].keys()), set(range(8)))
                for model in models[device]["parallel"].values():
                    self.assertTrue(np.all(model.density > 0))
                    self.assertGreater(model.threshold, 0)

    def testReadYaml(self):
        """Test reading the models from YAML (as written by the butler)"""
        with open(CTI_FILENAME) as fd:
            params = json.load(fd)
        with lsst.utils.tests.getTempFilePath(".yaml") as filename:
            with open(filename, "w") as fd:
                yaml.dump(params, fd)
            fromYaml = readCtiModels(filename)
        fromJson = readCtiModels(CTI_FILENAME)
        self.assertEqual(set(fromYaml), set(fromJson))
        for device in fromJson:
            for amp, model in fromJson[device]["parallel"].items():
                other = fromYaml[device]["parallel"][amp]
                self.assertFloatsEqual(other.density, model.density)
                self.assertFloatsEqual(other.tau, model.tau)
                self.assertFloatsEqual(other.beta, model.beta)
                self.assertEqual(other.threshold, model.threshold)

    def testDeviceName(self):
        self.assertEqual(ctiDeviceName("b2"), "b2")
        self.assertEqual(ctiDeviceName("r3"), "r3")
        self.assertEqual(ctiDeviceName("m3"), "r3")

    def makeRaw(self, detectorName):
        """Make a bias-subtracted raw exposure (ADU) with lines in the data

        Returns the exposure, and its data region in electrons by amp name.
        """
        detector = self.camera[detectorName]
        exposure = ExposureF(self.rawBBox(detector))
        exposure.setDetector(detector)
        truth = {}
        for amp in detector:
            data = amp.getRawDataBBox()
            # Background well above the threshold, so that the inverse is unique
            electrons = self.rng.normal(50.0, 4.0, (data.getHeight(), data.getWidth()))
            for row in self.rng.randint(0, data.getHeight(), 30):
                electrons[row] += self.rng.uniform(100, 5000)
            truth[amp.getName()] = electrons
            exposure.image[data].array[:] = electrons / amp.getGain()
        return exposure, truth

    @staticmethod
    def rawBBox(detector):
        box = Box2I()
        for amp in detector:
            box.include(amp.getRawBBox())
        return box

    def applyCti(self, exposure, models):
        """Read out the raw exposure's data regions through the traps"""
        for index, amp in enumerate(exposure.getDetector()):
            model = models["parallel"][index]
            raw = amp.getRawBBox()
            data = amp.getRawDataBBox()
            rows = slice(data.getMinY() - raw.getMinY(), data.getMaxY() + 1 - raw.getMinY())
            columns = slice(data.getMinX() - raw.getMinX(), data.getMaxX() + 1 - raw.getMinX())
            electrons = np.zeros((raw.getHeight(), raw.getWidth()))
            electrons[rows, columns] = exposure.image[data].array * amp.getGain()
            transfers = np.arange(raw.getHeight(), dtype=float)
            model.simulate(electrons, transfers, ampReadoutOrder(amp).reverseRows)
            exposure.image[data].array[:] = electrons[rows, columns] / amp.getGain()

    def testCorrection(self):
        """Test that the task removes CTI from a raw exposure"""
        task = CtiCorrectionTask()
        task.config.filename = CTI_FILENAME
        for detectorName in ("b1", "r2", "m3"):
            with self.subTest(detector=detectorName):
                exposure, truth = self.makeRaw(detectorName)
                self.applyCti(exposure, task.getModels(detectorName))
                for amp in exposure.getDetector():
                    observed = exposure.image[amp.getRawDataBBox()].array * amp.getGain()
                    self.assertGreater(np.abs(observed - truth[amp.getName()]).max(), 0.5)
                    self.assertTrue(task.run(exposure, amp))
                    corrected = exposure.image[amp.getRawDataBBox()].array * amp.getGain()
                    self.assertFloatsAlmostEqual(corrected, truth[amp.getName()], atol=0.02, rtol=0.0)

    def testNoModel(self):
        """Test the response to a detector without a model"""
        task = CtiCorrectionTask()
        task.config.filename = CTI_FILENAME
        with self.assertRaises(RuntimeError):
            task.getModels("n1")
        task.config.requireModel = False
        self.assertIsNone(task.getModels("n1"))

    def testParallelDisabled(self):
        """Test that the parallel correction can be disabled"""
        task = CtiCorrectionTask()
        task.config.filename = CTI_FILENAME
        task.config.doParallel = False
        exposure, _ = self.makeRaw("b1")
        self.assertFalse(task.run(exposure, exposure.getDetector()[0]))

    @requireDrpStella
    def testIsrConfig(self):
        """Test that the ISR configuration requires the overscan correction"""
        config = PfsIsrTask.ConfigClass()
        self.assertFalse(config.doCti)
        config.doCti = True
        config.validate()
        config.doOverscan = False
        with self.assertRaises(RuntimeError):
            config.validate()


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
