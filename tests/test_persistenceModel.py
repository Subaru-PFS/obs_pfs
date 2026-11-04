"""The persistence model file: a plugin form plus the engine's own fields.

The PRIMARY ``MODEL`` and ``MODELVER`` cards name the plugin, which reads and
writes its own HDUs; the engine adds a coverage weight (on a grid), a BAD mask
(per pixel), frozen flags per parameter, and provenance. A file survives a
write and read bit-for-bit, and a reader refuses a form or version it does not
know.
"""
import os
import unittest

import numpy as np
from astropy.io import fits

import lsst.utils.tests

from lsst.obs.pfs.persistence.grids import BlockGrid, LabelGrid, Parameter
from lsst.obs.pfs.persistence.models import SHARED_TAU, PowerLaw, SumOfExponentials
from lsst.obs.pfs.persistence.types import PersistenceModel
from lsst.obs.pfs.persistence.io import loadFits, saveFits

SHAPE = (64, 32)


def _sumExp():
    rng = np.random.RandomState(11)
    grid = BlockGrid(32, 1)
    alpha = Parameter(rng.uniform(0.0, 0.05, size=(len(SHARED_TAU),) + grid.unitShape(SHAPE)), grid)
    tiles = BlockGrid(16, 16)
    return PersistenceModel(
        form=SumOfExponentials(SHARED_TAU, alpha=alpha),
        weight=Parameter(rng.uniform(0.0, 1e4, size=tiles.unitShape(SHAPE)), tiles),
        badPixelMask=(rng.uniform(size=SHAPE) < 0.1).astype(np.uint8),
        frozen={"alpha": rng.uniform(size=alpha.values.shape) < 0.2},
        provenance={"fitSets": ["x10s_03", "x30s_01"], "fitter": "ladder 1.2",
                    "date": "2026-11-04", "nPixels": 12345, "chi2": 1.0625},
    )


def _powerLaw():
    rng = np.random.RandomState(12)
    labels = LabelGrid(rng.randint(-1, 4, size=SHAPE).astype(np.int32))
    weightLabels = LabelGrid(rng.randint(-1, 2, size=SHAPE).astype(np.int32))
    return PersistenceModel(
        form=PowerLaw(SHARED_TAU, amplitude=Parameter(rng.uniform(size=4), labels),
                      index=Parameter(rng.uniform(0.6, 1.4, size=4), labels)),
        weight=Parameter(rng.uniform(size=2), weightLabels),
    )


class ContainerTestCase(lsst.utils.tests.TestCase):
    def testTauAndNameComeFromTheForm(self):
        model = _sumExp()
        np.testing.assert_array_equal(model.tau, SHARED_TAU)
        self.assertEqual(model.modelName, "SUMEXP")

    def testFrozenForAnUnknownParameterIsRejected(self):
        model = _sumExp()
        with self.assertRaises(ValueError):
            PersistenceModel(form=model.form, frozen={"beta": np.zeros(3, dtype=bool)})

    def testFrozenMustMatchItsParameter(self):
        model = _sumExp()
        with self.assertRaises(ValueError):
            PersistenceModel(form=model.form, frozen={"alpha": np.zeros(3, dtype=bool)})

    def testBadPixelMaskIsAnImage(self):
        with self.assertRaises(ValueError):
            PersistenceModel(form=_sumExp().form, badPixelMask=np.zeros(5, dtype=np.uint8))


class RoundTripTestCase(lsst.utils.tests.TestCase):
    def roundTrip(self, model):
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            saveFits(path, model)
            return loadFits(path)

    def checkEqual(self, got, model):
        self.assertIs(type(got.form), type(model.form))
        np.testing.assert_array_equal(got.tau, model.tau)
        for name, parameter in model.form.parameters.items():
            with self.subTest(parameter=name):
                self.assertEqual(got.form.parameters[name].values.dtype, parameter.values.dtype)
                np.testing.assert_array_equal(got.form.parameters[name].values, parameter.values)
                self.assertEqual(got.form.parameters[name].grid, parameter.grid)
        if model.weight is None:
            self.assertIsNone(got.weight)
        else:
            np.testing.assert_array_equal(got.weight.values, model.weight.values)
            self.assertEqual(got.weight.grid, model.weight.grid)
        if model.badPixelMask is None:
            self.assertIsNone(got.badPixelMask)
        else:
            np.testing.assert_array_equal(got.badPixelMask, model.badPixelMask)
        self.assertEqual(set(got.frozen), set(model.frozen))
        for name, frozen in model.frozen.items():
            np.testing.assert_array_equal(got.frozen[name], frozen)
        self.assertEqual(got.provenance, model.provenance)

    def testSumOfExponentialsBitForBit(self):
        model = _sumExp()
        self.checkEqual(self.roundTrip(model), model)

    def testLabelGridsOfTheFormAndTheWeightStayApart(self):
        model = _powerLaw()
        self.checkEqual(self.roundTrip(model), model)

    def testStorageClassAdaptersAgreeWithTheFunctions(self):
        # The butler reaches the file through these, not through io directly.
        model = _sumExp()
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            model.writeFits(path)
            got = PersistenceModel.readFits(path)
        self.checkEqual(got, model)

    def testWriteIsAtomic(self):
        model = _sumExp()
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            with open(path, "w") as fd:
                fd.write("an older file")
            saveFits(path, model)
            directory, name = os.path.split(path)
            self.assertFalse(os.path.exists(os.path.join(directory, "." + name)))
            self.checkEqual(loadFits(path), model)

    def testUnknownModelNameIsRejected(self):
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            saveFits(path, _sumExp())
            with fits.open(path, mode="update") as hdus:
                hdus[0].header["MODEL"] = "NO_SUCH_MODEL"
            with self.assertRaises(KeyError):
                loadFits(path)

    def testOtherVersionIsRejected(self):
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            saveFits(path, _sumExp())
            with fits.open(path, mode="update") as hdus:
                hdus[0].header["MODELVER"] = 99
            with self.assertRaises(ValueError):
                loadFits(path)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
