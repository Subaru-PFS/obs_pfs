"""Persistence model plugins: the update during illumination, reset, and HDUs.

A model form supplies the trap state after a stretch of constant illumination
(``illuminate``), an optional change at a reset (``reset``), and its own
parameters on grids. Decay between illuminations belongs to the engine. The
two linear forms here, `SumOfExponentials` and `PowerLaw`, exercise the
engine; every other plugin must reduce to `SumOfExponentials` in its linear
limit.
"""
import unittest

import numpy as np
from astropy.io import fits

import lsst.utils.tests

from lsst.obs.pfs.persistence.grids import BlockGrid, LabelGrid, Parameter, expandParameters
from lsst.obs.pfs.persistence.models import (MODEL_REGISTRY, SHARED_TAU, PersistenceModelForm,
                                             PowerLaw, SumOfExponentials, registerModel)
from lsst.obs.pfs.persistence.state import advance

TAU = np.array([3.0, 30.0, 300.0, 3000.0])
ALPHA = np.array([0.02, 0.015, 0.01, 0.005])
SHAPE = (64, 16)
GLOBAL = BlockGrid(*SHAPE)


def _globalSumExp(alpha=ALPHA, tau=TAU):
    return SumOfExponentials(tau, alpha=Parameter(alpha.reshape(-1, 1, 1), GLOBAL))


def _expand(form, rows=slice(None), shape=SHAPE):
    return expandParameters(form.parameters, shape, rows)


class SharedTauTestCase(lsst.utils.tests.TestCase):
    def testTwoPerDecadePlusPedestal(self):
        expected = np.concatenate([10.0**np.arange(0.5, 5.51, 0.5), [10.0**6.5]])
        np.testing.assert_allclose(SHARED_TAU, expected, rtol=1e-15)
        self.assertEqual(len(SHARED_TAU), 12)


class RegistryTestCase(lsst.utils.tests.TestCase):
    def testFormsAreRegisteredUnderTheirNames(self):
        self.assertIs(MODEL_REGISTRY["SUMEXP"], SumOfExponentials)
        self.assertIs(MODEL_REGISTRY["POWERLAW"], PowerLaw)

    def testDuplicateNameIsRejected(self):
        # Replacing a registered form would make an existing file decode as a
        # different model.
        with self.assertRaises(ValueError):
            registerModel(SumOfExponentials)

    def testFormsSatisfyTheProtocol(self):
        self.assertIsInstance(_globalSumExp(), PersistenceModelForm)
        powerLaw = PowerLaw(TAU, amplitude=Parameter(np.ones((1, 1)), GLOBAL),
                            index=Parameter(np.ones((1, 1)), GLOBAL))
        self.assertIsInstance(powerLaw, PersistenceModelForm)


class ConstructionTestCase(lsst.utils.tests.TestCase):
    def testNonPositiveTauRejected(self):
        with self.assertRaises(ValueError):
            _globalSumExp(alpha=ALPHA[:2], tau=np.array([1.0, 0.0]))

    def testUnsortedTauRejected(self):
        with self.assertRaises(ValueError):
            _globalSumExp(alpha=ALPHA[:2], tau=np.array([10.0, 1.0]))

    def testAlphaNeedsOneValuePerClass(self):
        with self.assertRaises(ValueError):
            SumOfExponentials(TAU, alpha=Parameter(np.ones((3, 1, 1)), GLOBAL))

    def testPowerLawParametersAreScalarsPerUnit(self):
        with self.assertRaises(ValueError):
            PowerLaw(TAU, amplitude=Parameter(np.ones((2, 1, 1)), GLOBAL),
                     index=Parameter(np.ones((1, 1)), GLOBAL))


class SumOfExponentialsTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.rng = np.random.RandomState(7)
        self.form = _globalSumExp()
        self.params = _expand(self.form)
        self.charge = self.rng.uniform(0.0, 5e4, size=SHAPE)
        self.trapped = self.rng.uniform(0.0, 100.0, size=(len(TAU),) + SHAPE)

    def testFromEmptyTrapsIsTheClosedForm(self):
        duration = 30.0
        got = self.form.illuminate(np.zeros((len(TAU),) + SHAPE), self.charge, duration, self.params)
        tau = TAU[:, None, None]
        expected = ALPHA[:, None, None]*self.charge*(tau/duration)*(1.0 - np.exp(-duration/tau))
        np.testing.assert_allclose(got, expected, rtol=1e-12)

    def testMatchesThePrototypePropagator(self):
        duration = 900.0
        got = self.form.illuminate(self.trapped, self.charge, duration, self.params)
        capture = ALPHA[:, None, None]*self.charge/duration
        expected, _ = advance(self.trapped, TAU, duration, capture=capture)
        np.testing.assert_allclose(got, expected, rtol=1e-12)

    def testNoLightIsPureDecay(self):
        got = self.form.illuminate(self.trapped, np.zeros(SHAPE), 100.0, self.params)
        np.testing.assert_allclose(got, self.trapped*np.exp(-100.0/TAU)[:, None, None], rtol=1e-12)

    def testZeroDurationIsAnImpulse(self):
        got = self.form.illuminate(self.trapped, self.charge, 0.0, self.params)
        np.testing.assert_allclose(got, self.trapped + ALPHA[:, None, None]*self.charge, rtol=1e-12)

    def testShortDurationApproachesTheImpulse(self):
        short = self.form.illuminate(self.trapped, self.charge, 1e-9, self.params)
        impulse = self.form.illuminate(self.trapped, self.charge, 0.0, self.params)
        np.testing.assert_allclose(short, impulse, rtol=1e-9)

    def testLinearInIllumination(self):
        empty = np.zeros((len(TAU),) + SHAPE)
        one = self.form.illuminate(empty, self.charge, 30.0, self.params)
        two = self.form.illuminate(empty, 2.0*self.charge, 30.0, self.params)
        np.testing.assert_allclose(two, 2.0*one, rtol=1e-12)

    def testDoesNotModifyItsInput(self):
        before = self.trapped.copy()
        self.form.illuminate(self.trapped, self.charge, 30.0, self.params)
        np.testing.assert_array_equal(self.trapped, before)

    def testNegativeDurationRejected(self):
        with self.assertRaises(ValueError):
            self.form.illuminate(self.trapped, self.charge, -1.0, self.params)

    def testResetIsTheIdentity(self):
        np.testing.assert_array_equal(self.form.reset(self.trapped, "ramp", self.params), self.trapped)


class PowerLawTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.rng = np.random.RandomState(8)
        grid = BlockGrid(32, 1)
        units = grid.unitShape(SHAPE)
        self.amplitude = Parameter(self.rng.uniform(0.01, 0.05, size=units), grid)
        self.index = Parameter(self.rng.uniform(0.6, 1.4, size=units), grid)
        self.form = PowerLaw(TAU, amplitude=self.amplitude, index=self.index)

    def testWeightsAreNormalised(self):
        np.testing.assert_allclose(self.form.weights(np.array([0.5, 1.0, 1.5])).sum(axis=0), 1.0,
                                   rtol=1e-12)

    def testIndexOneWeightsClassesEqually(self):
        np.testing.assert_allclose(self.form.weights(1.0), 1.0/len(TAU), rtol=1e-12)

    def testLinearLimitIsSumOfExponentials(self):
        # PowerLaw is SumOfExponentials with alpha = amplitude * weights(index).
        amplitude = self.amplitude.expand(SHAPE)
        index = self.index.expand(SHAPE)
        alpha = amplitude*self.form.weights(index)
        sumExp = SumOfExponentials(TAU, alpha=Parameter(alpha, BlockGrid(1, 1)))
        trapped = self.rng.uniform(0.0, 100.0, size=(len(TAU),) + SHAPE)
        charge = self.rng.uniform(0.0, 5e4, size=SHAPE)
        got = self.form.illuminate(trapped, charge, 120.0, _expand(self.form))
        expected = sumExp.illuminate(trapped, charge, 120.0, _expand(sumExp))
        np.testing.assert_allclose(got, expected, rtol=1e-12)


class GridAndBandTestCase(lsst.utils.tests.TestCase):
    """A coarse parameter equals the same values written per pixel; a band equals its rows."""

    def setUp(self):
        self.rng = np.random.RandomState(9)
        self.trapped = self.rng.uniform(0.0, 100.0, size=(len(TAU),) + SHAPE)
        self.charge = self.rng.uniform(0.0, 5e4, size=SHAPE)

    def checkGridEqualsPerPixel(self, alpha):
        coarse = SumOfExponentials(TAU, alpha=alpha)
        perPixel = SumOfExponentials(TAU, alpha=Parameter(alpha.expand(SHAPE), BlockGrid(1, 1)))
        got = coarse.illuminate(self.trapped, self.charge, 60.0, _expand(coarse))
        expected = perPixel.illuminate(self.trapped, self.charge, 60.0, _expand(perPixel))
        np.testing.assert_array_equal(got, expected)

    def testBlockGrids(self):
        for by, bx in [(32, 1), (16, 16), (64, 1), SHAPE]:
            with self.subTest(by=by, bx=bx):
                grid = BlockGrid(by, bx)
                values = self.rng.uniform(0.0, 0.05, size=(len(TAU),) + grid.unitShape(SHAPE))
                self.checkGridEqualsPerPixel(Parameter(values, grid))

    def testLabelGrid(self):
        labels = self.rng.randint(0, 3, size=SHAPE).astype(np.int32)
        values = self.rng.uniform(0.0, 0.05, size=(len(TAU), 3))
        self.checkGridEqualsPerPixel(Parameter(values, LabelGrid(labels)))

    def testBandEqualsTheWholeFrame(self):
        grid = BlockGrid(32, 1)
        values = self.rng.uniform(0.0, 0.05, size=(len(TAU),) + grid.unitShape(SHAPE))
        form = SumOfExponentials(TAU, alpha=Parameter(values, grid))
        whole = form.illuminate(self.trapped, self.charge, 60.0, _expand(form))
        for rows in (slice(0, 16), slice(20, 53)):
            with self.subTest(start=rows.start, stop=rows.stop):
                band = form.illuminate(self.trapped[:, rows], self.charge[rows], 60.0,
                                       _expand(form, rows))
                np.testing.assert_array_equal(band, whole[:, rows])


class HduTestCase(lsst.utils.tests.TestCase):
    def roundTrip(self, form):
        hdus = fits.HDUList([fits.PrimaryHDU()] + form.toFitsHdus())
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            hdus.writeto(path)
            with fits.open(path) as hdul:
                return type(form).fromFitsHdus(hdul)

    def checkBitForBit(self, form):
        got = self.roundTrip(form)
        self.assertIs(type(got), type(form))
        np.testing.assert_array_equal(got.tau, form.tau)
        self.assertEqual(list(got.parameters), list(form.parameters))
        for name, parameter in form.parameters.items():
            np.testing.assert_array_equal(got.parameters[name].values, parameter.values)
            self.assertEqual(got.parameters[name].grid, parameter.grid)

    def testSumOfExponentials(self):
        rng = np.random.RandomState(10)
        grid = BlockGrid(32, 1)
        values = rng.uniform(size=(len(SHARED_TAU),) + grid.unitShape(SHAPE))
        self.checkBitForBit(SumOfExponentials(SHARED_TAU, alpha=Parameter(values, grid)))

    def testPowerLaw(self):
        rng = np.random.RandomState(11)
        labels = rng.randint(-1, 4, size=SHAPE).astype(np.int32)
        grid = LabelGrid(labels)
        self.checkBitForBit(PowerLaw(SHARED_TAU, amplitude=Parameter(rng.uniform(size=4), grid),
                                     index=Parameter(rng.uniform(size=4), grid)))


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
