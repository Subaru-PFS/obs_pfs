"""The persistence model form, its registry, and its FITS round trip.

The functional form is not settled, so it is a registered plug-in named by a
``MODEL`` card rather than something baked into the file layout: a future form
must be able to read today's files and today's reader must reject a form it
does not know, loudly.

The coefficient container has to survive the way coverage will actually be
acquired. Full-field illumination is not available: the fibers light a small
part of the detector, and area is filled in over separate defocused and
dithered epochs. So every coefficient is either a single scalar or a per-pixel
plane, and both forms must round-trip and evaluate identically.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.models import MODEL_REGISTRY, registerModel
from lsst.obs.pfs.persistence.models.sumOfExponentials import SumOfExponentials
from lsst.obs.pfs.persistence.types import PersistenceModel
from lsst.obs.pfs.persistence.io import loadFits, saveFits

TAU = np.array([1.0, 10.0, 100.0, 1000.0, 10000.0])


def _global(alpha=None):
    model = SumOfExponentials(tau=TAU)
    if alpha is None:
        alpha = np.array([0.05, 0.04, 0.03, 0.02, 0.01])
    return PersistenceModel(
        model=model,
        alpha=alpha,
        weight=np.full(len(TAU), 7.0),
        badPixelMask=None,
        diagnostics={"residualRms": 1.25, "nSequences": 1},
    )


def _perPixel(shape=(6, 8)):
    rng = np.random.RandomState(11)
    model = SumOfExponentials(tau=TAU)
    return PersistenceModel(
        model=model,
        alpha=rng.uniform(0.0, 0.1, size=(len(TAU),) + shape),
        weight=rng.uniform(0.0, 1e4, size=(len(TAU),) + shape),
        badPixelMask=(rng.uniform(size=shape) < 0.1).astype(np.uint8),
        diagnostics={"residualRms": 2.5, "nSequences": 3},
    )


class RegistryTestCase(lsst.utils.tests.TestCase):
    def testSumOfExponentialsIsRegisteredUnderItsName(self):
        self.assertIs(MODEL_REGISTRY["SUMEXP"], SumOfExponentials)
        self.assertEqual(SumOfExponentials.modelName, "SUMEXP")

    def testRegisteringADuplicateNameIsRejected(self):
        # Silently replacing a registered form would make an existing file
        # decode to a different model.
        with self.assertRaises(ValueError):
            registerModel(SumOfExponentials)


class SumOfExponentialsTestCase(lsst.utils.tests.TestCase):
    def testCaptureRateIsLinearInIllumination(self):
        model = SumOfExponentials(tau=TAU)
        alpha = np.array([0.05, 0.04, 0.03, 0.02, 0.01])
        one = model.captureRate(alpha, 1.0, trapped=np.zeros(len(TAU)))
        ten = model.captureRate(alpha, 10.0, trapped=np.zeros(len(TAU)))
        np.testing.assert_allclose(ten, 10.0*one, rtol=1e-12)
        np.testing.assert_allclose(one, alpha, rtol=1e-12)

    def testCaptureRateBroadcastsGlobalAlphaOverAnImage(self):
        model = SumOfExponentials(tau=TAU)
        alpha = np.array([0.05, 0.04, 0.03, 0.02, 0.01])
        illumination = np.full((6, 8), 3.0)
        got = model.captureRate(alpha, illumination, trapped=None)
        self.assertEqual(got.shape, (len(TAU), 6, 8))
        for i in range(len(TAU)):
            np.testing.assert_allclose(got[i], 3.0*alpha[i], rtol=1e-12)

    def testPerPixelAlphaMatchesGlobalWhenUniform(self):
        model = SumOfExponentials(tau=TAU)
        alpha = np.array([0.05, 0.04, 0.03, 0.02, 0.01])
        planes = np.broadcast_to(alpha[:, None, None], (len(TAU), 6, 8)).copy()
        illumination = np.full((6, 8), 2.5)
        np.testing.assert_allclose(
            model.captureRate(planes, illumination, trapped=None),
            model.captureRate(alpha, illumination, trapped=None), rtol=1e-12)

    def testNoIlluminationCapturesNothing(self):
        model = SumOfExponentials(tau=TAU)
        alpha = np.array([0.05, 0.04, 0.03, 0.02, 0.01])
        np.testing.assert_array_equal(
            model.captureRate(alpha, 0.0, trapped=None), np.zeros(len(TAU)))

    def testNonPositiveTauRejected(self):
        with self.assertRaises(ValueError):
            SumOfExponentials(tau=np.array([1.0, 0.0]))

    def testUnsortedTauRejected(self):
        # Component order is part of the file format: the planes are written
        # in tau order and read back positionally.
        with self.assertRaises(ValueError):
            SumOfExponentials(tau=np.array([10.0, 1.0]))


class ShapeTestCase(lsst.utils.tests.TestCase):
    def testGlobalModelReportsItselfAsSuch(self):
        self.assertFalse(_global().isPerPixel)
        self.assertTrue(_perPixel().isPerPixel)

    def testComponentCountMustMatchTau(self):
        with self.assertRaises(ValueError):
            PersistenceModel(model=SumOfExponentials(tau=TAU),
                             alpha=np.zeros(3), weight=np.zeros(3),
                             badPixelMask=None, diagnostics={})

    def testWeightMustMatchAlpha(self):
        with self.assertRaises(ValueError):
            PersistenceModel(model=SumOfExponentials(tau=TAU),
                             alpha=np.zeros((len(TAU), 4, 4)),
                             weight=np.zeros(len(TAU)),
                             badPixelMask=None, diagnostics={})


class RoundTripTestCase(lsst.utils.tests.TestCase):
    def checkRoundTrip(self, correction):
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            saveFits(path, correction)
            got = loadFits(path)

        self.assertEqual(type(got.model), type(correction.model))
        np.testing.assert_allclose(got.model.tau, correction.model.tau, rtol=1e-12)
        np.testing.assert_allclose(got.alpha, correction.alpha, rtol=1e-6)
        np.testing.assert_allclose(got.weight, correction.weight, rtol=1e-6)
        self.assertEqual(got.isPerPixel, correction.isPerPixel)
        if correction.badPixelMask is None:
            self.assertIsNone(got.badPixelMask)
        else:
            np.testing.assert_array_equal(got.badPixelMask, correction.badPixelMask)
        for key, value in correction.diagnostics.items():
            self.assertAlmostEqual(float(got.diagnostics[key]), float(value), places=5)
        return got

    def testGlobalCoefficients(self):
        self.checkRoundTrip(_global())

    def testPerPixelCoefficients(self):
        self.checkRoundTrip(_perPixel())

    def testFrozenComponentsSurvive(self):
        # A component the data could not constrain is recorded as frozen
        # rather than silently carrying a fitted-looking number.
        correction = _global()
        correction.frozen[0] = True
        got = self.checkRoundTrip(correction)
        np.testing.assert_array_equal(got.frozen, correction.frozen)

    def testStorageClassAdaptersAgreeWithTheFunctions(self):
        # The butler reaches the file through these, not through io directly.
        correction = _perPixel()
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            correction.writeFits(path)
            got = PersistenceModel.readFits(path)
        np.testing.assert_allclose(got.alpha, correction.alpha, rtol=1e-6)

    def testUnknownModelNameIsRejected(self):
        from astropy.io import fits
        correction = _global()
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            saveFits(path, correction)
            with fits.open(path, mode="update") as hdus:
                hdus[0].header["MODEL"] = "NO_SUCH_MODEL"
            with self.assertRaises(KeyError):
                loadFits(path)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
