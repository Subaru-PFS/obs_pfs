"""The power-law persistence form.

A release decaying as a power law in time is not a rival to the sum of
exponentials -- it is what a *distribution* of trap time constants with
density proportional to tau^-index produces. So it is implemented as a
constrained parameterisation on the same tau grid rather than a separate
functional family, and the state engine underneath is untouched.

The point of the constraint is conditioning. Free amplitudes give one
parameter per component per pixel; the power law gives two per pixel however
many components the grid has, which is the difference between a solvable and
an unsolvable per-pixel fit over 16.7 million pixels.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.models import MODEL_REGISTRY
from lsst.obs.pfs.persistence.models.powerLaw import PowerLaw
from lsst.obs.pfs.persistence.state import TrapState

TAU = np.logspace(0, 4, 9)          # 1 s to 10000 s, log-spaced


class RegistryTestCase(lsst.utils.tests.TestCase):
    def testRegisteredUnderItsName(self):
        self.assertIs(MODEL_REGISTRY["POWERLAW"], PowerLaw)
        self.assertEqual(PowerLaw.modelName, "POWERLAW")

    def testCoexistsWithSumOfExponentials(self):
        self.assertIn("SUMEXP", MODEL_REGISTRY)
        self.assertIsNot(MODEL_REGISTRY["SUMEXP"], PowerLaw)


class ParameterisationTestCase(lsst.utils.tests.TestCase):
    def testTwoParametersRegardlessOfComponentCount(self):
        # This is the whole reason the form exists.
        for n in (3, 5, 9, 17):
            with self.subTest(n=n):
                model = PowerLaw(tau=np.logspace(0, 4, n))
                self.assertEqual(model.nParameters, 2)

    def testCaptureIsLinearInIllumination(self):
        model = PowerLaw(tau=TAU)
        p = np.array([0.05, 0.8])
        one = model.captureRate(p, 1.0, trapped=None)
        ten = model.captureRate(p, 10.0, trapped=None)
        np.testing.assert_allclose(ten, 10.0*one, rtol=1e-12)

    def testAmplitudeScalesTheWholeGrid(self):
        model = PowerLaw(tau=TAU)
        a = model.captureRate(np.array([0.05, 0.8]), 1.0)
        b = model.captureRate(np.array([0.10, 0.8]), 1.0)
        np.testing.assert_allclose(b, 2.0*a, rtol=1e-12)

    def testIndexTiltsTheDistribution(self):
        # A larger index puts relatively more weight on short time constants.
        model = PowerLaw(tau=TAU)
        flat = model.captureRate(np.array([1.0, 0.0]), 1.0)
        steep = model.captureRate(np.array([1.0, 1.5]), 1.0)
        self.assertGreater(steep[0]/steep[-1], flat[0]/flat[-1])

    def testUnitIndexIsUniformAcrossComponents(self):
        # weights go as tau**(1 - index), so index 1 -- not 0 -- is flat.
        model = PowerLaw(tau=TAU)
        capture = model.captureRate(np.array([1.0, 1.0]), 1.0)
        np.testing.assert_allclose(capture, capture[0], rtol=1e-12)

    def testNonPositiveTauRejected(self):
        with self.assertRaises(ValueError):
            PowerLaw(tau=np.array([1.0, 0.0]))

    def testUnsortedTauRejected(self):
        with self.assertRaises(ValueError):
            PowerLaw(tau=np.array([10.0, 1.0]))

    def testWrongParameterCountRejected(self):
        model = PowerLaw(tau=TAU)
        with self.assertRaises(ValueError):
            model.captureRate(np.array([1.0, 0.5, 0.2]), 1.0)


class DecayShapeTestCase(lsst.utils.tests.TestCase):
    """The form must actually produce a power law, not merely be named one.

    Tested against an *impulsive* stimulus, which is where the parameter is
    defined: a finite illumination fills short-tau components to equilibrium while
    long ones fill linearly, putting a knee at tau ~ illumination and bending the
    decay. That is real physics, so it is asserted separately rather than
    tolerated as noise.
    """

    #: The grid must extend well past the sampled window, because a shallow
    #: decay is dominated by the longest time constants. Over a 30-1600 s
    #: window a 1e0-1e4 grid biases index 0.5 to 0.60 -- 20% high -- while
    #: 1e-2..1e7 recovers it to 0.501. Steep indices are insensitive.
    WIDE = np.logspace(-2, 7, 73)
    EDGES = np.logspace(1.5, 3.2, 13)

    def _rates(self, index, illumination, tau=None):
        model = PowerLaw(tau=self.WIDE if tau is None else tau)
        state = TrapState(trapped=np.zeros(model.nComponents), tau=model.tau, mjd=0.0)
        state.idle(illumination, capture=model.captureRate(np.array([1.0, index]), 1.0/illumination))
        state.idle(self.EDGES[0])
        out = []
        for a, b in zip(self.EDGES[:-1], self.EDGES[1:]):
            out.append(state.expose(b - a)/(b - a))
        return np.array(out), np.sqrt(self.EDGES[:-1]*self.EDGES[1:])

    def _slope(self, index, illumination, tau=None):
        rate, mid = self._rates(index, illumination, tau=tau)
        slope, intercept = np.polyfit(np.log(mid), np.log(rate), 1)
        residual = np.polyval([slope, intercept], np.log(mid)) - np.log(rate)
        return slope, float(np.std(residual))

    def testIndexIsTheDecayIndex(self):
        for index in (0.5, 1.0, 1.5, 2.0):
            with self.subTest(index=index):
                slope, _ = self._slope(index, 1.0)
                self.assertAlmostEqual(slope, -index, delta=0.02)

    def testDecayIsStraightInLogLog(self):
        for index in (0.5, 1.0, 2.0):
            with self.subTest(index=index):
                _, residual = self._slope(index, 1.0)
                self.assertLess(residual, 0.02)

    def testFiniteIlluminationBendsTheDecay(self):
        # The knee at tau ~ illumination is physical; if this ever stops happening the
        # capture-and-decay balance in the state engine has changed.
        _, impulsive = self._slope(1.0, 1.0)
        _, illuminated = self._slope(1.0, 300.0)
        self.assertLess(impulsive, 0.02)
        self.assertGreater(illuminated, 5*impulsive)

    def testSteeperIndexDecaysFaster(self):
        shallow, _ = self._rates(0.3, 1.0)
        steep, _ = self._rates(1.2, 1.0)
        self.assertGreater(shallow[-1]/shallow[0], steep[-1]/steep[0])

    def testReleaseIsMonotonicallyDecreasing(self):
        rate, _ = self._rates(0.8, 1.0)
        self.assertTrue(np.all(np.diff(rate) < 0.0))

    def testNarrowGridBiasesShallowIndices(self):
        # A cautionary regression: the obvious 1 s - 10000 s grid is too
        # narrow for a shallow decay, and gets it wrong by 20%. Anyone
        # choosing a grid needs to know this is a real effect, not noise.
        narrow = np.logspace(0, 4, 33)
        shallow, _ = self._slope(0.5, 1.0, tau=narrow)
        steep, _ = self._slope(2.0, 1.0, tau=narrow)
        self.assertGreater(abs(shallow + 0.5), 0.05, "expected the narrow grid to bias 0.5")
        self.assertAlmostEqual(steep, -2.0, delta=0.02, msg="steep indices should survive")

    def testCoarseGridStillRecoversTheIndex(self):
        # Two points per decade is enough; the form is not relying on a fine
        # grid to look like a power law.
        slope, residual = self._slope(1.0, 1.0, tau=np.logspace(-2, 7, 19))
        self.assertAlmostEqual(slope, -1.0, delta=0.05)
        self.assertLess(residual, 0.05)


class RoundTripTestCase(lsst.utils.tests.TestCase):
    def testFitsRoundTrip(self):
        from lsst.obs.pfs.persistence.io import loadFits, saveFits
        from lsst.obs.pfs.persistence.types import PersistenceModel
        model = PowerLaw(tau=TAU)
        correction = PersistenceModel(model=model,
                                      alpha=np.array([0.04, 0.75]),
                                      weight=np.array([100.0, 100.0]),
                                      diagnostics={"residualRms": 0.5})
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            saveFits(path, correction)
            got = loadFits(path)
        self.assertIsInstance(got.model, PowerLaw)
        np.testing.assert_allclose(got.model.tau, TAU, rtol=1e-12)
        np.testing.assert_allclose(got.alpha, correction.alpha, rtol=1e-6)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
