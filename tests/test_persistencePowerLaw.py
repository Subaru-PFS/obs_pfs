"""The power-law persistence form.

A release decaying as a power law in time is what a distribution of trap time
constants produces, so the form is a constrained parameterisation of the
linear ladder on the same tau grid: two parameters per unit (amplitude,
index) however many classes the grid has. These tests check that it really
produces a power law.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.grids import BlockGrid, Parameter, expandParameters
from lsst.obs.pfs.persistence.models.powerLaw import PowerLaw
from lsst.obs.pfs.persistence.state import TrapState

TAU = np.logspace(0, 4, 9)          # 1 s to 10000 s, log-spaced
PIXEL = (1, 1)
GRID = BlockGrid(*PIXEL)


def _powerLaw(amplitude, index, tau=TAU):
    return PowerLaw(tau, amplitude=Parameter(np.full(PIXEL, float(amplitude)), GRID),
                    index=Parameter(np.full(PIXEL, float(index)), GRID))


def _impulse(amplitude, index, tau=TAU, charge=1.0, duration=0.0):
    """Trapped charge after one illumination of an empty single pixel."""
    form = _powerLaw(amplitude, index, tau)
    params = expandParameters(form.parameters, PIXEL)
    empty = np.zeros((len(tau),) + PIXEL)
    return form.illuminate(empty, np.full(PIXEL, charge), duration, params)[:, 0, 0]


class ParameterisationTestCase(lsst.utils.tests.TestCase):
    def testTwoParametersRegardlessOfClassCount(self):
        for n in (3, 5, 9, 17):
            with self.subTest(n=n):
                form = _powerLaw(0.05, 0.8, tau=np.logspace(0, 4, n))
                self.assertEqual(list(form.parameters), ["amplitude", "index"])

    def testImpulseTrapsAmplitudeTimesCharge(self):
        np.testing.assert_allclose(_impulse(0.05, 0.8, charge=1e4).sum(), 0.05*1e4, rtol=1e-12)

    def testAmplitudeScalesTheWholeGrid(self):
        np.testing.assert_allclose(_impulse(0.10, 0.8), 2.0*_impulse(0.05, 0.8), rtol=1e-12)

    def testIndexTiltsTheDistribution(self):
        # A larger index puts relatively more charge in short time constants.
        flat = _impulse(1.0, 0.0)
        steep = _impulse(1.0, 1.5)
        self.assertGreater(steep[0]/steep[-1], flat[0]/flat[-1])

    def testUnitIndexIsUniformAcrossClasses(self):
        # weights go as tau**(1 - index), so index 1 -- not 0 -- is flat.
        trapped = _impulse(1.0, 1.0)
        np.testing.assert_allclose(trapped, trapped[0], rtol=1e-12)


class DecayShapeTestCase(lsst.utils.tests.TestCase):
    """The form must produce a power law, not merely be named one.

    Tested after an impulse, where the index is defined: a finite
    illumination fills short-tau classes to equilibrium while long ones fill
    linearly, putting a knee at tau ~ duration and bending the decay. That is
    real physics, so it is asserted separately.
    """

    #: The grid must extend well past the sampled window, because a shallow
    #: decay is dominated by the longest time constants. Over a 30-1600 s
    #: window a 1e0-1e4 grid biases index 0.5 to 0.60 while 1e-2..1e7
    #: recovers it to 0.501. Steep indices are insensitive.
    WIDE = np.logspace(-2, 7, 73)
    EDGES = np.logspace(1.5, 3.2, 13)

    def _rates(self, index, duration, tau=None):
        tau = self.WIDE if tau is None else tau
        trapped = _impulse(1.0, index, tau=tau, duration=duration)
        state = TrapState(trapped=trapped, tau=tau, mjd=0.0)
        state.idle(self.EDGES[0])
        out = [state.expose(b - a)/(b - a) for a, b in zip(self.EDGES[:-1], self.EDGES[1:])]
        return np.array(out), np.sqrt(self.EDGES[:-1]*self.EDGES[1:])

    def _slope(self, index, duration, tau=None):
        rate, mid = self._rates(index, duration, tau=tau)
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
        # The obvious 1 s - 10000 s grid is too narrow for a shallow decay and
        # gets it wrong by 20%; a real effect, not noise.
        narrow = np.logspace(0, 4, 33)
        shallow, _ = self._slope(0.5, 1.0, tau=narrow)
        steep, _ = self._slope(2.0, 1.0, tau=narrow)
        self.assertGreater(abs(shallow + 0.5), 0.05, "expected the narrow grid to bias 0.5")
        self.assertAlmostEqual(steep, -2.0, delta=0.02, msg="steep indices should survive")

    def testCoarseGridStillRecoversTheIndex(self):
        # Two points per decade is enough.
        slope, residual = self._slope(1.0, 1.0, tau=np.logspace(-2, 7, 19))
        self.assertAlmostEqual(slope, -1.0, delta=0.05)
        self.assertLess(residual, 0.05)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
