"""Integrating an exposure history into the state that follows it.

Every interval here is an *idle* as far as the target exposure is concerned:
charge released while an earlier exposure was integrating landed in that
exposure's image, and charge released between exposures was flushed by the
resets. None of it reaches the exposure being corrected. What propagates
forward is the population, not the release -- and confusing the two is the
error this module exists to make impossible to repeat in two places.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.fit import trappedFromStimulus
from lsst.obs.pfs.persistence.grids import BlockGrid, Parameter
from lsst.obs.pfs.persistence.history import Stimulus, integrateHistory
from lsst.obs.pfs.persistence.models.sumOfExponentials import SumOfExponentials
from lsst.obs.pfs.persistence.state import advance

TAU = np.array([100.0, 1000.0, 10000.0])
ALPHA = np.array([0.03, 0.02, 0.01])
SHAPE = (4, 5)
START = 60000.0
DAY = 86400.0


def _model(alpha=ALPHA):
    alpha = np.asarray(alpha)
    if alpha.ndim == 1:
        return SumOfExponentials(TAU, alpha=Parameter(alpha.reshape(-1, 1, 1), BlockGrid(*SHAPE)))
    return SumOfExponentials(TAU, alpha=Parameter(alpha, BlockGrid(1, 1)))


def _stimulus(rate=200.0, duration=20.0, mjd=START):
    return Stimulus(mjd=mjd, duration=duration, charge=np.full(SHAPE, rate*duration))


class IntegrateHistoryTestCase(lsst.utils.tests.TestCase):
    def testSingleStimulusMatchesTheClosedForm(self):
        rate, duration = 200.0, 20.0
        target = START + duration/DAY
        state = integrateHistory(_model(), [_stimulus(rate, duration)], target)
        expected = trappedFromStimulus(TAU, ALPHA, rate, duration)
        for index in np.ndindex(SHAPE):
            np.testing.assert_allclose(
                state.trapped[(slice(None),) + index], expected, rtol=1e-8)

    def testGapAfterTheStimulusDecaysThePopulation(self):
        rate, duration, gap = 200.0, 20.0, 3600.0
        target = START + (duration + gap)/DAY
        state = integrateHistory(_model(), [_stimulus(rate, duration)], target)
        atStimulusEnd = trappedFromStimulus(TAU, ALPHA, rate, duration)
        expected, _ = advance(atStimulusEnd, TAU, gap)
        for index in np.ndindex(SHAPE):
            np.testing.assert_allclose(
                state.trapped[(slice(None),) + index], expected, rtol=1e-6)

    def testStateIsDatedAtTheTarget(self):
        target = START + 7200.0/DAY
        state = integrateHistory(_model(), [_stimulus()], target)
        self.assertAlmostEqual(state.mjd, target, places=10)

    def testOrderOfTheInputDoesNotMatter(self):
        history = [Stimulus(mjd=START + i*600.0/DAY, duration=100.0,
                            charge=np.full(SHAPE, 100.0*(i + 1)))
                   for i in range(4)]
        target = START + 4000.0/DAY
        ordered = integrateHistory(_model(), history, target)
        shuffled = integrateHistory(_model(), list(reversed(history)), target)
        np.testing.assert_allclose(ordered.trapped, shuffled.trapped, rtol=1e-10)

    def testTwoStimulusExposuresAccumulate(self):
        one = integrateHistory(_model(), [_stimulus()], START + 600.0/DAY)
        two = integrateHistory(
            _model(),
            [_stimulus(), _stimulus(mjd=START + 300.0/DAY)], START + 600.0/DAY)
        self.assertTrue(np.all(two.trapped >= one.trapped))
        self.assertGreater(two.trapped.sum(), one.trapped.sum())

    def testDarkHistoryTrapsNothing(self):
        dark = Stimulus(mjd=START, duration=300.0, charge=np.zeros(SHAPE))
        state = integrateHistory(_model(), [dark], START + 600.0/DAY)
        np.testing.assert_allclose(state.trapped, 0.0, atol=1e-30)

    def testMaxRateClipsRunawayPixels(self):
        charge = np.full(SHAPE, 100.0*20.0)
        charge[0, 0] = 1.0e12          # a cosmic ray, not a stimulus
        history = [Stimulus(mjd=START, duration=20.0, charge=charge)]
        state = integrateHistory(_model(), history, START + 20.0/DAY,
                                 maxRate=1.0e6)
        np.testing.assert_allclose(state.trapped[:, 0, 0], 0.0, atol=1e-30)
        self.assertGreater(state.trapped[:, 1, 1].sum(), 0.0)

    def testNegativeChargeIsIgnoredNotTrapped(self):
        charge = np.full(SHAPE, 100.0*20.0)
        charge[0, 0] = -5000.0
        state = integrateHistory(_model(),
                                 [Stimulus(mjd=START, duration=20.0, charge=charge)],
                                 START + 20.0/DAY)
        np.testing.assert_allclose(state.trapped[:, 0, 0], 0.0, atol=1e-30)

    def testEmptyHistoryIsRejected(self):
        with self.assertRaises(ValueError):
            integrateHistory(_model(), [], START)

    def testHistoryAfterTheTargetIsRejected(self):
        # Silently integrating an exposure that has not happened yet would
        # produce a state for a different moment than the one requested.
        with self.assertRaises(ValueError):
            integrateHistory(_model(), [_stimulus(mjd=START + 1.0)], START)

    def testZeroDurationExposuresAreSkipped(self):
        history = [Stimulus(mjd=START, duration=0.0, charge=np.full(SHAPE, 1e5)),
                   _stimulus(mjd=START + 60.0/DAY)]
        state = integrateHistory(_model(), history, START + 120.0/DAY)
        reference = integrateHistory(_model(), [_stimulus(mjd=START + 60.0/DAY)],
                                     START + 120.0/DAY)
        np.testing.assert_allclose(state.trapped, reference.trapped, rtol=1e-10)

    def testPerPixelAlphaIsHonoured(self):
        alpha = np.broadcast_to(ALPHA[:, None, None], (len(TAU),) + SHAPE).copy()
        alpha[:, 0, 0] = 0.0
        state = integrateHistory(_model(alpha), [_stimulus()], START + 20.0/DAY)
        np.testing.assert_allclose(state.trapped[:, 0, 0], 0.0, atol=1e-30)
        self.assertGreater(state.trapped[:, 1, 1].sum(), 0.0)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
