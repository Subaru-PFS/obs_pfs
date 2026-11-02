"""Fitting capture coefficients from a dose-and-decay sequence.

With the time constants held fixed the released charge is linear in the
trapped populations, so the fit is a non-negative linear solve rather than
anything that needs babysitting. Two things have to hold:

* **Round trip.** Coefficients pushed through the forward model and fitted
  back must come out the same. The forward model here is the state engine
  itself, so this also checks that fit and apply agree on conventions.
* **Honest reporting of what the data cannot say.** The available sequence
  starts sampling ~74 s after the stimulus exposure, by which time a 1 s component has
  decayed by e^-74. Its amplitude is not measured, and the fit must say so
  rather than return the number that best absorbs the noise.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.fit import (alphaFromTrapped, fitTrapped,
                                          releaseBasis, trappedFromStimulus)
from lsst.obs.pfs.persistence.state import TrapState, advance

TAU = np.array([1.0, 10.0, 100.0, 1000.0, 10000.0])

#: The fixture cadence: 29 reads of 10.857 s per dark, 50 darks at 5.7 min.
FRAME_TIME = 10.857
READS_PER_DARK = 29
DARK_CADENCE = 5.7*60.0
NDARKS = 50
#: First dark begins this long after the stimulus exposure started.
FIRST_DARK_DELAY = 73.6


def _sampleTimes(nDarks=NDARKS):
    """Interval edges for every read of every dark, seconds since stimulus end."""
    starts, ends = [], []
    for j in range(nDarks):
        base = FIRST_DARK_DELAY + j*DARK_CADENCE
        for k in range(READS_PER_DARK):
            starts.append(base + k*FRAME_TIME)
            ends.append(base + (k + 1)*FRAME_TIME)
    return np.array(starts), np.array(ends)


def _forward(trapped, starts, ends):
    """Charge released in each interval, from the state engine."""
    state = TrapState(trapped=np.asarray(trapped, dtype=float), tau=TAU, mjd=0.0)
    state.idle(starts[0])
    charge = np.empty(len(starts))
    previous = starts[0]
    for i, (a, b) in enumerate(zip(starts, ends)):
        if a > previous:
            state.idle(a - previous)
        charge[i] = state.expose(b - a)
        previous = b
    return charge


class ReleaseBasisTestCase(lsst.utils.tests.TestCase):
    def testMatchesTheStateEngine(self):
        # The basis is "charge released per unit trapped population", so
        # multiplying by the populations must reproduce the engine exactly.
        starts, ends = _sampleTimes(nDarks=3)
        trapped = np.array([100.0, 200.0, 300.0, 400.0, 500.0])
        basis = releaseBasis(TAU, starts, ends)
        np.testing.assert_allclose(basis @ trapped, _forward(trapped, starts, ends),
                                   rtol=1e-9)

    def testShortDeadComponentContributesNothing(self):
        starts, ends = _sampleTimes(nDarks=1)
        basis = releaseBasis(TAU, starts, ends)
        # tau = 1 s, first sample at 73.6 s: exp(-73.6) is ~1e-32.
        self.assertLess(basis[:, 0].max(), 1e-30)
        self.assertGreater(basis[:, -1].max(), 0.0)

    def testEveryEntryIsANonNegativeFraction(self):
        starts, ends = _sampleTimes(nDarks=5)
        basis = releaseBasis(TAU, starts, ends)
        self.assertTrue(np.all(basis >= 0.0))
        self.assertTrue(np.all(basis <= 1.0))

    def testTotalReleaseApproachesEverythingTrapped(self):
        # Sample far enough out and all of a short-lived population emerges.
        starts = np.array([0.0, 100.0, 200.0, 400.0, 800.0])
        ends = np.array([100.0, 200.0, 400.0, 800.0, 100000.0])
        basis = releaseBasis(np.array([100.0]), starts, ends)
        self.assertAlmostEqual(basis[:, 0].sum(), 1.0, places=9)

    def testAccurateForIntervalsMuchShorterThanTau(self):
        starts = np.array([0.0])
        ends = np.array([1.0e-4])
        basis = releaseBasis(np.array([1.0e4]), starts, ends)
        np.testing.assert_allclose(basis[0, 0], 1.0e-4/1.0e4, rtol=1e-8)

    def testRejectsIntervalsThatRunBackwards(self):
        with self.assertRaises(ValueError):
            releaseBasis(TAU, np.array([10.0]), np.array([5.0]))


class StimulusTestCase(lsst.utils.tests.TestCase):
    def testTrappedFromStimulusMatchesTheEngine(self):
        alpha = np.array([0.05, 0.04, 0.03, 0.02, 0.01])
        rate, duration = 250.0, 54.29
        expected, _ = advance(np.zeros(len(TAU)), TAU, duration, capture=alpha*rate)
        np.testing.assert_allclose(
            trappedFromStimulus(TAU, alpha, rate, duration), expected, rtol=1e-10)

    def testAlphaFromTrappedInvertsIt(self):
        alpha = np.array([0.05, 0.04, 0.03, 0.02, 0.01])
        rate, duration = 250.0, 54.29
        trapped = trappedFromStimulus(TAU, alpha, rate, duration)
        np.testing.assert_allclose(
            alphaFromTrapped(TAU, trapped, rate, duration), alpha, rtol=1e-10)

    def testZeroStimulusTrapsNothing(self):
        np.testing.assert_array_equal(
            trappedFromStimulus(TAU, np.ones(len(TAU)), 0.0, 54.29), 0.0)

    def testLongStimulusSaturatesAtAlphaRateTau(self):
        alpha = np.full(len(TAU), 0.02)
        rate = 100.0
        trapped = trappedFromStimulus(TAU, alpha, rate, 1.0e6)
        np.testing.assert_allclose(trapped, alpha*rate*TAU, rtol=1e-6)


class FitTestCase(lsst.utils.tests.TestCase):
    """Fits against this sequence's actual sampling.

    Only the 100 s, 1000 s and 10000 s components carry leverage here: the
    first sample lands 73.6 s after the stimulus exposure, by which time the 1 s
    population is gone entirely and the 10 s population is down by e^-7.4 and
    contributes to only a handful of the 1450 samples. So the truth vectors
    below put charge in components 2 onwards, and the fit is expected to
    freeze the first two rather than invent values for them.

    Noise levels are per *sample* on an already pixel-averaged curve. The
    global fit averages thousands of illuminated pixels, so sub-electron is
    the realistic regime; per-interval signal here runs from ~44 e- at the
    start to ~0.04 e- at the end.
    """

    TRUTH = np.array([0.0, 0.0, 800.0, 400.0, 200.0])

    def testRecoversNoiselessPopulations(self):
        starts, ends = _sampleTimes()
        result = fitTrapped(TAU, starts, ends, _forward(self.TRUTH, starts, ends))
        np.testing.assert_allclose(result.trapped[2:], self.TRUTH[2:], rtol=1e-6)

    def testReportsUnmeasurableComponentsAsFrozen(self):
        starts, ends = _sampleTimes()
        result = fitTrapped(TAU, starts, ends, _forward(self.TRUTH, starts, ends))
        self.assertTrue(result.frozen[0], "tau=1 s is gone before sampling starts")
        self.assertTrue(result.frozen[1], "tau=10 s has leverage in too few samples")
        self.assertFalse(np.any(result.frozen[2:]))
        np.testing.assert_array_equal(result.trapped[:2], 0.0)

    def testFrozenComponentsDoNotAbsorbNoise(self):
        # Left in the fit, a decayed component takes on whatever value best
        # cancels the noise, and drags the components next to it along.
        rng = np.random.RandomState(21)
        starts, ends = _sampleTimes()
        charge = _forward(self.TRUTH, starts, ends) + rng.normal(0, 0.2, size=len(starts))
        result = fitTrapped(TAU, starts, ends, charge)
        np.testing.assert_array_equal(result.trapped[:2], 0.0)
        np.testing.assert_allclose(result.trapped[2:], self.TRUTH[2:], rtol=0.1)

    def testNeverReturnsNegativePopulations(self):
        # Trapped charge cannot be negative; noise around a near-zero
        # component must not push the answer through zero.
        rng = np.random.RandomState(7)
        starts, ends = _sampleTimes()
        truth = np.array([0.0, 0.0, 0.0, 400.0, 200.0])
        charge = _forward(truth, starts, ends) + rng.normal(0, 2.0, size=len(starts))
        result = fitTrapped(TAU, starts, ends, charge)
        self.assertTrue(np.all(result.trapped >= 0.0))

    def testWeightsDownWeightNoisySamples(self):
        # The long tail is what constrains the 10000 s component; corrupt it
        # and the fit suffers unless the weights say to distrust it.
        rng = np.random.RandomState(3)
        starts, ends = _sampleTimes()
        charge = _forward(self.TRUTH, starts, ends)
        bad = slice(len(starts)//2, None)
        charge[bad] += rng.normal(0, 3.0, size=len(charge[bad]))
        weight = np.ones(len(starts))
        weight[bad] = 1.0e-4
        weighted = fitTrapped(TAU, starts, ends, charge, weight=weight)
        unweighted = fitTrapped(TAU, starts, ends, charge)
        self.assertLess(np.abs(weighted.trapped[4] - self.TRUTH[4]),
                        np.abs(unweighted.trapped[4] - self.TRUTH[4]))

    def testRejectsNegativeWeights(self):
        starts, ends = _sampleTimes(nDarks=2)
        weight = np.ones(len(starts))
        weight[0] = -1.0
        with self.assertRaises(ValueError):
            fitTrapped(TAU, starts, ends, np.zeros(len(starts)), weight=weight)

    def testReportsResidualAndConditionNumber(self):
        starts, ends = _sampleTimes()
        result = fitTrapped(TAU, starts, ends, _forward(self.TRUTH, starts, ends))
        self.assertLess(result.residualRms, 1e-6)
        self.assertGreater(result.conditionNumber, 1.0)
        self.assertEqual(result.nPoints, len(starts))

    def testFitsADarkCurrentWhenAsked(self):
        starts, ends = _sampleTimes()
        darkCurrent = 0.35
        charge = _forward(self.TRUTH, starts, ends) + darkCurrent*(ends - starts)
        result = fitTrapped(TAU, starts, ends, charge, includeDarkCurrent=True)
        self.assertAlmostEqual(result.darkCurrent, darkCurrent, places=4)
        np.testing.assert_allclose(result.trapped[2:], self.TRUTH[2:], rtol=1e-3)

    def testDarkCurrentIsDegenerateWithTheLongestComponent(self):
        # Why the docstring steers callers to measure it from the pre-stimulus
        # dark instead: over a finite window a constant and a slow decay are
        # nearly the same shape, so solving for both inflates the condition
        # number substantially.
        starts, ends = _sampleTimes()
        charge = _forward(self.TRUTH, starts, ends)
        without = fitTrapped(TAU, starts, ends, charge)
        with_ = fitTrapped(TAU, starts, ends, charge, includeDarkCurrent=True)
        self.assertGreater(with_.conditionNumber, 10.0*without.conditionNumber)

    def testCumulativeFitRecoversTheSamePopulations(self):
        # Fitting the accumulated release is the usual view -- it is the
        # curve the chained darks show and the one judged by eye -- so it must
        # agree with the per-interval fit on clean data.
        starts, ends = _sampleTimes()
        charge = _forward(self.TRUTH, starts, ends)
        result = fitTrapped(TAU, starts, ends, np.cumsum(charge), cumulative=True)
        np.testing.assert_allclose(result.trapped[2:], self.TRUTH[2:], rtol=1e-5)

    def testBadIntervalPropagatesInCumulativeSpace(self):
        # Accumulating turns a single bad read into a step that shifts every
        # later sample, so the cumulative fit is *more* exposed to it, not
        # less. Worth knowing: the accumulated view is the one to fit for
        # interpretability, but per-interval is the one to fit when hunting a
        # bad read.
        starts, ends = _sampleTimes()
        clean = _forward(self.TRUTH, starts, ends)
        charge = clean.copy()
        charge[len(charge)//3] += 400.0
        truth = self.TRUTH[2:]

        def worstError(values, cumulative):
            data = np.cumsum(values) if cumulative else values
            got = fitTrapped(TAU, starts, ends, data, cumulative=cumulative).trapped[2:]
            return float(np.max(np.abs(got - truth)/truth))

        self.assertLess(worstError(clean, True), 1e-3, "clean data must fit well")
        self.assertGreater(worstError(charge, True), 0.5,
                           "a step should visibly bias the accumulated fit")

    def testCumulativeFitStillFreezesUnmeasurableComponents(self):
        starts, ends = _sampleTimes()
        charge = np.cumsum(_forward(self.TRUTH, starts, ends))
        result = fitTrapped(TAU, starts, ends, charge, cumulative=True)
        self.assertTrue(result.frozen[0])
        self.assertTrue(result.frozen[1])
        np.testing.assert_array_equal(result.trapped[:2], 0.0)

    def testCumulativeFitHandlesADarkCurrentTerm(self):
        starts, ends = _sampleTimes()
        darkCurrent = 0.35
        charge = np.cumsum(_forward(self.TRUTH, starts, ends) + darkCurrent*(ends - starts))
        result = fitTrapped(TAU, starts, ends, charge, includeDarkCurrent=True,
                            cumulative=True)
        self.assertAlmostEqual(result.darkCurrent, darkCurrent, places=3)

    def testDarkCurrentIsNoneWhenNotFitted(self):
        starts, ends = _sampleTimes()
        result = fitTrapped(TAU, starts, ends, np.zeros(len(starts)))
        self.assertIsNone(result.darkCurrent)

    def testRejectsMismatchedLengths(self):
        starts, ends = _sampleTimes(nDarks=1)
        with self.assertRaises(ValueError):
            fitTrapped(TAU, starts, ends, np.zeros(3))

    def testAllComponentsFrozenIsReportedNotCrashed(self):
        # Sampling only far into the future leaves nothing measurable.
        starts = np.array([1.0e9, 2.0e9])
        ends = np.array([1.0e9 + 10.0, 2.0e9 + 10.0])
        result = fitTrapped(TAU, starts, ends, np.zeros(2))
        self.assertTrue(np.all(result.frozen))
        np.testing.assert_array_equal(result.trapped, 0.0)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()


class SaturatedStimulusTestCase(lsst.utils.tests.TestCase):
    """Trapped populations when capture slows as the traps fill."""

    ALPHA = np.array([0.05, 0.04, 0.03, 0.02, 0.01])

    def testLargeTrapDensityReproducesTheLinearCase(self):
        free = trappedFromStimulus(TAU, self.ALPHA, 250.0, 54.29)
        bound = trappedFromStimulus(TAU, self.ALPHA, 250.0, 54.29, trapDensity=1e12)
        np.testing.assert_allclose(bound, free, rtol=1e-6)

    def testSaturationTrapsLessThanLinear(self):
        free = trappedFromStimulus(TAU, self.ALPHA, 250.0, 54.29)
        bound = trappedFromStimulus(TAU, self.ALPHA, 250.0, 54.29, trapDensity=100.0)
        self.assertTrue(np.all(bound < free))

    def testTrappedGrowsSubLinearlyWithRate(self):
        # The property the whole change exists for: doubling the dose must
        # trap less than twice as much, or the model has nowhere to put the
        # dose dependence the data keeps showing.
        one = trappedFromStimulus(TAU, self.ALPHA, 100.0, 54.29, trapDensity=500.0)
        two = trappedFromStimulus(TAU, self.ALPHA, 200.0, 54.29, trapDensity=500.0)
        self.assertTrue(np.all(two < 2.0*one))
        self.assertTrue(np.all(two > one))

    def testUnsaturatedIsExactlyLinearInRate(self):
        one = trappedFromStimulus(TAU, self.ALPHA, 100.0, 54.29)
        two = trappedFromStimulus(TAU, self.ALPHA, 200.0, 54.29)
        np.testing.assert_allclose(two, 2.0*one, rtol=1e-12)

    def testSaturationApproachesTheTrapDensity(self):
        # A long, bright illumination fills the traps toward N, not beyond.
        density = 300.0
        trapped = trappedFromStimulus(TAU, np.full(len(TAU), 1.0), 1e5, 1e5,
                                      trapDensity=density)
        self.assertTrue(np.all(trapped <= density*1.001))
        self.assertGreater(trapped[-1], 0.9*density)

    def testNonPositiveTrapDensityRejected(self):
        for bad in (0.0, -1.0):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    trappedFromStimulus(TAU, self.ALPHA, 100.0, 54.29, trapDensity=bad)
