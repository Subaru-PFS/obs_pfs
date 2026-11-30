"""Carrying a trap state through a history of events, and predicting release.

The engine owns the decay between illuminations and the bookkeeping that is
easy to get wrong: a measured dose includes release from earlier exposures,
so the release the model predicts over that ramp (the quantity the correction
subtracts) comes off before the remainder fills the traps. Hidden exposures
fill them at the camera's idle capture efficiency; masked or unmodelled
pixels are not illuminated and are flagged, and filled ones (a dose estimated
from its neighbours) are illuminated and flagged.
"""
import unittest
from dataclasses import replace

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.engine import (
    FLAG_DOSE_BOUND, FLAG_DOSE_FILLED, FLAG_DOSE_INVALID, FLAG_DOSE_MASKED, FLAG_UNMODELLED, Exposure, Idle,
    Interrupt, RampReads, Reset, advance, predict, rampImage, rampImageKernel, utrWeights)
from lsst.obs.pfs.persistence.fit import trappedFromStimulus
from lsst.obs.pfs.persistence.grids import BlockGrid, LabelGrid, Parameter
from lsst.obs.pfs.persistence.history import Stimulus, integrateHistory
from lsst.obs.pfs.persistence.models import ModelFormBase, SumOfExponentials, linearIlluminate
from lsst.obs.pfs.persistence.state import IntegratedVisit, PersistenceState
from lsst.obs.pfs.persistence.types import PersistenceModel

TAU = np.array([3.16, 31.6, 316.0, 3160.0, 31600.0])
ALPHA = np.array([0.02, 0.015, 0.01, 0.006, 0.004])
SHAPE = (24, 16)
DAY = 86400.0
START = 61345.0
FRAME = 7.00762


def _form(alpha=ALPHA, grid=None):
    grid = BlockGrid(*SHAPE) if grid is None else grid
    values = np.asarray(alpha)
    if values.ndim == 1:
        values = values.reshape(-1, 1, 1)
    return SumOfExponentials(TAU, alpha=Parameter(values, grid))


def _model(**kwargs):
    return PersistenceModel(form=_form(**kwargs))


def _state(trapped=None, mjd=START):
    if trapped is None:
        trapped = np.zeros((len(TAU),) + SHAPE, dtype=np.float32)
    return PersistenceState(trapped=trapped, tau=TAU, mjd=mjd, spectrograph=1,
                            modelTag="m", doseTag="d")


def _charge(seed=1, scale=3e4):
    return np.random.RandomState(seed).uniform(0.0, scale, size=SHAPE)


def _ramp(read0, nRead=40, first=1, last=-4, estimator="utr", width=SHAPE[1]):
    last = nRead + last if last < 0 else last
    reads = tuple(range(first + 1, last + 1)) if estimator == "utr" else (first, last)
    return RampReads(read0=read0, frame=FRAME, reads=reads, estimator=estimator, width=width)


class UtrTestCase(lsst.utils.tests.TestCase):
    def testMatchesIsrWeights(self):
        # PfsIsrTask.calcUTRWeights, Eq 4.24 in RHL.
        for n in (2, 3, 10, 131):
            with self.subTest(n=n):
                expected = [(12*i - 6*(n - 1))/(n*(n*n - 1)) for i in range(n)]
                np.testing.assert_allclose(utrWeights(n), expected, rtol=1e-14, atol=1e-18)

    def testLinearRampGivesSlopeTimesIntervals(self):
        # ISR's image is the UTR rate per read times (n - 1).
        cumulative = 5.0*np.arange(12, dtype=float)[None, None, :] + 100.0
        self.assertAlmostEqual(rampImage(cumulative, "utr")[0, 0], 5.0*11, places=10)

    def testCdsIsLastMinusFirst(self):
        cumulative = np.random.RandomState(2).uniform(size=(3, 4, 2))
        np.testing.assert_allclose(rampImage(cumulative, "cds"), cumulative[..., 1] - cumulative[..., 0])


class PredictTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.trapped = np.random.RandomState(3).uniform(0.0, 100.0, size=(len(TAU),) + SHAPE)

    def testCumulativeReleaseIsTheClosedForm(self):
        times = np.array([0.0, 10.0, 100.0, 1000.0])
        got = predict(self.trapped, TAU, times)
        self.assertEqual(got.shape, SHAPE + (len(times),))
        expected = np.einsum("cyx,ck->yxk", self.trapped, 1.0 - np.exp(-times[None, :]/TAU[:, None]))
        np.testing.assert_allclose(got, expected, rtol=1e-12)

    def testPerColumnTimes(self):
        ramp = _ramp(START, nRead=12)
        times = ramp.readTimes()  # (nRead, W) seconds from read 0's start
        got = predict(self.trapped, TAU, times)
        for x in (0, 7, SHAPE[1] - 1):
            np.testing.assert_allclose(got[:, x, :], predict(self.trapped[:, :, x:x+1], TAU,
                                                             times[:, x])[:, 0, :], rtol=1e-12)
        self.assertTrue(np.all(np.diff(times, axis=1) > 0.0))  # later columns are read later

    def testRampKernelEqualsTheBruteForceImage(self):
        for estimator in ("utr", "cds"):
            with self.subTest(estimator=estimator):
                ramp = _ramp(START + 100.0/DAY, nRead=30, estimator=estimator)
                cumulative = predict(self.trapped, TAU, ramp.readTimes(fromMjd=START))
                brute = rampImage(cumulative, estimator)
                kernel = rampImageKernel(TAU, ramp, fromMjd=START)
                np.testing.assert_allclose(np.einsum("cyx,cx->yx", self.trapped, kernel), brute,
                                           rtol=1e-10)


class AdvanceTestCase(lsst.utils.tests.TestCase):
    def testLinearCaseReproducesThePrototypeHistory(self):
        history = [Stimulus(mjd=START + t/DAY, duration=d, charge=_charge(i))
                   for i, (t, d) in enumerate([(0.0, 900.0), (1000.0, 30.0), (5000.0, 300.0),
                                               (20000.0, 900.0)])]
        target = START + 30000.0/DAY
        expected = integrateHistory(_form(), history, target)
        events = [Exposure(visit=i, start=s.mjd, duration=s.duration, charge=s.charge,
                           source="measured") for i, s in enumerate(history)]
        got = advance(_state(), _model(), events, until=target)
        # float32 storage; the 3.16 s class underflows float32 long before float64.
        np.testing.assert_allclose(got.trapped, expected.trapped, rtol=2e-6,
                                   atol=1e-6*expected.trapped.max())
        self.assertEqual(got.mjd, target)
        self.assertEqual(got.visits, [IntegratedVisit(i, "measured") for i in range(4)])

    def testDecayBetweenEventsIsExact(self):
        trapped = np.random.RandomState(4).uniform(0.0, 100.0, size=(len(TAU),) + SHAPE)
        got = advance(_state(np.asarray(trapped, dtype=np.float32)), _model(), [],
                      until=START + 3600.0/DAY)
        expected = np.asarray(trapped, dtype=np.float32)*np.exp(-3600.0/TAU)[:, None, None]
        np.testing.assert_allclose(got.trapped, expected, rtol=1e-6, atol=1e-30)

    def testIdleEventIsTheSameDecay(self):
        state = _state(np.full((len(TAU),) + SHAPE, 50.0, dtype=np.float32))
        implicit = advance(state, _model(), [], until=START + 500.0/DAY)
        explicit = advance(state, _model(), [Idle(start=START + 100.0/DAY, duration=200.0)],
                           until=START + 500.0/DAY)
        np.testing.assert_allclose(explicit.trapped, implicit.trapped, rtol=1e-6)

    def testMeasuredDoseHasThePredictedReleaseRemoved(self):
        # A dose that is new light plus the release predicted from the state
        # leaves the same state as the new light alone.
        rng = np.random.RandomState(5)
        trapped = np.asarray(rng.uniform(0.0, 200.0, size=(len(TAU),) + SHAPE), dtype=np.float32)
        read0 = START + 60.0/DAY
        ramp = _ramp(read0, nRead=131)
        newLight = _charge(6)
        release = np.einsum("cyx,cx->yx", np.asarray(trapped, dtype=float)*np.exp(-60.0/TAU)[:, None, None],
                            rampImageKernel(TAU, ramp, fromMjd=read0))
        start = read0 + 2*FRAME/DAY
        until = START + 2000.0/DAY
        measured = Exposure(visit=7, start=start, duration=900.0, charge=newLight + release,
                            source="measured", ramp=ramp)
        pure = Exposure(visit=7, start=start, duration=900.0, charge=newLight, source="measured")
        got = advance(_state(trapped), _model(), [measured], until=until)
        expected = advance(_state(trapped), _model(), [pure], until=until)
        np.testing.assert_allclose(got.trapped, expected.trapped, rtol=1e-5)
        self.assertGreater(release.mean(), 1.0)  # the test is not vacuous

    def testHiddenExposureFillsAtItsEfficiency(self):
        full = advance(_state(), _model(), [Exposure(visit=1, start=START, duration=900.0,
                                                     charge=_charge(), source="templated")],
                       until=START + 1000.0/DAY)
        idle = advance(_state(), _model(), [Exposure(visit=1, start=START, duration=900.0,
                                                     charge=_charge(), source="templated",
                                                     efficiency=0.53)],
                       until=START + 1000.0/DAY)
        np.testing.assert_allclose(idle.trapped, 0.53*full.trapped, rtol=1e-6)
        self.assertEqual(idle.visits, [IntegratedVisit(1, "templated")])

    def testZeroDoseIsRecordedButTrapsNothing(self):
        got = advance(_state(), _model(), [Exposure(visit=3, start=START, duration=900.0,
                                                    charge=None, source="zero")],
                      until=START + 1000.0/DAY)
        self.assertFalse(got.trapped.any())
        self.assertEqual(got.visits, [IntegratedVisit(3, "zero")])

    def testMaskedPixelsAreNotIlluminatedAndAreFlagged(self):
        mask = np.zeros(SHAPE, dtype=bool)
        mask[3, 4] = mask[10, 0] = True
        got = advance(_state(), _model(), [Exposure(visit=1, start=START, duration=30.0,
                                                    charge=_charge(), source="measured", mask=mask)],
                      until=START + 100.0/DAY)
        self.assertFalse(got.trapped[:, mask].any())
        self.assertTrue(got.trapped[:, ~mask].all())
        np.testing.assert_array_equal(got.flags & FLAG_DOSE_MASKED != 0, mask)

    def testFilledPixelsAreIlluminatedAndFlagged(self):
        # A filled dose pixel (BAD in that ramp only, its charge estimated from its neighbours) is
        # illuminated like any other, and the state records that its dose was estimated.
        filled = np.zeros(SHAPE, dtype=bool)
        filled[3, 4] = filled[10, 0] = True
        exposure = Exposure(visit=1, start=START, duration=30.0, charge=_charge(), source="measured")
        plain = advance(_state(), _model(), [exposure], until=START + 100.0/DAY)
        got = advance(_state(), _model(), [replace(exposure, filled=filled)], until=START + 100.0/DAY)
        np.testing.assert_array_equal(got.trapped, plain.trapped)
        np.testing.assert_array_equal(got.flags, np.where(filled, FLAG_DOSE_FILLED, 0))
        self.assertNotIn(FLAG_DOSE_FILLED, (FLAG_DOSE_MASKED, FLAG_UNMODELLED, FLAG_DOSE_INVALID))

    def testBoundedPixelsAreIlluminatedAndFlagged(self):
        # A saturated pixel dosed with a lower bound is illuminated with it, and the state
        # records that its charge rests on a bound.
        bounded = np.zeros(SHAPE, dtype=bool)
        bounded[3, 4] = bounded[10, 0] = True
        exposure = Exposure(visit=1, start=START, duration=30.0, charge=_charge(), source="measured")
        plain = advance(_state(), _model(), [exposure], until=START + 100.0/DAY)
        got = advance(_state(), _model(), [replace(exposure, bounded=bounded)], until=START + 100.0/DAY)
        np.testing.assert_array_equal(got.trapped, plain.trapped)
        np.testing.assert_array_equal(got.flags, np.where(bounded, FLAG_DOSE_BOUND, 0))
        self.assertEqual(FLAG_DOSE_BOUND, 16)

    def testABoundedPlaneMustMatchTheState(self):
        exposure = Exposure(visit=1, start=START, duration=30.0, charge=_charge(), source="measured",
                            bounded=np.zeros((3, 3), dtype=bool))
        with self.assertRaises(ValueError):
            advance(_state(), _model(), [exposure], until=START + 100.0/DAY)

    def testFilledMaskMustMatchTheState(self):
        with self.assertRaises(ValueError):
            advance(_state(), _model(), [Exposure(visit=1, start=START, duration=30.0, charge=_charge(),
                                                  source="measured", filled=np.zeros((2, 2), dtype=bool))],
                    until=START + 100.0/DAY)

    def testInvalidDosePixelsAreNotIlluminatedAndAreFlagged(self):
        charge = _charge()
        charge[1, 1] = np.nan
        charge[2, 2] = -50.0
        got = advance(_state(), _model(), [Exposure(visit=1, start=START, duration=30.0,
                                                    charge=charge, source="measured")],
                      until=START + 100.0/DAY)
        self.assertFalse(got.trapped[:, 1, 1].any())
        self.assertFalse(got.trapped[:, 2, 2].any())
        self.assertTrue(got.flags[1, 1] & FLAG_DOSE_INVALID)
        self.assertFalse(got.flags[2, 2] & FLAG_DOSE_INVALID)  # negative is noise, not invalid
        self.assertTrue(np.all(np.isfinite(got.trapped)))

    def testUnmodelledPixelsAreNotIlluminatedAndAreFlagged(self):
        labels = np.zeros(SHAPE, dtype=np.int32)
        labels[0, :] = -1
        form = SumOfExponentials(TAU, alpha=Parameter(ALPHA.reshape(-1, 1), LabelGrid(labels)))
        badPixelMask = np.zeros(SHAPE, dtype=np.uint8)
        badPixelMask[5, 5] = 1
        model = PersistenceModel(form=form, badPixelMask=badPixelMask)
        got = advance(_state(), model, [Exposure(visit=1, start=START, duration=30.0,
                                                 charge=_charge(), source="measured")],
                      until=START + 100.0/DAY)
        unmodelled = (labels < 0) | (badPixelMask != 0)
        self.assertTrue(np.all(np.isfinite(got.trapped)))
        self.assertFalse(got.trapped[:, unmodelled].any())
        np.testing.assert_array_equal(got.flags & FLAG_UNMODELLED != 0, unmodelled)

    def testInfiniteParametersAreValues(self):
        # inf is a legitimate parameter value (e.g. no saturation); only NaN means "no value".
        class Saturating(ModelFormBase):
            modelName = "TEST_SATURATING"
            version = 1
            parameterNames = ("alpha", "dsat")

            def illuminate(self, trapped, illumination, duration, params):
                scale = 1.0/(1.0 + illumination/params["dsat"])
                return linearIlluminate(trapped, self.tau, params["alpha"]*scale, illumination,
                                        duration)

        dsat = np.full(SHAPE, 1e4)
        dsat[:, :8] = np.inf
        dsat[0, 0] = np.nan
        form = Saturating(TAU, alpha=Parameter(ALPHA.reshape(-1, 1, 1), BlockGrid(*SHAPE)),
                          dsat=Parameter(dsat, BlockGrid(1, 1)))
        got = advance(_state(), PersistenceModel(form=form),
                      [Exposure(visit=1, start=START, duration=30.0, charge=_charge(), source="measured")],
                      until=START + 30.0/DAY)
        linear = advance(_state(), _model(),
                         [Exposure(visit=1, start=START, duration=30.0, charge=_charge(), source="measured")],
                         until=START + 30.0/DAY)
        np.testing.assert_allclose(got.trapped[:, 1:, :8], linear.trapped[:, 1:, :8], rtol=1e-7)
        self.assertTrue(np.all(got.trapped[:, :, 8:] < linear.trapped[:, :, 8:]))
        unmodelled = got.flags & FLAG_UNMODELLED != 0
        self.assertEqual(int(unmodelled.sum()), 1)
        self.assertTrue(unmodelled[0, 0])

    def testFormsReceiveCContiguousArrays(self):
        # Gathering pixels with a boolean mask leaves the class axis innermost; forms run
        # several times slower on such arrays, so the engine hands them C-ordered copies.
        seen = []

        class Recording(ModelFormBase):
            modelName = "TEST_RECORDING"
            version = 1
            parameterNames = ("alpha",)

            def illuminate(self, trapped, illumination, duration, params):
                seen.append((trapped.flags.c_contiguous, illumination.flags.c_contiguous,
                             params["alpha"].flags.c_contiguous))
                return linearIlluminate(trapped, self.tau, params["alpha"], illumination, duration)

        alpha = np.random.RandomState(9).uniform(0.0, 0.03, size=(len(TAU),) + SHAPE)
        form = Recording(TAU, alpha=Parameter(alpha, BlockGrid(1, 1)))
        mask = np.zeros(SHAPE, dtype=bool)
        mask[2, 3] = True
        advance(_state(), PersistenceModel(form=form),
                [Exposure(visit=1, start=START, duration=30.0, charge=_charge(), source="measured",
                          mask=mask)], until=START + 30.0/DAY, bandRows=8)
        self.assertTrue(seen)
        self.assertTrue(all(all(flags) for flags in seen), seen)

    def testResetCallsTheForm(self):
        class Halving(ModelFormBase):
            modelName = "TEST_HALVING"
            version = 1
            parameterNames = ("alpha",)

            def illuminate(self, trapped, illumination, duration, params):
                return linearIlluminate(trapped, self.tau, params["alpha"], illumination, duration)

            def reset(self, trapped, kind, params):
                return 0.5*trapped

        form = Halving(TAU, alpha=Parameter(ALPHA.reshape(-1, 1, 1), BlockGrid(*SHAPE)))
        state = _state(np.full((len(TAU),) + SHAPE, 10.0, dtype=np.float32))
        got = advance(state, PersistenceModel(form=form), [Reset(time=START)], until=START)
        np.testing.assert_allclose(got.trapped, 5.0, rtol=1e-7)
        identity = advance(state, _model(), [Reset(time=START)], until=START)
        np.testing.assert_array_equal(identity.trapped, state.trapped)

    def testWarmUpEmptiesTheTraps(self):
        state = _state(np.full((len(TAU),) + SHAPE, 10.0, dtype=np.float32))
        state.flags[:] = FLAG_DOSE_MASKED
        got = advance(state, _model(), [Interrupt(time=START + 1.0/DAY, kind="warmup")],
                      until=START + 2.0/DAY)
        self.assertFalse(got.trapped.any())
        self.assertFalse(got.flags.any())
        self.assertEqual(got.provenance["interrupts"], [{"mjd": START + 1.0/DAY, "kind": "warmup"}])

    def testHistoryStartEmptiesTheTraps(self):
        # A history that starts with no warm-up before it assumes the state is zero there.
        state = _state(np.full((len(TAU),) + SHAPE, 10.0, dtype=np.float32))
        got = advance(state, _model(), [Interrupt(time=START + 1.0/DAY, kind="start")],
                      until=START + 2.0/DAY)
        self.assertFalse(got.trapped.any())
        self.assertEqual(got.provenance["interrupts"], [{"mjd": START + 1.0/DAY, "kind": "start"}])

    def testLeakMarksTheStateUnreliable(self):
        state = _state(np.full((len(TAU),) + SHAPE, 10.0, dtype=np.float32))
        got = advance(state, _model(), [Interrupt(time=START + 1.0/DAY, kind="leak")],
                      until=START + 2.0/DAY)
        self.assertTrue(got.trapped.all())
        self.assertEqual(got.provenance["unreliable"], [{"mjd": START + 1.0/DAY, "kind": "leak"}])

    def testUnknownInterruptIsRejected(self):
        with self.assertRaises(ValueError):
            Interrupt(time=START, kind="earthquake")

    def testEventsBeforeTheStateAreRejected(self):
        with self.assertRaises(ValueError):
            advance(_state(), _model(), [Reset(time=START - 1.0/DAY)], until=START)

    def testUntilBeforeTheLastEventIsRejected(self):
        with self.assertRaises(ValueError):
            advance(_state(), _model(), [Reset(time=START + 2.0/DAY)], until=START + 1.0/DAY)

    def testEventsAreTakenInTimeOrder(self):
        events = [Exposure(visit=2, start=START + 600.0/DAY, duration=30.0, charge=_charge(2),
                           source="measured"),
                  Exposure(visit=1, start=START, duration=30.0, charge=_charge(1), source="measured")]
        got = advance(_state(), _model(), events, until=START + 1000.0/DAY)
        ordered = advance(_state(), _model(), events[::-1], until=START + 1000.0/DAY)
        np.testing.assert_array_equal(got.trapped, ordered.trapped)
        self.assertEqual([v.visit for v in got.visits], [1, 2])

    def testBandsEqualTheWholeFrame(self):
        grid = BlockGrid(8, 1)
        alpha = np.random.RandomState(7).uniform(0.0, 0.03,
                                                 size=(len(TAU),) + grid.unitShape(SHAPE))
        model = PersistenceModel(form=SumOfExponentials(TAU, alpha=Parameter(alpha, grid)))
        read0 = START + 300.0/DAY
        events = [Exposure(visit=1, start=START, duration=30.0, charge=_charge(1), source="measured"),
                  Reset(time=read0 - FRAME/DAY),
                  Exposure(visit=2, start=read0 + 2*FRAME/DAY, duration=900.0, charge=_charge(2),
                           source="measured", ramp=_ramp(read0, nRead=131))]
        whole = advance(_state(), model, events, until=START + 3000.0/DAY, bandRows=SHAPE[0])
        banded = advance(_state(), model, events, until=START + 3000.0/DAY, bandRows=5)
        np.testing.assert_array_equal(banded.trapped, whole.trapped)

    def testThreadsEqualOneThread(self):
        grid = BlockGrid(8, 1)
        alpha = np.random.RandomState(8).uniform(0.0, 0.03,
                                                 size=(len(TAU),) + grid.unitShape(SHAPE))
        model = PersistenceModel(form=SumOfExponentials(TAU, alpha=Parameter(alpha, grid)))
        read0 = START + 300.0/DAY
        mask = np.zeros(SHAPE, dtype=bool)
        mask[7, 3] = True
        events = [Exposure(visit=1, start=START, duration=30.0, charge=_charge(1), source="measured",
                           mask=mask),
                  Exposure(visit=2, start=read0 + 2*FRAME/DAY, duration=900.0, charge=_charge(2),
                           source="measured", ramp=_ramp(read0, nRead=131))]
        one = advance(_state(), model, events, until=START + 3000.0/DAY, bandRows=3, threads=1)
        many = advance(_state(), model, events, until=START + 3000.0/DAY, bandRows=3, threads=4)
        np.testing.assert_array_equal(many.trapped, one.trapped)
        np.testing.assert_array_equal(many.flags, one.flags)

    def testInputStateIsNotModified(self):
        state = _state()
        before = state.trapped.copy()
        advance(state, _model(), [Exposure(visit=1, start=START, duration=30.0, charge=_charge(),
                                           source="measured")], until=START + 100.0/DAY)
        np.testing.assert_array_equal(state.trapped, before)
        self.assertEqual(state.visits, [])
        self.assertEqual(state.mjd, START)

    def testSingleExposureMatchesTheClosedForm(self):
        charge = np.full(SHAPE, 18000.0)
        got = advance(_state(), _model(), [Exposure(visit=1, start=START, duration=900.0,
                                                    charge=charge, source="measured")],
                      until=START + 900.0/DAY)
        expected = trappedFromStimulus(TAU, ALPHA, 20.0, 900.0)
        np.testing.assert_allclose(got.trapped[:, 0, 0], expected, rtol=1e-6)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
