"""The trap-state engine: charge capture, decay, and release.

The engine carries a trapped-charge population per time constant per pixel and
propagates it across arbitrary intervals. Two properties matter more than any
particular number, and neither is visible by eye in a reduced image:

* **Charge is conserved.** Charge that leaves the traps must equal charge that
  entered them minus the change in the population. A sign or factor error here
  produces a correction that looks plausible and is wrong everywhere.
* **Propagation composes.** Splitting an interval must give the same answer as
  taking it whole, because the ramp is walked read by read while the gaps
  between exposures are taken in one step.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.state import advance, TrapState

TAU = np.array([1.0, 10.0, 100.0, 1000.0, 10000.0])


def _trapped(value=1000.0, shape=()):
    return np.full((len(TAU),) + shape, value, dtype=float)


class DecayTestCase(lsst.utils.tests.TestCase):
    def testPureDecayFollowsTheExponential(self):
        trapped = _trapped()
        new, released = advance(trapped, TAU, 50.0)
        np.testing.assert_allclose(new, trapped*np.exp(-50.0/TAU), rtol=1e-12)

    def testReleasedIsTheChargeThatLeft(self):
        # With no illumination, everything that leaves the population is
        # released into the well.
        trapped = _trapped()
        new, released = advance(trapped, TAU, 50.0)
        np.testing.assert_allclose(released, trapped - new, rtol=1e-12)

    def testEmptyTrapsReleaseNothing(self):
        new, released = advance(np.zeros(len(TAU)), TAU, 100.0)
        np.testing.assert_array_equal(new, 0.0)
        np.testing.assert_array_equal(released, 0.0)

    def testVeryLongIntervalDrainsWithoutOverflow(self):
        trapped = _trapped()
        new, released = advance(trapped, TAU, 1.0e6)
        self.assertTrue(np.all(np.isfinite(new)))
        self.assertTrue(np.all(np.isfinite(released)))
        np.testing.assert_allclose(new, 0.0, atol=1e-30)
        np.testing.assert_allclose(released, trapped, rtol=1e-12)

    def testZeroIntervalIsANoOp(self):
        trapped = _trapped()
        new, released = advance(trapped, TAU, 0.0, capture=np.full(len(TAU), 3.0))
        np.testing.assert_allclose(new, trapped, rtol=1e-12)
        np.testing.assert_allclose(released, 0.0, atol=1e-30)


class ChargeConservationTestCase(lsst.utils.tests.TestCase):
    def testCapturedMinusReleasedIsTheChangeInPopulation(self):
        capture = np.array([0.5, 2.0, 7.0, 0.1, 30.0])
        for dt in (0.5, 10.857, 314.85, 3600.0, 86400.0):
            with self.subTest(dt=dt):
                trapped = _trapped()
                new, released = advance(trapped, TAU, dt, capture=capture)
                np.testing.assert_allclose(
                    capture*dt - released, new - trapped, rtol=1e-10, atol=1e-12)

    def testHoldsWithEmptyStartingTraps(self):
        capture = np.full(len(TAU), 4.0)
        trapped = np.zeros(len(TAU))
        new, released = advance(trapped, TAU, 250.0, capture=capture)
        np.testing.assert_allclose(capture*250.0 - released, new, rtol=1e-10)


class CompositionTestCase(lsst.utils.tests.TestCase):
    def testSplittingAnIntervalGivesTheSameAnswer(self):
        capture = np.array([0.5, 2.0, 7.0, 0.1, 30.0])
        trapped = _trapped()
        whole, releasedWhole = advance(trapped, TAU, 300.0, capture=capture)

        part, r1 = advance(trapped, TAU, 120.0, capture=capture)
        part, r2 = advance(part, TAU, 180.0, capture=capture)

        np.testing.assert_allclose(part, whole, rtol=1e-10)
        np.testing.assert_allclose(r1 + r2, releasedWhole, rtol=1e-10)

    def testManySmallStepsMatchOneBigStep(self):
        # The ramp is walked read by read; the gap before it is taken whole.
        capture = np.full(len(TAU), 1.5)
        trapped = _trapped()
        whole, releasedWhole = advance(trapped, TAU, 314.85, capture=capture)

        step = trapped
        total = np.zeros_like(trapped)
        for _ in range(29):
            step, released = advance(step, TAU, 314.85/29, capture=capture)
            total += released

        np.testing.assert_allclose(step, whole, rtol=1e-10)
        np.testing.assert_allclose(total, releasedWhole, rtol=1e-10)


class EquilibriumTestCase(lsst.utils.tests.TestCase):
    def testPopulationSaturatesAtCaptureTimesTau(self):
        # Steady illumination for many time constants: dn/dt -> 0 at n = a*phi*tau.
        capture = np.full(len(TAU), 2.0)
        trapped = np.zeros(len(TAU))
        for _ in range(200):
            trapped, _ = advance(trapped, TAU, 1000.0, capture=capture)
        np.testing.assert_allclose(trapped, capture*TAU, rtol=1e-8)

    def testInEquilibriumReleaseBalancesCapture(self):
        capture = np.full(len(TAU), 2.0)
        trapped = capture*TAU
        new, released = advance(trapped, TAU, 100.0, capture=capture)
        np.testing.assert_allclose(new, trapped, rtol=1e-10)
        np.testing.assert_allclose(released, capture*100.0, rtol=1e-10)


class SmallIntervalAccuracyTestCase(lsst.utils.tests.TestCase):
    def testCaptureTermStaysAccurateWhenDtIsTinyComparedToTau(self):
        # released from the capture term is a*phi*(dt - tau*(1 - exp(-dt/tau))),
        # which is a difference of two nearly equal numbers. Naive evaluation
        # loses every significant digit for dt/tau ~ 1e-8; the leading
        # behaviour is a*phi*dt^2/(2*tau).
        tau = np.array([1.0e4])
        capture = np.array([1.0])
        for dt in (1.0e-4, 1.0e-2, 1.0, 10.857):
            with self.subTest(dt=dt):
                _, released = advance(np.zeros(1), tau, dt, capture=capture)
                x = dt/tau[0]
                expected = capture[0]*tau[0]*(x*x/2 - x**3/6 + x**4/24)
                np.testing.assert_allclose(released, expected, rtol=1e-9)

    def testDecayTermStaysAccurateWhenDtIsTinyComparedToTau(self):
        tau = np.array([1.0e4])
        trapped = np.array([1000.0])
        dt = 1.0e-6
        _, released = advance(trapped, tau, dt)
        np.testing.assert_allclose(released, trapped*dt/tau, rtol=1e-6)

    def testReleaseIsNeverNegative(self):
        rng = np.random.RandomState(5)
        trapped = rng.uniform(0, 1e4, size=(len(TAU), 32))
        capture = rng.uniform(0, 10, size=(len(TAU), 32))
        for dt in (1e-6, 1e-3, 1.0, 1e3, 1e6):
            with self.subTest(dt=dt):
                _, released = advance(trapped, TAU[:, None], dt, capture=capture)
                self.assertTrue(np.all(released >= 0.0))


class ShapeTestCase(lsst.utils.tests.TestCase):
    def testBroadcastsOverAnImage(self):
        shape = (16, 24)
        trapped = _trapped(shape=shape)
        capture = np.full((len(TAU),) + shape, 1.0)
        new, released = advance(trapped, TAU, 10.857, capture=capture)
        self.assertEqual(new.shape, (len(TAU),) + shape)
        self.assertEqual(released.shape, (len(TAU),) + shape)

    def testPerPixelResultMatchesScalarResult(self):
        shape = (4, 5)
        trapped = _trapped(shape=shape)
        capture = np.full((len(TAU),) + shape, 3.0)
        new, released = advance(trapped, TAU, 42.0, capture=capture)
        newScalar, releasedScalar = advance(
            _trapped(), TAU, 42.0, capture=np.full(len(TAU), 3.0))
        for index in np.ndindex(shape):
            np.testing.assert_allclose(new[(slice(None),) + index], newScalar, rtol=1e-12)
            np.testing.assert_allclose(released[(slice(None),) + index], releasedScalar,
                                       rtol=1e-12)

    def testDoesNotModifyItsInput(self):
        trapped = _trapped()
        original = trapped.copy()
        advance(trapped, TAU, 100.0, capture=np.full(len(TAU), 1.0))
        np.testing.assert_array_equal(trapped, original)


class ValidationTestCase(lsst.utils.tests.TestCase):
    def testNonPositiveTauRejected(self):
        for bad in (0.0, -1.0):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    advance(np.zeros(1), np.array([bad]), 1.0)

    def testNegativeIntervalRejected(self):
        # Time runs forward. A negative dt means the history was assembled
        # out of order, which is a caller bug worth surfacing.
        with self.assertRaises(ValueError):
            advance(np.zeros(len(TAU)), TAU, -1.0)

    def testMismatchedComponentCountRejected(self):
        with self.assertRaises(ValueError):
            advance(np.zeros(3), TAU, 1.0)


class TrapStateTestCase(lsst.utils.tests.TestCase):
    def testIdleDecaysThePopulationAndDiscardsTheRelease(self):
        # Between exposures the detector is resetting: traps still empty, but
        # the charge they release is flushed rather than collected. Getting
        # this backwards is the most likely silent error in the engine.
        state = TrapState(trapped=_trapped(), tau=TAU, mjd=60000.0)
        state.idle(3600.0)
        np.testing.assert_allclose(state.trapped, _trapped()*np.exp(-3600.0/TAU),
                                   rtol=1e-12)
        self.assertAlmostEqual(state.mjd, 60000.0 + 3600.0/86400.0, places=12)

    def testExposeReturnsTheReleasedCharge(self):
        state = TrapState(trapped=_trapped(), tau=TAU, mjd=60000.0)
        before = state.trapped.copy()
        released = state.expose(100.0)
        np.testing.assert_allclose(released, (before - state.trapped).sum(axis=0),
                                   rtol=1e-10)

    def testIdleAndExposeDecayIdentically(self):
        # The only difference between the two is what happens to the released
        # charge; the population must evolve the same way.
        idled = TrapState(trapped=_trapped(), tau=TAU, mjd=60000.0)
        exposed = TrapState(trapped=_trapped(), tau=TAU, mjd=60000.0)
        idled.idle(500.0)
        exposed.expose(500.0)
        np.testing.assert_allclose(idled.trapped, exposed.trapped, rtol=1e-12)

    def testAdvanceToUsesAbsoluteTime(self):
        # atol is in electrons and is what makes this comparison meaningful:
        # differencing two MJDs near 60000 recovers the interval to about a
        # microsecond, so components that have fully decayed differ in their
        # last bits at denormal magnitudes. Anything below a nano-electron is
        # zero as far as the detector is concerned.
        state = TrapState(trapped=_trapped(), tau=TAU, mjd=60000.0)
        reference = TrapState(trapped=_trapped(), tau=TAU, mjd=60000.0)
        state.idleTo(60000.0 + 7200.0/86400.0)
        reference.idle(7200.0)
        np.testing.assert_allclose(state.trapped, reference.trapped,
                                   rtol=1e-9, atol=1e-9)
        self.assertAlmostEqual(state.mjd, reference.mjd, places=12)

    def testGoingBackwardsInTimeRaises(self):
        state = TrapState(trapped=_trapped(), tau=TAU, mjd=60000.0)
        with self.assertRaises(ValueError):
            state.idleTo(59999.0)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()


class SaturationTestCase(lsst.utils.tests.TestCase):
    """Capture that slows as the traps fill.

    ``dn/dt = c(1 - n/N) - n/tau`` rearranges to ``c - n(1/tau + c/N)``, which
    is still linear in ``n`` -- so saturation costs an effective time constant
    during illumination and nothing else. No numerical integration, and the
    dark case is untouched, which matters because the correction itself only
    ever runs on unilluminated intervals.

    ``saturation`` is the ``c/N`` term, in reciprocal seconds.
    """

    def testZeroSaturationReproducesTheLinearCase(self):
        capture = np.array([0.5, 2.0, 7.0, 0.1, 30.0])
        for dt in (0.5, 10.857, 314.85, 3600.0):
            with self.subTest(dt=dt):
                a = advance(_trapped(), TAU, dt, capture=capture)
                b = advance(_trapped(), TAU, dt, capture=capture,
                            saturation=np.zeros(len(TAU)))
                np.testing.assert_allclose(b[0], a[0], rtol=1e-12)
                np.testing.assert_allclose(b[1], a[1], rtol=1e-12)

    def testSaturationHasNoEffectWithoutIllumination(self):
        # A dark interval must be untouched: c = 0 means c/N = 0 regardless.
        a = advance(_trapped(), TAU, 500.0)
        b = advance(_trapped(), TAU, 500.0, saturation=np.zeros(len(TAU)))
        np.testing.assert_allclose(b[0], a[0], rtol=1e-12)

    def testSaturationSuppressesTheEquilibriumPopulation(self):
        # Unsaturated equilibrium is c*tau; saturated is c/(1/tau + c/N),
        # which is strictly smaller for positive saturation.
        capture = np.full(len(TAU), 2.0)
        sat = np.full(len(TAU), 0.01)
        free, bound = np.zeros(len(TAU)), np.zeros(len(TAU))
        for _ in range(400):
            free, _ = advance(free, TAU, 1000.0, capture=capture)
            bound, _ = advance(bound, TAU, 1000.0, capture=capture, saturation=sat)
        expected = capture/(1.0/TAU + sat)
        np.testing.assert_allclose(bound, expected, rtol=1e-6)
        self.assertTrue(np.all(bound < free))

    def testStrongerSaturationTrapsLess(self):
        capture = np.full(len(TAU), 5.0)
        weak, _ = advance(np.zeros(len(TAU)), TAU, 300.0, capture=capture,
                          saturation=np.full(len(TAU), 0.001))
        strong, _ = advance(np.zeros(len(TAU)), TAU, 300.0, capture=capture,
                            saturation=np.full(len(TAU), 0.1))
        self.assertTrue(np.all(strong < weak))

    def testChargeIsStillConserved(self):
        # Captured charge is now c*(1 - n/N)*dt, which is not c*dt, so the
        # bookkeeping has to account for the suppressed capture explicitly.
        capture = np.array([0.5, 2.0, 7.0, 0.1, 30.0])
        sat = np.array([0.01, 0.02, 0.005, 0.05, 0.001])
        for dt in (1.0, 100.0, 3600.0):
            with self.subTest(dt=dt):
                start = _trapped()
                end, released = advance(start, TAU, dt, capture=capture, saturation=sat)
                # Integrated capture = c*dt - sat*integral(n dt), and
                # integral(n dt) = tau*(released) since release rate is n/tau.
                captured = capture*dt - sat*(TAU*released)
                np.testing.assert_allclose(captured - released, end - start,
                                           rtol=1e-8, atol=1e-10)

    def testCompositionStillHolds(self):
        capture = np.full(len(TAU), 3.0)
        sat = np.full(len(TAU), 0.02)
        whole, releasedWhole = advance(_trapped(), TAU, 300.0, capture=capture,
                                       saturation=sat)
        part, r1 = advance(_trapped(), TAU, 120.0, capture=capture, saturation=sat)
        part, r2 = advance(part, TAU, 180.0, capture=capture, saturation=sat)
        np.testing.assert_allclose(part, whole, rtol=1e-10)
        np.testing.assert_allclose(r1 + r2, releasedWhole, rtol=1e-10)

    def testNegativeSaturationRejected(self):
        with self.assertRaises(ValueError):
            advance(_trapped(), TAU, 1.0, capture=np.ones(len(TAU)),
                    saturation=np.full(len(TAU), -0.1))

    def testSaturatedReleaseIsAccurateForShortIntervals(self):
        # The same cancellation the unsaturated path guards with _lag: for
        # dt much shorter than the effective time constant, the release from
        # the capture term goes as c*dt^2/(2*tauEff) and a naive difference
        # of two nearly equal terms loses every digit.
        tau = np.array([1.0e4])
        capture = np.array([1.0])
        sat = np.array([1.0e-5])
        tauEff = 1.0/(1.0/tau[0] + sat[0])
        for dt in (1.0e-4, 1.0e-2, 1.0):
            with self.subTest(dt=dt):
                _, released = advance(np.zeros(1), tau, dt, capture=capture,
                                      saturation=sat)
                x = dt/tauEff
                expected = (capture[0]*tauEff/tau[0])*tauEff*(
                    x*x/2 - x**3/6 + x**4/24)
                np.testing.assert_allclose(released, expected, rtol=1e-8)
