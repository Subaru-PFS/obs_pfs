"""Predicting a persistence ramp and subtracting it from a cumulative cube.

The subtraction runs inside ``makeNirExposure`` on a ``(H, W, N)`` cube that
is already the largest thing in the process — a 4096x4096x100 ramp is 6.7 GB
and the surrounding code peaks near 22 GB. So the contract here is the same
one ``subtractDarkCube`` keeps: walk the reads, subtract in place, never
materialize a second cube.

``predictCube`` exists for tests and diagnostics, where the arrays are small.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.apply import predictCube, subtractPersistence
from lsst.obs.pfs.persistence.state import TrapState

TAU = np.array([1.0, 10.0, 100.0, 1000.0, 10000.0])
SHAPE = (6, 8)
FRAME_TIME = 10.857
NREADS = 29


def _readTimes(nreads=NREADS):
    return (np.arange(nreads) + 1.0)*FRAME_TIME


def _state(value=1000.0, shape=SHAPE):
    return TrapState(trapped=np.full((len(TAU),) + shape, value, dtype=float),
                     tau=TAU, mjd=60000.0)


class PredictTestCase(lsst.utils.tests.TestCase):
    def testEmptyTrapsPredictNothing(self):
        state = TrapState(trapped=np.zeros((len(TAU),) + SHAPE), tau=TAU, mjd=60000.0)
        got = predictCube(state, _readTimes())
        self.assertEqual(got.shape, SHAPE + (NREADS,))
        np.testing.assert_array_equal(got, 0.0)

    def testSingleComponentMatchesTheClosedForm(self):
        tau = np.array([100.0])
        state = TrapState(trapped=np.full((1,) + SHAPE, 500.0), tau=tau, mjd=60000.0)
        times = _readTimes()
        got = predictCube(state, times)
        expected = 500.0*(1.0 - np.exp(-times/tau[0]))
        for index in np.ndindex(SHAPE):
            np.testing.assert_allclose(got[index], expected, rtol=1e-10)

    def testComponentsAddIndependently(self):
        times = _readTimes()
        whole = predictCube(_state(), times)
        parts = np.zeros(SHAPE + (len(times),))
        for i in range(len(TAU)):
            single = TrapState(trapped=np.full((1,) + SHAPE, 1000.0),
                               tau=TAU[i:i+1], mjd=60000.0)
            parts += predictCube(single, times)
        np.testing.assert_allclose(whole, parts, rtol=1e-10)

    def testPredictionIsMonotonicAndBounded(self):
        # Released charge only accumulates, and cannot exceed what was trapped.
        got = predictCube(_state(), _readTimes())
        self.assertTrue(np.all(np.diff(got, axis=-1) >= 0.0))
        self.assertTrue(np.all(got <= 1000.0*len(TAU) + 1e-9))

    def testSelfCaptureAddsSignal(self):
        # Light collected during this ramp fills traps that release within it.
        times = _readTimes()
        without = predictCube(_state(), times)
        capture = np.full((len(TAU),) + SHAPE, 1.0)
        with_ = predictCube(_state(), times, capture=capture)
        self.assertTrue(np.all(with_ >= without))

    def testStateIsLeftAtTheEndOfTheRamp(self):
        state = _state()
        before = state.trapped.copy()
        predictCube(state, _readTimes())
        self.assertLess(state.trapped.sum(), before.sum())
        # Compare elapsed seconds, not the absolute MJD: adding 29 small
        # increments to a number near 60000 drifts in the last bits, which is
        # microseconds against a 10.9 s cadence.
        # A millisecond is nine orders of magnitude below the 10.9 s cadence;
        # the residual is the last-bit drift of 29 additions to an MJD.
        elapsed = (state.mjd - 60000.0)*86400.0
        self.assertAlmostEqual(elapsed, _readTimes()[-1], delta=1e-3)

    def testCallerCanKeepItsOwnStateByCopying(self):
        state = _state()
        predictCube(state.copy(), _readTimes())
        np.testing.assert_array_equal(state.trapped, _state().trapped)

    def testReadTimesMustIncrease(self):
        with self.assertRaises(ValueError):
            predictCube(_state(), np.array([10.0, 5.0, 20.0]))

    def testFirstReadTimeMustBePositive(self):
        with self.assertRaises(ValueError):
            predictCube(_state(), np.array([-1.0, 5.0]))


class SubtractTestCase(lsst.utils.tests.TestCase):
    def testRemovesExactlyWhatWasPredicted(self):
        # The headline property: a ramp made of nothing but persistence
        # subtracts to zero.
        times = _readTimes()
        predicted = predictCube(_state(), times)
        cube = predicted.copy()
        subtractPersistence(cube, _state(), times)
        np.testing.assert_allclose(cube, 0.0, atol=1e-9)

    def testLeavesRealSignalBehind(self):
        times = _readTimes()
        rng = np.random.RandomState(4)
        signal = np.cumsum(rng.uniform(0, 100, size=SHAPE + (len(times),)), axis=-1)
        cube = signal + predictCube(_state(), times)
        subtractPersistence(cube, _state(), times)
        np.testing.assert_allclose(cube, signal, rtol=1e-8, atol=1e-8)

    def testModifiesTheCubeInPlace(self):
        times = _readTimes()
        cube = np.zeros(SHAPE + (len(times),))
        original = cube
        subtractPersistence(cube, _state(), times)
        self.assertIs(cube, original)
        self.assertTrue(np.all(cube <= 0.0))

    def testEmptyStateIsANoOp(self):
        times = _readTimes()
        rng = np.random.RandomState(9)
        signal = np.cumsum(rng.uniform(0, 100, size=SHAPE + (len(times),)), axis=-1)
        cube = signal.copy()
        state = TrapState(trapped=np.zeros((len(TAU),) + SHAPE), tau=TAU, mjd=60000.0)
        subtractPersistence(cube, state, times)
        np.testing.assert_array_equal(cube, signal)

    def testGainConvertsElectronsToAdu(self):
        # The model is fitted in electrons; the ramp at the subtraction point
        # is still in ADU, exactly as it is for the dark.
        times = _readTimes()
        electrons = predictCube(_state(), times)
        cube = electrons.copy()/2.5
        subtractPersistence(cube, _state(), times, gain=2.5)
        np.testing.assert_allclose(cube, 0.0, atol=1e-9)

    def testRejectsAMismatchedReadCount(self):
        cube = np.zeros(SHAPE + (5,))
        with self.assertRaises(ValueError):
            subtractPersistence(cube, _state(), _readTimes())

    def testRejectsMismatchedPixelShape(self):
        cube = np.zeros((3, 3, NREADS))
        with self.assertRaises(ValueError):
            subtractPersistence(cube, _state(), _readTimes())

    def testAgreesWithPredictCube(self):
        times = _readTimes()
        cube = np.zeros(SHAPE + (len(times),))
        subtractPersistence(cube, _state(), times)
        np.testing.assert_allclose(-cube, predictCube(_state(), times), rtol=1e-10)

    def testWorksOnFloat32Cubes(self):
        # Production cubes are float32; the arithmetic must not silently
        # promote them and double the memory.
        times = _readTimes()
        cube = np.zeros(SHAPE + (len(times),), dtype=np.float32)
        subtractPersistence(cube, _state(), times)
        self.assertEqual(cube.dtype, np.float32)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
