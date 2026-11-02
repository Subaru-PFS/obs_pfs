"""Per-read timing for H4 ramps.

The raw files carry no per-read timestamp: the per-read extension headers hold
only ``W_H4RAMP`` / ``W_H4GRUP`` / ``W_H4READ``. Read times must therefore be
reconstructed from the ramp start (``MJD-STR``) and the per-read cadence
(``W_H4FRMT``), and anything that models a time-dependent detector effect
depends on getting that reconstruction right.

The consistency check that anchors the convention is ``DARKTIME ==
W_H4FRMT * W_H4NRED``: the last read completes at the end of the ramp.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.raw import PfsRaw

#: Values from a real IRP1 dark, visit 140881 (day_obs 20260404).
FRAME_TIME = 10.857
NREADS = 29
MJD_STR = 61134.7922568


def _makeNirRaw(**overrides):
    """A PfsRaw carrying only the header cards the timing methods read."""
    metadata = {
        "W_ARM": 3,
        "W_H4NRED": NREADS,
        "W_H4FRMT": FRAME_TIME,
        "MJD-STR": MJD_STR,
        "DARKTIME": FRAME_TIME * NREADS,
    }
    metadata.update(overrides)
    for key in [k for k, v in metadata.items() if v is None]:
        del metadata[key]

    raw = PfsRaw.__new__(PfsRaw)
    raw.path = "unused"
    raw.pfsCategory = None
    raw._metadata = metadata
    raw._detector = None
    raw._obsInfo = None
    raw._visitInfo = None
    return raw


class FrameTimeTestCase(lsst.utils.tests.TestCase):
    def testReturnsHeaderCadence(self):
        self.assertAlmostEqual(_makeNirRaw().frameTime, FRAME_TIME)

    def testMissingCardIsALoudError(self):
        # A silent 0.0 or None would collapse every read onto the same time
        # and produce a plausible-looking but meaningless fit.
        raw = _makeNirRaw(**{"W_H4FRMT": None})
        with self.assertRaises(RuntimeError):
            raw.frameTime

    def testNonPhysicalCadenceIsALoudError(self):
        for bad in (0.0, -1.0):
            with self.subTest(bad=bad):
                with self.assertRaises(RuntimeError):
                    _makeNirRaw(**{"W_H4FRMT": bad}).frameTime

    def testCcdHasNoFrameTime(self):
        with self.assertRaises(RuntimeError):
            _makeNirRaw(**{"W_ARM": 1, "W_H4FRMT": None}).frameTime


class ReadTimeTestCase(lsst.utils.tests.TestCase):
    def testFirstReadCompletesAfterOneFrame(self):
        self.assertAlmostEqual(_makeNirRaw().readTime(0), FRAME_TIME)

    def testReadTimesAreUniformlySpaced(self):
        raw = _makeNirRaw()
        times = np.array([raw.readTime(k) for k in range(NREADS)])
        np.testing.assert_allclose(np.diff(times), FRAME_TIME, rtol=1e-12)

    def testLastReadEndsAtDarkTime(self):
        # This is the anchor for the whole convention: the ramp duration
        # reported in the header must equal the completion time of its last
        # read. If these disagree the reconstruction is wrong.
        raw = _makeNirRaw()
        self.assertAlmostEqual(raw.readTime(NREADS - 1),
                               raw.metadata["DARKTIME"], places=6)

    def testNegativeIndicesCountFromTheEnd(self):
        raw = _makeNirRaw()
        self.assertAlmostEqual(raw.readTime(-1), raw.readTime(NREADS - 1))
        self.assertAlmostEqual(raw.readTime(-2), raw.readTime(NREADS - 2))

    def testOutOfRangeIndexRaises(self):
        with self.assertRaises(IndexError):
            _makeNirRaw().readTime(NREADS)

    def testAcceptsAnArrayOfIndices(self):
        # The engine evaluates whole ramps at once; a scalar-only API would
        # force a Python loop over every read of a 4096^2 cube.
        raw = _makeNirRaw()
        got = raw.readTimes()
        self.assertEqual(got.shape, (NREADS,))
        np.testing.assert_allclose(
            got, [raw.readTime(k) for k in range(NREADS)], rtol=1e-12)


class ReadMjdTestCase(lsst.utils.tests.TestCase):
    def testOffsetFromRampStart(self):
        raw = _makeNirRaw()
        for k in (0, 5, NREADS - 1):
            with self.subTest(k=k):
                self.assertAlmostEqual(
                    raw.readMjd(k), MJD_STR + raw.readTime(k)/86400.0, places=12)

    def testSpansTheRampInAbsoluteTime(self):
        raw = _makeNirRaw()
        elapsed = (raw.readMjd(-1) - raw.metadata["MJD-STR"])*86400.0
        self.assertAlmostEqual(elapsed, FRAME_TIME*NREADS, places=6)

    def testMissingStartTimeIsALoudError(self):
        with self.assertRaises(RuntimeError):
            _makeNirRaw(**{"MJD-STR": None}).readMjd(0)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
