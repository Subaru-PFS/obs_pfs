"""Helpers in ``bin.src/fitPersistence.py`` that decide what time a sample is at.

A ``rawISRCube`` holds one plane *fewer* than the ramp has reads, because
``makeUTRcumulative`` anchors it: plane ``i`` is ``read[r0+i+1] - read[r0]``.
The resulting off-by-one-frame in the decay clock is the dangerous kind of
error -- it shifts every sample by the same 10.9 s, which a fit absorbs into
the amplitudes and reports as a good solution rather than rejecting.
"""
import unittest

import numpy as np

import lsst.utils.tests

from testUtils import loadScript

script = loadScript("fitPersistence")

FRAME_TIME = 10.857


class ParseVisitsTestCase(lsst.utils.tests.TestCase):
    def testRangeIsInclusive(self):
        self.assertEqual(script.parseVisits("140881..140885"),
                         [140881, 140882, 140883, 140884, 140885])

    def testCommaSeparated(self):
        self.assertEqual(script.parseVisits("10,12,11"), [10, 11, 12])

    def testMixedAndDeduplicated(self):
        self.assertEqual(script.parseVisits("5..7,6,9"), [5, 6, 7, 9])

    def testHandlesWhitespaceAndTrailingCommas(self):
        self.assertEqual(script.parseVisits(" 3 , 4 , "), [3, 4])


class PlaneTimeTestCase(lsst.utils.tests.TestCase):
    def testFirstPlaneEndsAtTheSecondRead(self):
        # Plane 0 is read[1] - read[0]; read[1] completes at 2*frameTime.
        times = script.planeTimes(28, FRAME_TIME, 0)
        self.assertAlmostEqual(times[0], 2.0*FRAME_TIME)

    def testLastPlaneEndsWithTheRamp(self):
        # A 29-read ramp yields 28 planes and ends at 29*frameTime, which is
        # the DARKTIME the header reports.
        times = script.planeTimes(28, FRAME_TIME, 0)
        self.assertAlmostEqual(times[-1], 29.0*FRAME_TIME)

    def testPlanesAreOneFrameApart(self):
        times = script.planeTimes(28, FRAME_TIME, 0)
        np.testing.assert_allclose(np.diff(times), FRAME_TIME, rtol=1e-12)

    def testAnchorShiftsTheClock(self):
        # A ramp anchored at read 1 starts one frame later in absolute time.
        base = script.planeTimes(10, FRAME_TIME, 0)
        shifted = script.planeTimes(10, FRAME_TIME, 1)
        np.testing.assert_allclose(shifted - base, FRAME_TIME, rtol=1e-12)

    def testDifferencesAreAnchorIndependent(self):
        # Interval widths drive the fit, and they must not depend on r0.
        base = np.diff(script.planeTimes(10, FRAME_TIME, 0))
        shifted = np.diff(script.planeTimes(10, FRAME_TIME, 4))
        np.testing.assert_allclose(base, shifted, rtol=1e-12)

    def testSpanMatchesTheAccumulatedTime(self):
        # The last plane accumulates over nPlanes frames: read[nPlanes] minus
        # read[0].
        self.assertAlmostEqual(script.planeSpan(28, FRAME_TIME), 28.0*FRAME_TIME)


class SampleIndicesTestCase(lsst.utils.tests.TestCase):
    def testAlwaysSpansTheRamp(self):
        for count in (2, 3, 5, 9):
            with self.subTest(count=count):
                indices = script.sampleIndices(28, count)
                self.assertEqual(indices[0], 0)
                self.assertEqual(indices[-1], 27)

    def testHonoursTheRequestedCount(self):
        self.assertEqual(len(script.sampleIndices(28, 3)), 3)
        self.assertEqual(len(script.sampleIndices(28, 5)), 5)

    def testIsStrictlyIncreasing(self):
        indices = script.sampleIndices(28, 5)
        self.assertTrue(np.all(np.diff(indices) > 0))

    def testNeverExceedsTheAvailablePlanes(self):
        indices = script.sampleIndices(3, 10)
        self.assertEqual(list(indices), [0, 1, 2])

    def testAtLeastTwoSoThereIsAnInterval(self):
        self.assertEqual(len(script.sampleIndices(28, 1)), 2)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
