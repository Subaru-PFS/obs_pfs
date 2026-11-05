"""The visits a detector's history must leave out, and the events it must mark.

The table covers failed acquisitions, cooling transients, warm-ups, light
leaks and the n2 flood, per camera. A history built for the engine leaves
skipped visits out, starts again from zero after a warm-up, and treats every
leak as an unrecorded dose.
"""
import unittest

import lsst.utils.tests

from lsst.obs.pfs.persistence import exclusions
from lsst.obs.pfs.persistence.state import SECONDS_PER_DAY


class SkipTestCase(lsst.utils.tests.TestCase):
    def testFailedAcquisitionsOnEveryCamera(self):
        for spectrograph in (1, 2, 3, 4):
            for visit in (151231, 151242, 152145, 152146):
                with self.subTest(spectrograph=spectrograph, visit=visit):
                    self.assertTrue(exclusions.skip(spectrograph, visit))

    def testShortAndNoLampTests(self):
        for visit in (152534, 152592, 152674, 152757, 152221, 152222):
            with self.subTest(visit=visit):
                self.assertTrue(exclusions.skip(1, visit))

    def testCoolingTransientsArePerCamera(self):
        self.assertTrue(exclusions.skip(3, 152315))
        self.assertFalse(exclusions.skip(1, 152314))
        self.assertTrue(exclusions.skip(1, 152313))
        self.assertTrue(exclusions.skip(1, 152225))
        self.assertFalse(exclusions.skip(2, 152225))

    def testN2Flood(self):
        self.assertTrue(exclusions.skip(2, 151243))
        self.assertTrue(exclusions.skip(2, 151286))
        self.assertFalse(exclusions.skip(2, 151287))
        self.assertFalse(exclusions.skip(1, 151250))

    def testOrdinaryVisitIsKept(self):
        for spectrograph in (1, 2, 3, 4):
            self.assertFalse(exclusions.skip(spectrograph, 152800))


class WarmTestCase(lsst.utils.tests.TestCase):
    def testWarmRanges(self):
        self.assertTrue(exclusions.warm(1, 152222))
        self.assertFalse(exclusions.warm(2, 152213))
        self.assertTrue(exclusions.warm(3, 152300))
        self.assertFalse(exclusions.warm(4, 152311))

    def testWarmUpEndsAreTheFirstSettledVisits(self):
        expected = {1: [152226, 152314], 2: [152216, 152314], 3: [152218, 152316], 4: [152216, 152314]}
        for spectrograph, visits in expected.items():
            with self.subTest(spectrograph=spectrograph):
                self.assertEqual(exclusions.warmUpEnds(spectrograph), visits)


class LeakTestCase(lsst.utils.tests.TestCase):
    def testLeakedVisits(self):
        for visit in (152152, 152162, 152169, 152183, 152190, 152284, 152287, 141070, 141130):
            with self.subTest(visit=visit):
                self.assertTrue(exclusions.leaked(visit))
        for visit in (152170, 152191, 141069, 141131, 152800):
            with self.subTest(visit=visit):
                self.assertFalse(exclusions.leaked(visit))

    def testLeakSuspectPeriodIsHalfOpen(self):
        start = 5298559200.0/SECONDS_PER_DAY
        end = 5298871773.0/SECONDS_PER_DAY
        self.assertTrue(exclusions.leakSuspect(start))
        self.assertTrue(exclusions.leakSuspect(0.5*(start + end)))
        self.assertFalse(exclusions.leakSuspect(end))
        self.assertFalse(exclusions.leakSuspect(start - 1.0e-6))


class UnreadTestCase(lsst.utils.tests.TestCase):
    def testAsicFaultVisitsAreUnread(self):
        for visit in (152673, 152678, 152683):
            self.assertTrue(exclusions.unread(4, visit))
        self.assertFalse(exclusions.unread(4, 152684))
        self.assertFalse(exclusions.unread(1, 152673))


class MaskAcceptedTestCase(lsst.utils.tests.TestCase):
    def testAcceptedDoses(self):
        self.assertTrue(exclusions.maskAccepted(3, 152587))
        self.assertTrue(exclusions.maskAccepted(4, 152587))
        self.assertFalse(exclusions.maskAccepted(1, 152587))
        self.assertFalse(exclusions.maskAccepted(4, 152588))


class HistoryResetTestCase(lsst.utils.tests.TestCase):
    def testN2WarmUpClearedItsHistory(self):
        self.assertEqual(exclusions.historyReset(2), 5297404741.44/SECONDS_PER_DAY)

    def testOtherCamerasHaveNone(self):
        for spectrograph in (1, 3, 4):
            self.assertIsNone(exclusions.historyReset(spectrograph))


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
