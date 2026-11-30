"""The lower-bound dose of a saturated pixel, from the raw reads before it saturated.

Read k samples image column x at ``(k + x/W)*frame`` after read 0 starts. A
pixel's charge at read k is that read less read 0, linearised; its rate comes
from two reads still within the linearity calib's range and after the light
started, and the bound is that rate over the light's seconds in the ramp,
never less than the charge at the top of the range.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.saturation import SaturationReads, lowerBound, measureSaturation, readLadder

DAY = 86400.0
FRAME = 10.0
WIDTH = 100
N_READ = 86
READ0 = 60000.0


def _reads(rate, top, x=0, on=15.0, nRead=N_READ, reads=None, width=WIDTH):
    """One pixel lit at ``rate`` e-/s from ``on`` s after read 0, saturating at ``top`` e-."""
    reads = readLadder(nRead) if reads is None else reads
    times = (np.asarray(reads) + x/width)*FRAME
    zero = np.clip(x/width*FRAME - on, 0.0, None)*rate
    charge = np.clip(times - on, 0.0, None)*rate - zero
    unsaturated = np.cumprod(charge <= top).astype(bool)
    return SaturationReads(y=np.array([3]), x=np.array([x]), reads=np.asarray(reads),
                           charge=np.asarray(charge, dtype=np.float32)[:, None],
                           unsaturated=unsaturated[:, None], top=np.array([top], dtype=np.float32),
                           nRead=nRead, width=width)


class ReadLadderTestCase(lsst.utils.tests.TestCase):
    def testDoublesToTheLastRead(self):
        self.assertEqual(readLadder(86), (1, 2, 4, 8, 16, 32, 64, 85))
        self.assertEqual(readLadder(10), (1, 2, 4, 8, 9))
        self.assertEqual(readLadder(9), (1, 2, 4, 8))
        self.assertEqual(readLadder(3), (1, 2))
        self.assertEqual(readLadder(2), (1,))

    def testNeedsTwoReads(self):
        with self.assertRaises(ValueError):
            readLadder(1)


class MeasureSaturationTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.shape = (6, 8)
        self.saturated = np.zeros(self.shape, dtype=bool)
        self.saturated[2, 5] = self.saturated[4, 1] = True
        self.fitMax = np.full(self.shape, 1000.0, dtype=np.float32)
        self.fitMax[4, 1] = 600.0
        self.slope = np.full(self.shape, 5.0)
        self.slope[2, 5] = 100.0
        self.slope[4, 1] = 250.0

    def read(self, k):
        # Raw reads carry a pedestal; (4, 1) dips back under its range at the last read.
        frame = 7000.0 + self.slope*k
        if k == 9:
            frame[4, 1] = 7000.0 + 500.0
        return frame

    def measure(self, **kwargs):
        return measureSaturation(self.read, self.saturated, self.fitMax, lambda adu: 1.1*adu, gain=2.0,
                                 nRead=10, **kwargs)

    def testListsTheSaturatedPixelsInRowOrder(self):
        reads = self.measure()
        self.assertIsInstance(reads, SaturationReads)
        self.assertEqual(reads.y.tolist(), [2, 4])
        self.assertEqual(reads.x.tolist(), [5, 1])
        self.assertEqual(reads.reads.tolist(), [1, 2, 4, 8, 9])
        self.assertEqual((reads.nRead, reads.width), (10, 8))

    def testChargeIsTheReadLessReadZeroLinearisedTimesTheGain(self):
        reads = self.measure()
        self.assertEqual(reads.charge.shape, (5, 2))
        self.assertEqual(reads.charge.dtype, np.float32)
        self.assertFloatsAlmostEqual(reads.charge[:, 0], 2.0*1.1*100.0*np.array([1, 2, 4, 8, 9]), rtol=1e-6)

    def testAPixelStaysSaturatedOnceAReadIsAboveItsRange(self):
        reads = self.measure()
        self.assertEqual(reads.unsaturated[:, 0].tolist(), [True, True, True, True, True])
        # 250 ADU a read against a top of 600: above it from read 4, and read 9's dip does not count.
        self.assertEqual(reads.unsaturated[:, 1].tolist(), [True, True, False, False, False])

    def testTheTopIsTheRangesTopLinearised(self):
        reads = self.measure()
        self.assertFloatsAlmostEqual(reads.top, np.array([2.0*1.1*1000.0, 2.0*1.1*600.0]), rtol=1e-6)

    def testNoSaturatedPixelsIsAnEmptyTable(self):
        reads = measureSaturation(self.read, np.zeros(self.shape, dtype=bool), self.fitMax,
                                  lambda adu: adu, gain=2.0, nRead=10)
        self.assertEqual(len(reads.y), 0)
        self.assertEqual(reads.charge.shape, (5, 0))


class LowerBoundTestCase(lsst.utils.tests.TestCase):
    def bound(self, reads, on=15.0, duration=1.0e4):
        return lowerBound(reads, READ0, FRAME, READ0 + on/DAY, duration)

    def testTheRateOverTheLightInTheRamp(self):
        # 100 e-/s, above 40 ke- from 415 s: reads to 32 are within range. The ramp's last
        # read is 850 s after read 0, the light starts 15 s after it.
        bound = self.bound(_reads(100.0, 4.0e4))
        self.assertEqual(bound.shape, (1,))
        self.assertFloatsAlmostEqual(bound, np.array([100.0*(850.0 - 15.0)]), rtol=1e-6)

    def testTwoReadsAfterTheLightStartsNeedNoOnset(self):
        reads = _reads(100.0, 4.0e4)
        late = lowerBound(reads, READ0, FRAME, READ0 + 19.0/DAY, 1.0e4)
        # The rate is unchanged; only the light's seconds in the ramp follow the window.
        self.assertFloatsAlmostEqual(late, np.array([100.0*(850.0 - 19.0)]), rtol=1e-6)

    def testNeverLessThanTheTopOfTheRange(self):
        # Flagged by a read the ladder does not hold: rate x light falls short of the top.
        reads = _reads(100.0, 8.4e4)
        self.assertLess(100.0*(850.0 - 15.0), 8.4e4)
        self.assertFloatsAlmostEqual(self.bound(reads), np.array([8.4e4]), rtol=1e-6)

    def testAPixelAboveItsRangeFromTheFirstLitReadGetsTheTop(self):
        # 5000 e-/s: read 1 holds nothing (light from 15 s), read 2 is already above 20 ke-.
        reads = _reads(5000.0, 2.0e4)
        self.assertEqual(reads.unsaturated[:, 0].tolist(), [True] + [False]*7)
        self.assertFloatsAlmostEqual(self.bound(reads), np.array([2.0e4]), rtol=1e-6)

    def testNoReadWithinRangeGetsTheTop(self):
        reads = _reads(100.0, 4.0e4)
        reads = SaturationReads(reads.y, reads.x, reads.reads, reads.charge,
                                np.zeros_like(reads.unsaturated), reads.top, reads.nRead, reads.width)
        self.assertFloatsAlmostEqual(self.bound(reads), np.array([4.0e4]), rtol=1e-6)

    def testOneLitReadWithinRangeUsesTheLightBeforeIt(self):
        # 1500 e-/s: read 2 (20 s, 5 s of light) holds 7500 e-, read 4 is above 20 ke-.
        reads = _reads(1500.0, 2.0e4)
        self.assertEqual(reads.unsaturated[:, 0].tolist(), [True, True] + [False]*6)
        self.assertFloatsAlmostEqual(self.bound(reads), np.array([1500.0*(850.0 - 15.0)]), rtol=1e-6)

    def testTheLightEndsBeforeTheRamp(self):
        bound = self.bound(_reads(100.0, 4.0e4), duration=300.0)
        self.assertFloatsAlmostEqual(bound, np.array([4.0e4]), rtol=1e-6)      # 30 ke- of light: the top
        bound = self.bound(_reads(100.0, 2.0e4), duration=300.0)
        self.assertFloatsAlmostEqual(bound, np.array([100.0*300.0]), rtol=1e-6)

    def testLightBeforeReadZeroIsNotInTheRamp(self):
        # The light starts 30 s before read 0: the ramp holds it from read 0's sample on.
        reads = _reads(100.0, 4.0e4, on=-30.0)
        bound = lowerBound(reads, READ0, FRAME, READ0 - 30.0/DAY, 1.0e4)
        self.assertFloatsAlmostEqual(bound, np.array([100.0*850.0]), rtol=1e-6)

    def testAColumnIsSampledLaterInEachRead(self):
        # Column 50 of 100 is sampled half a frame after column 0, in read 0 and in the last read.
        reads = _reads(100.0, 4.0e4, x=50, on=3.0)
        bound = lowerBound(reads, READ0, FRAME, READ0 + 3.0/DAY, 1.0e4)
        self.assertFloatsAlmostEqual(bound, np.array([100.0*850.0]), rtol=1e-6)
        reads = _reads(100.0, 4.0e4, x=50, on=15.0)
        self.assertFloatsAlmostEqual(self.bound(reads), np.array([100.0*(855.0 - 15.0)]), rtol=1e-6)

    def testNoPixels(self):
        empty = SaturationReads(y=np.zeros(0, dtype=int), x=np.zeros(0, dtype=int), reads=np.array([1, 2]),
                                charge=np.zeros((2, 0), dtype=np.float32),
                                unsaturated=np.zeros((2, 0), dtype=bool), top=np.zeros(0, dtype=np.float32),
                                nRead=3, width=WIDTH)
        self.assertEqual(self.bound(empty).shape, (0,))


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
