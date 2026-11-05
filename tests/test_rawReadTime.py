"""Per-read timing for H4 ramps.

The raw files carry no per-read timestamp: the per-read extension headers hold
only ``W_H4RAMP`` / ``W_H4GRUP`` / ``W_H4READ``. Read times are reconstructed
from the start of read 0 (``MJD-STR`` in dark headers) and the ASIC frame,
which is longer than ``W_H4FRMT`` in headers written before visit 152749. The
array is scanned along image x once per frame, so each column has its own
phase within a read.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.daf.base import PropertyList
from lsst.obs.pfs.raw import (PfsRaw, TRUE_FRAME_HEADER_VISIT, FRAME_OVERHEAD,
                              DEFAULT_FRAME_OVERHEAD, trueFrameTime)

#: Header values of an IRP1 dark, visit 140881 (day_obs 20260404).
HEADER_FRAME_IRP1 = 10.85705
TRUE_FRAME_IRP1 = 10.94168
NREADS = 29
MJD_STR = 61134.7922568
VISIT = 140881

#: IRP4 header values before and from visit 152749.
HEADER_FRAME_IRP4 = 6.92393
TRUE_FRAME_IRP4 = 7.00762
CORRECTED_HEADER_FRAME_IRP4 = 7.00758

WIDTH = 4096


def _makeNirRaw(**overrides):
    """A PfsRaw carrying only the header cards the timing methods read."""
    metadata = {
        "W_ARM": 3,
        "W_VISIT": VISIT,
        "W_H4IRPN": 1,
        "W_H4NRED": NREADS,
        "W_H4FRMT": HEADER_FRAME_IRP1,
        "MJD-STR": MJD_STR,
        "DARKTIME": HEADER_FRAME_IRP1*NREADS,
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


def _makeIrp4Raw(visit, frame=HEADER_FRAME_IRP4, **overrides):
    return _makeNirRaw(**{"W_VISIT": visit, "W_H4IRPN": 4, "W_H4FRMT": frame}, **overrides)


class HeaderFrameTimeTestCase(lsst.utils.tests.TestCase):
    def testReturnsHeaderCard(self):
        self.assertEqual(_makeNirRaw().headerFrameTime, HEADER_FRAME_IRP1)

    def testMissingCardIsALoudError(self):
        # A silent 0.0 or None would collapse every read onto the same time
        # and produce a plausible-looking but meaningless fit.
        with self.assertRaises(RuntimeError):
            _makeNirRaw(**{"W_H4FRMT": None}).headerFrameTime

    def testNonPhysicalCadenceIsALoudError(self):
        for bad in (0.0, -1.0):
            with self.subTest(bad=bad):
                with self.assertRaises(RuntimeError):
                    _makeNirRaw(**{"W_H4FRMT": bad}).headerFrameTime

    def testCcdHasNoFrameTime(self):
        with self.assertRaises(RuntimeError):
            _makeNirRaw(**{"W_ARM": 1, "W_H4FRMT": None}).headerFrameTime


class FrameTimeTestCase(lsst.utils.tests.TestCase):
    def testMeasuredFrameBeforeTheHeaderFix(self):
        cases = [(_makeNirRaw(), TRUE_FRAME_IRP1),
                 (_makeIrp4Raw(TRUE_FRAME_HEADER_VISIT - 1), TRUE_FRAME_IRP4)]
        for raw, expected in cases:
            with self.subTest(irp=raw.irpN):
                self.assertAlmostEqual(raw.frameTime, expected, places=9)

    def testHeaderIsTheFrameFromTheFix(self):
        for visit in (TRUE_FRAME_HEADER_VISIT, TRUE_FRAME_HEADER_VISIT + 500):
            with self.subTest(visit=visit):
                raw = _makeIrp4Raw(visit, frame=CORRECTED_HEADER_FRAME_IRP4)
                self.assertEqual(raw.frameTime, CORRECTED_HEADER_FRAME_IRP4)

    def testOverheadTableMatchesTheMeasuredFrames(self):
        self.assertAlmostEqual(HEADER_FRAME_IRP1 + FRAME_OVERHEAD[1], TRUE_FRAME_IRP1, places=9)
        self.assertAlmostEqual(HEADER_FRAME_IRP4 + FRAME_OVERHEAD[4], TRUE_FRAME_IRP4, places=9)

    def testOtherIrpRatioGetsTheDefaultOverhead(self):
        raw = _makeNirRaw(**{"W_H4IRPN": 2, "W_H4FRMT": 8.5})
        self.assertAlmostEqual(raw.frameTime, 8.5 + DEFAULT_FRAME_OVERHEAD, places=12)

    def testHeaderFrameTimeIsUnchanged(self):
        raw = _makeNirRaw()
        raw.frameTime
        self.assertEqual(raw.headerFrameTime, HEADER_FRAME_IRP1)

    def testMissingVisitIsALoudError(self):
        # Without the visit there is no telling whether the header is the
        # true frame or 0.084 s short.
        with self.assertRaises(RuntimeError):
            _makeNirRaw(**{"W_VISIT": None}).frameTime

    def testDarkTimeIsNotUsed(self):
        # DARKTIME often exceeds W_H4NRED x W_H4FRMT by several frames.
        raw = _makeNirRaw(**{"DARKTIME": HEADER_FRAME_IRP1*(NREADS + 5)})
        self.assertAlmostEqual(raw.frameTime, TRUE_FRAME_IRP1, places=9)
        self.assertAlmostEqual(raw.readTime(-1), (NREADS - 1)*TRUE_FRAME_IRP1, places=9)


class TrueFrameTimeTestCase(lsst.utils.tests.TestCase):
    """The true frame from a header alone, e.g. a ``postISRCCD``'s, which keeps the raw's cards."""

    def testHeaderGivesTheRawsFrame(self):
        raws = [_makeNirRaw(), _makeIrp4Raw(TRUE_FRAME_HEADER_VISIT - 1),
                _makeIrp4Raw(TRUE_FRAME_HEADER_VISIT, frame=CORRECTED_HEADER_FRAME_IRP4)]
        for raw in raws:
            with self.subTest(visit=raw.metadata["W_VISIT"], irp=raw.irpN):
                metadata = PropertyList()
                for key, value in raw.metadata.items():
                    metadata.set(key, value)
                self.assertEqual(trueFrameTime(metadata), raw.frameTime)
                self.assertEqual(trueFrameTime(dict(raw.metadata)), raw.frameTime)

    def testMissingCardsAreLoudErrors(self):
        for card in ("W_H4FRMT", "W_VISIT", "W_H4IRPN"):
            with self.subTest(card=card):
                metadata = dict(_makeIrp4Raw(TRUE_FRAME_HEADER_VISIT - 1).metadata)
                del metadata[card]
                with self.assertRaises(RuntimeError):
                    trueFrameTime(metadata)


class ReadTimeTestCase(lsst.utils.tests.TestCase):
    def testReadZeroSamplesColumnZeroAtItsStart(self):
        self.assertEqual(_makeNirRaw().readTime(0), 0.0)

    def testReadsAreOneTrueFrameApart(self):
        raw = _makeNirRaw()
        times = np.array([raw.readTime(k) for k in range(NREADS)])
        np.testing.assert_allclose(times, np.arange(NREADS)*TRUE_FRAME_IRP1, rtol=0, atol=1e-9)

    def testColumnPhase(self):
        # The scan runs along image x: column x of read k is sampled x/4096
        # of a frame after column 0.
        raw = _makeNirRaw()
        for k, x in [(0, 0), (0, 2048), (3, 1024), (NREADS - 1, 4095)]:
            with self.subTest(k=k, x=x):
                self.assertAlmostEqual(raw.readTime(k, x), (k + x/WIDTH)*TRUE_FRAME_IRP1, places=9)

    def testIntervalBetweenReadsIsTheSameInEveryColumn(self):
        raw = _makeNirRaw()
        columns = np.array([0, 1000, 4095])
        np.testing.assert_allclose(raw.readTime(7, columns) - raw.readTime(2, columns),
                                   5*TRUE_FRAME_IRP1, rtol=1e-12)

    def testColumnOutsideTheImageRaises(self):
        raw = _makeNirRaw()
        for x in (-1, WIDTH, [0, WIDTH]):
            with self.subTest(x=x):
                with self.assertRaises(ValueError):
                    raw.readTime(0, x)

    def testNegativeIndicesCountFromTheEnd(self):
        raw = _makeNirRaw()
        self.assertEqual(raw.readTime(-1), raw.readTime(NREADS - 1))
        self.assertEqual(raw.readTime(-2, 100), raw.readTime(NREADS - 2, 100))

    def testOutOfRangeIndexRaises(self):
        with self.assertRaises(IndexError):
            _makeNirRaw().readTime(NREADS)

    def testWholeRamp(self):
        raw = _makeNirRaw()
        got = raw.readTimes()
        self.assertEqual(got.shape, (NREADS,))
        np.testing.assert_array_equal(got, [raw.readTime(k) for k in range(NREADS)])

    def testWholeRampPerColumn(self):
        raw = _makeNirRaw()
        columns = np.arange(0, WIDTH, 512)
        got = raw.readTimes(columns)
        self.assertEqual(got.shape, (NREADS, len(columns)))
        for k in (0, 10, NREADS - 1):
            np.testing.assert_array_equal(got[k], raw.readTime(k, columns))


class ReadMjdTestCase(lsst.utils.tests.TestCase):
    def testOffsetFromReadZeroStart(self):
        raw = _makeNirRaw()
        for k, x in [(0, 0), (5, 300), (NREADS - 1, 4095)]:
            with self.subTest(k=k, x=x):
                self.assertAlmostEqual(raw.readMjd(k, x), MJD_STR + raw.readTime(k, x)/86400.0,
                                       places=12)

    def testReadZeroStartIsMjdStr(self):
        self.assertEqual(_makeNirRaw().readMjd(0), MJD_STR)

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
