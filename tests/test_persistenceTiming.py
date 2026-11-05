"""When a ramp ran on its camera's clock.

The H4 ASIC clocks frames continuously, so every ramp's read 0 starts at
``t0 + k*frame`` for an integer ``k``, whatever its type. A dark's ``MJD-STR`` is
its read-0 start, so a night's darks fix the grid (and refine the frame).

Science, arc and most flat headers carry instead one stamp shared by all four
cameras, a fixed time after the last camera's ramp started; every camera's read
0 is its latest grid point at or before the stamp less that time.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.state import SECONDS_PER_DAY
from lsst.obs.pfs.persistence.historyFile import HistoryVisit
from lsst.obs.pfs.persistence.timing import FrameGrid, HeaderTiming

T0 = 61345.0711234
FRAME = 7.007633


def _darks(counts, frame=FRAME, jitter=0.0, seed=1):
    rng = np.random.RandomState(seed)
    return [T0 + (k*frame + rng.normal(0.0, jitter) if jitter else k*frame)/SECONDS_PER_DAY for k in counts]


#: Dark-to-dark: 131 reads, the reset frame and 1-3 idle frames; and a long gap.
COUNTS = np.cumsum([0, 133, 134, 133, 135, 133, 2000, 133, 134, 4000, 133])


class FrameGridTestCase(lsst.utils.tests.TestCase):
    def testFloorAndPhase(self):
        grid = FrameGrid(T0, FRAME)
        mjd = T0 + (10.25*FRAME)/SECONDS_PER_DAY
        self.assertAlmostEqual((grid.floor(mjd) - T0)*SECONDS_PER_DAY, 10*FRAME, places=5)
        self.assertAlmostEqual(grid.phase(mjd), 0.25, places=6)
        self.assertAlmostEqual(grid.phase(T0 - 0.25*FRAME/SECONDS_PER_DAY), 0.75, places=6)

    def testAGridPointIsItsOwnFloor(self):
        grid = FrameGrid(T0, FRAME)
        point = T0 + 7*FRAME/SECONDS_PER_DAY
        self.assertAlmostEqual((grid.floor(point) - point)*SECONDS_PER_DAY, 0.0, places=5)

    def testOffsetFromTheNearestPoint(self):
        grid = FrameGrid(T0, FRAME)
        self.assertAlmostEqual(grid.offset(T0 + (3*FRAME + 0.4)/SECONDS_PER_DAY), 0.4, places=5)
        self.assertAlmostEqual(grid.offset(T0 + (3*FRAME - 0.4)/SECONDS_PER_DAY), -0.4, places=5)

    def testFitRecoversTheGridAndTheFrame(self):
        # Start from the header's frame, 5e-5 s short: over ~7000 frames that is 0.35 s.
        # With 0.03 s jitter on 11 darks the fitted frame is good to a few 1e-6 s.
        grid = FrameGrid.fit(_darks(COUNTS, jitter=0.03), frame=7.00758)
        self.assertAlmostEqual(grid.frame, FRAME, delta=1e-5)
        for mjd in _darks(COUNTS):
            self.assertLess(abs(grid.offset(mjd)), 0.03)

    def testFitRefusesDarksOffTheGrid(self):
        darks = _darks(COUNTS)
        darks[4] += 1.5/SECONDS_PER_DAY
        with self.assertRaises(ValueError):
            FrameGrid.fit(darks, frame=FRAME)

    def testFitNeedsTwoDarks(self):
        with self.assertRaises(ValueError):
            FrameGrid.fit(_darks([0]), frame=FRAME)


DAY_OBS = 20261101
#: Each camera's grid phase, s, and frame.
PHASES = {1: 0.0, 2: 4.5, 3: 5.5, 4: 2.6}
FRAMES = {1: 7.007588, 2: 7.007625, 3: 7.007637, 4: 7.007633}
STAMP = 10.76               # s from the last camera's read 0 to the shared stamp
FLOOR = 10.3                # s subtracted from the stamp before taking the floor
DELAYS = {"object": 0.34, "comparison": 0.18, "flat": 2.88}


def _gridPoint(spectrograph, k):
    return T0 + (PHASES[spectrograph] + k*FRAMES[spectrograph])/SECONDS_PER_DAY


def _row(visit, role, obsType, start, lampTime=0.0, dayObs=DAY_OBS):
    return HistoryVisit(visit=visit, dayObs=dayObs, obsType=obsType, lamps="", lampKey="", start=start,
                        end=start, exptime=lampTime, lampTime=lampTime, readOnN=True, role=role,
                        collection="run" if role == "measured" else None, template=None, scale=None, note="")


class _Night:
    """Four cameras' headers: darks on each grid, then shared-stamp and own-stamp ramps."""

    def __init__(self):
        self.headers = {}
        self.rows = []
        self.truth = {}
        for i, k in enumerate((0, 133, 266, 400, 2000, 2133)):
            visit = 152760 + i                  # after the W_H4FRMT fix: the header is the frame
            for s in PHASES:
                self.add(visit, s, "dark", _gridPoint(s, k))
            self.rows.append(_row(visit, "dark", "dark", _gridPoint(1, k)))
        # A science ramp started by one command: each camera at its next grid point.
        command = _gridPoint(1, 500) + 1.2/SECONDS_PER_DAY
        self.addShared(152800, "object", "measured", command, lampTime=900.0)
        # A flat on whose camera 2 the header is its own read-0 start (the others stamped).
        command = _gridPoint(1, 700) + 3.0/SECONDS_PER_DAY
        self.addShared(152801, "flat", "measured", command, lampTime=30.0, own=(2,))
        # An arc the next day, a night with no darks of its own: the grid runs on.
        command = _gridPoint(1, 13000) + 4.1/SECONDS_PER_DAY
        self.addShared(152950, "comparison", "measured", command, lampTime=45.0, dayObs=DAY_OBS + 1)

    def add(self, visit, spectrograph, kind, mjdStr):
        self.headers[(visit, spectrograph)] = {"MJD-STR": mjdStr, "DATA-TYP": kind.upper(),
                                               "W_VISIT": visit, "W_H4FRMT": FRAMES[spectrograph],
                                               "W_H4IRPN": 4}

    def addShared(self, visit, kind, role, command, lampTime, own=(), dayObs=DAY_OBS):
        read0 = {}
        for s in PHASES:
            k = np.ceil((command - _gridPoint(s, 0))*SECONDS_PER_DAY/FRAMES[s])
            read0[s] = _gridPoint(s, k)
        stamp = max(read0.values()) + STAMP/SECONDS_PER_DAY
        for s in PHASES:
            self.add(visit, s, kind, read0[s] if s in own else stamp)
            self.truth[(visit, s)] = read0[s]
        self.rows.append(_row(visit, role, kind, stamp, lampTime, dayObs=dayObs))
        self.stamp = stamp

    def __call__(self, visit, spectrograph):
        return self.headers.get((visit, spectrograph))


class HeaderTimingTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.night = _Night()

    def timing(self, spectrograph, **kwargs):
        return HeaderTiming(self.night.rows, spectrograph, self.night, stampAfterReadZero=FLOOR,
                            lightDelays=DELAYS, **kwargs)

    def row(self, visit):
        return next(r for r in self.night.rows if r.visit == visit)

    def testDarksAreTheirOwnReadZero(self):
        row = self.row(152763)
        for s in PHASES:
            self.assertEqual(self.timing(s).readZero(row), self.night.headers[(152763, s)]["MJD-STR"])

    def testSharedStampGivesEveryCamerasReadZero(self):
        for visit in (152800, 152801, 152950):
            for s in PHASES:
                with self.subTest(visit=visit, spectrograph=s):
                    got = self.timing(s).readZero(self.row(visit))
                    error = (got - self.night.truth[(visit, s)])*SECONDS_PER_DAY
                    self.assertAlmostEqual(error, 0.0, places=4)

    def testOwnStampAmongSharedOnes(self):
        # Camera 2's flat header is its own read 0; the others share a stamp.
        timing = self.timing(2)
        self.assertEqual(timing.readZero(self.row(152801)), self.night.headers[(152801, 2)]["MJD-STR"])

    def testIlluminationFollowsTheStampByTheTypesDelay(self):
        for visit, kind in ((152800, "object"), (152801, "flat")):
            row = self.row(visit)
            start, duration = self.timing(1).illumination(row)
            self.assertAlmostEqual((start - self.night.headers[(visit, 1)]["MJD-STR"])*SECONDS_PER_DAY,
                                   DELAYS[kind], places=4)
            self.assertEqual(duration, row.lampTime)

    def testIlluminationNeverPrecedesReadZero(self):
        timing = self.timing(2)
        row = self.row(152801)
        start, _ = timing.illumination(row)
        self.assertGreaterEqual(start, timing.readZero(row))

    def testAmbiguousVisitsAreListed(self):
        # With the floor offset equal to the stamp's distance from the last camera's read 0,
        # that read 0 sits on the boundary: the visit is listed. At FLOOR every camera is clear.
        flagged = []
        for s in PHASES:
            timing = HeaderTiming(self.night.rows, s, self.night, stampAfterReadZero=STAMP,
                                  lightDelays=DELAYS)
            timing.readZero(self.row(152800))
            flagged += timing.ambiguous
        self.assertIn(152800, flagged)
        for s in PHASES:
            timing = self.timing(s)
            timing.readZero(self.row(152800))
            self.assertEqual(timing.ambiguous, [])

    def testANightWithoutDarksTakesTheGridFromItsNeighbours(self):
        timing = self.timing(3)
        self.assertEqual(timing.grid(DAY_OBS + 1), timing.grid(DAY_OBS))

    def testAHistoryWithoutDarksIsAnError(self):
        rows = [r for r in self.night.rows if r.obsType != "dark"]
        with self.assertRaises(ValueError):
            HeaderTiming(rows, 1, self.night, stampAfterReadZero=FLOOR, lightDelays=DELAYS).readZero(rows[0])


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
