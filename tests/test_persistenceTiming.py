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
from lsst.obs.pfs.persistence.onset import Onset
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

    def testNearestPoint(self):
        grid = FrameGrid(T0, FRAME)
        for seconds, k in ((3.0, 0), (3.6, 1), (5*FRAME - 0.4, 5), (-0.4, 0)):
            self.assertAlmostEqual((grid.nearest(T0 + seconds/SECONDS_PER_DAY) - T0)*SECONDS_PER_DAY,
                                   k*FRAME, places=4)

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

    def testAShutteredExposureIsLitForItsExposureTime(self):
        # A history gives science no lamp time: the shutter is open for the exposure time.
        row = self.row(152800)
        science = HistoryVisit(**{**row.__dict__, "lampTime": 0.0, "exptime": 900.0})
        _, duration = self.timing(1).illumination(science)
        self.assertEqual(duration, 900.0)
        # A lamp's light lasts its lamp time, whatever the exposure time.
        flat = HistoryVisit(**{**self.row(152801).__dict__, "exptime": 45.0})
        self.assertEqual(self.timing(1).illumination(flat)[1], 30.0)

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


class _Onsets:
    """The onset a fit of each camera's first reads would give: the light, in frames after read 0."""

    def __init__(self, night, spectrograph, shift=0.0, rms=0.04, missing=()):
        self.night = night
        self.spectrograph = spectrograph
        self.shift = shift
        self.rms = rms
        self.missing = missing
        self.asked = []

    def __call__(self, visit):
        self.asked.append(visit.visit)
        if visit.visit in self.missing:
            return None
        light = self.night.headers[(visit.visit, self.spectrograph)]["MJD-STR"] + 0.36/SECONDS_PER_DAY
        truth = self.night.truth[(visit.visit, self.spectrograph)]
        on = (light - truth)*SECONDS_PER_DAY/FRAMES[self.spectrograph] + self.shift
        return Onset(on=on, off=12.0, plateau=20.0, rms=20.0*self.rms, nReads=9)


class FluxReadZeroTestCase(lsst.utils.tests.TestCase):
    """A measured science visit's read 0 is the grid point its first reads' light picks."""

    #: A floor offset short enough that the header rule lands a frame late on every camera.
    SHORT = 2.0

    def setUp(self):
        self.night = _Night()
        self.science = next(r for r in self.night.rows if r.visit == 152800)

    def timing(self, spectrograph, floor=FLOOR, **kwargs):
        onsets = _Onsets(self.night, spectrograph, **kwargs)
        return HeaderTiming(self.night.rows, spectrograph, self.night, stampAfterReadZero=floor,
                            lightDelays=DELAYS, onsets=onsets), onsets

    def error(self, timing, spectrograph, row=None):
        row = self.science if row is None else row
        return (timing.readZero(row) - self.night.truth[(row.visit, spectrograph)])*SECONDS_PER_DAY

    def testTheHeaderRuleAloneCanBeAFrameLate(self):
        for s in PHASES:
            timing = HeaderTiming(self.night.rows, s, self.night, stampAfterReadZero=self.SHORT,
                                  lightDelays=DELAYS)
            self.assertAlmostEqual(self.error(timing, s), FRAMES[s], places=3)
            self.assertEqual(timing.sources[152800]["source"], "header")

    def testTheFluxPutsItRight(self):
        for s in PHASES:
            timing, _ = self.timing(s, floor=self.SHORT)
            self.assertAlmostEqual(self.error(timing, s), 0.0, places=4)
            source = timing.sources[152800]
            self.assertEqual(source["source"], "flux")
            self.assertEqual(source["framesFromHeader"], -1)
            self.assertAlmostEqual(source["offGrid"], 0.36 - DELAYS["object"], places=3)
            # Plain numbers: the record goes into a state's provenance as JSON.
            self.assertEqual([type(source[key]) for key in ("on", "offGrid", "framesFromHeader")],
                             [float, float, int])

    def testTheFluxAgreesWhereTheHeaderRuleIsRight(self):
        for s in PHASES:
            timing, _ = self.timing(s)
            self.assertAlmostEqual(self.error(timing, s), 0.0, places=4)
            self.assertEqual(timing.sources[152800]["source"], "flux")
            self.assertEqual(timing.sources[152800]["framesFromHeader"], 0)

    def testOnlyMeasuredScienceVisitsAreFitted(self):
        timing, onsets = self.timing(1)
        for row in self.night.rows:
            timing.readZero(row)
            timing.readZero(row)
        self.assertEqual(onsets.asked, [152800])
        self.assertEqual(timing.sources[152801]["source"], "header")
        self.assertEqual(timing.sources[152950]["source"], "header")
        self.assertEqual(timing.sources[152763]["source"], "stamp")
        unmeasured = _row(152800, "undosed", "object", self.science.start, lampTime=900.0)
        timing, onsets = self.timing(1)
        timing.readZero(unmeasured)
        self.assertEqual(onsets.asked, [])

    def testACamerasOwnStampNeedsNoFit(self):
        own = self.night.truth[(152800, 3)]
        self.night.add(152800, 3, "object", own)
        timing, onsets = self.timing(3, floor=self.SHORT)
        self.assertEqual(timing.readZero(self.science), own)
        self.assertEqual(onsets.asked, [])
        self.assertEqual(timing.sources[152800]["source"], "stamp")

    def testAnOnsetOffTheGridKeepsTheHeaderRule(self):
        # Light 2.4 s from where a grid point puts it is a poor fit, not a read 0.
        timing, _ = self.timing(4, floor=self.SHORT, shift=2.4/FRAMES[4])
        self.assertAlmostEqual(self.error(timing, 4), FRAMES[4], places=3)
        source = timing.sources[152800]
        self.assertEqual(source["source"], "header")
        self.assertIn("off the grid", source["reason"])

    def testANoisyFitKeepsTheHeaderRule(self):
        timing, _ = self.timing(2, floor=self.SHORT, rms=0.5)
        self.assertAlmostEqual(self.error(timing, 2), FRAMES[2], places=3)
        self.assertIn("rms", timing.sources[152800]["reason"])

    def testNoOnsetKeepsTheHeaderRule(self):
        timing, _ = self.timing(2, floor=self.SHORT, missing=(152800,))
        self.assertAlmostEqual(self.error(timing, 2), FRAMES[2], places=3)
        self.assertIn("no onset", timing.sources[152800]["reason"])

    def testAVisitTheFluxPlacesIsNotAmbiguous(self):
        # At a floor offset of STAMP the last camera (1) sits on the boundary.
        plain = HeaderTiming(self.night.rows, 1, self.night, stampAfterReadZero=STAMP, lightDelays=DELAYS)
        plain.readZero(self.science)
        self.assertEqual(plain.ambiguous, [152800])
        timing, _ = self.timing(1, floor=STAMP)
        self.assertAlmostEqual(self.error(timing, 1), 0.0, places=4)
        self.assertEqual(timing.ambiguous, [])
        timing, _ = self.timing(1, floor=STAMP, missing=(152800,))
        timing.readZero(self.science)
        self.assertEqual(timing.ambiguous, [152800])

    def testIlluminationKeepsToTheStamp(self):
        timing, _ = self.timing(1, floor=self.SHORT)
        start, duration = timing.illumination(self.science)
        self.assertAlmostEqual((start - self.night.headers[(152800, 1)]["MJD-STR"])*SECONDS_PER_DAY,
                               DELAYS["object"], places=4)
        self.assertEqual(duration, 900.0)

    def testTheRecordCountsSourcesAndListsWhatMovedOrFellBack(self):
        timing, _ = self.timing(1, floor=self.SHORT)
        for row in self.night.rows:
            timing.readZero(row)
        record = timing.record()
        self.assertEqual(record["counts"], {"stamp": 6, "header": 2, "flux": 1})
        self.assertEqual(record["moved"], {"152800": -1})
        self.assertEqual(record["notFitted"], {})
        self.assertEqual(timing.record(152800)["visit"], timing.sources[152800])
        self.assertNotIn("visit", record)

        timing, _ = self.timing(1, floor=self.SHORT, missing=(152800,))
        timing.readZero(self.science)
        record = timing.record()
        self.assertEqual(record["moved"], {})
        self.assertEqual(list(record["notFitted"]), ["152800"])


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
