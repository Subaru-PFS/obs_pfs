"""A detector's history as an event list, and the engine events each visit gives.

Data + Eval write one CSV per camera: every visit in time order with its role
(measured, templated, zero, ...). The engine reads it, checks it against the
exclusions table, and turns each visit into `Exposure`, `Reset` and
`Interrupt` events. Read-out ramps take read 0 and the illumination window
from a timing source; hidden exposures take their times from the registry.
"""
import csv
import os
import tempfile
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.dose import IDLE_EFFICIENCY, MAX_ONE_OFF_FRACTION, Dose
from lsst.obs.pfs.persistence.engine import Exposure, Interrupt, Reset
from lsst.obs.pfs.persistence.historyFile import HISTORY_ROLES, HistoryEvents, readHistory
from lsst.obs.pfs.persistence.saturation import SaturationReads, lowerBound
from lsst.obs.pfs.persistence.state import SECONDS_PER_DAY

SHAPE = (6, 8)
COLUMNS = ("visit day_obs type lamps lampKey seq start end exptime lampTime onN role collection "
           "template scale note").split()
T0 = 5299499814.261           # MJD seconds


def _row(visit, role, obsType="dark", start=0.0, exptime=900.0, lampTime=0.0, onN=1, collection="",
         template="", scale="", lampKey="", note=""):
    return dict(visit=visit, day_obs=20261023, type=obsType, lamps=lampKey, lampKey=lampKey, seq=obsType,
                start=f"{T0 + start:.3f}", end=f"{T0 + start + exptime:.3f}", exptime=exptime,
                lampTime=lampTime, onN=onN, role=role, collection=collection, template=template,
                scale=scale, note=note)


def _rows():
    templateScale = f"{IDLE_EFFICIENCY[1]*47.25/46.866:.5f}"
    return [
        _row(152311, "excluded", note="cooling"),
        _row(152314, "interrupt", start=1000.0, note="warm-up 2 end: state zero"),
        _row(152400, "dark", start=2000.0),
        _row(152423, "measured", "comparison", start=3000.0, exptime=46.847, lampTime=46.866,
             collection="run/a", lampKey="Ne_eng"),
        _row(152446, "templated", "comparison", start=3100.0, exptime=47.2, lampTime=47.25, onN=0,
             template=152423, scale=templateScale, lampKey="Ne_eng", note="hidden lamp; eta 0.87"),
        _row(152485, "zero", "flat", start=3200.0, exptime=10.007, lampTime=10.007, onN=0,
             lampKey="unlit"),
        _row(152500, "zero", "science", start=3300.0, exptime=60.0, lampTime=60.0, onN=0),
        _row(152511, "undosed", "comparison", start=3400.0, exptime=5.0, lampTime=0.0),
        _row(152530, "test", "test", start=3500.0, exptime=10.0),
        _row(152531, "test", "test", start=3600.0, exptime=10.0, onN=0),
        _row(152532, "bias", "bias", start=3700.0, exptime=0.0),
        _row(152800, "measured", "science", start=4000.0, exptime=900.0, lampTime=900.0,
             collection="run/b"),
    ]


def _write(rows, directory):
    path = os.path.join(directory, "events-n1.csv")
    with open(path, "w", newline="") as fd:
        writer = csv.DictWriter(fd, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    return path


class _Timing:
    """Read 0 one second before the registry start, light from two seconds after it."""

    def readZero(self, visit):
        return visit.start - 1.0/SECONDS_PER_DAY

    def illumination(self, visit):
        return visit.start + 2.0/SECONDS_PER_DAY, visit.lampTime


class _Doses:
    def __init__(self):
        self.calls = []

    def __call__(self, visit):
        self.calls.append(visit.visit)
        rng = np.random.RandomState(visit.visit % 1000)
        mask = np.zeros(SHAPE, dtype=bool)
        mask[1, 2] = True
        return Dose(visit=visit.visit, charge=np.asarray(rng.uniform(0, 1e4, SHAPE), dtype=np.float32),
                    mask=mask, reads=(0, 6), estimator="cds", frame=7.00762)


class _Case(lsst.utils.tests.TestCase):
    def setUp(self):
        self.directory = tempfile.mkdtemp(prefix="historyFile-")

    def tearDown(self):
        for name in os.listdir(self.directory):
            os.remove(os.path.join(self.directory, name))
        os.rmdir(self.directory)

    def read(self, rows=None):
        return readHistory(_write(_rows() if rows is None else rows, self.directory), spectrograph=1)

    def checkRefused(self, rows):
        with self.assertRaises(ValueError):
            self.read(rows)


class ReadHistoryTestCase(_Case):
    def testRows(self):
        history = self.read()
        self.assertEqual([v.visit for v in history], [int(r["visit"]) for r in _rows()])
        templated = history[4]
        self.assertEqual(templated.role, "templated")
        self.assertEqual(templated.template, 152423)
        self.assertIsInstance(templated.scale, float)
        self.assertFalse(templated.readOnN)
        self.assertEqual(templated.start, (T0 + 3100.0)/SECONDS_PER_DAY)
        self.assertEqual(history[3].collection, "run/a")
        self.assertIsNone(history[2].collection)
        self.assertIsNone(history[2].template)
        self.assertTrue(history[2].readOnN)

    def testRoles(self):
        self.assertEqual(set(HISTORY_ROLES), {"interrupt", "measured", "templated", "zero", "undosed",
                                              "excluded", "dark", "bias", "test"})
        rows = _rows()
        rows[2]["role"] = "guessed"
        self.checkRefused(rows)

    def testTimeOrder(self):
        rows = _rows()
        rows[2], rows[3] = rows[3], rows[2]
        self.checkRefused(rows)

    def testSkippedVisitsMustBeExcluded(self):
        rows = _rows()
        rows[8]["visit"] = 152534             # a short test, too short for ISR
        self.checkRefused(rows)
        rows[8]["role"] = "excluded"
        self.read(rows)

    def testUnreadVisitsMustBeHidden(self):
        # n4's ASIC-fault raws carry no signal: such a visit is hidden, never measured.
        rows = _rows()
        rows[3]["visit"] = 152673
        rows[4]["template"] = 152673
        with self.assertRaises(ValueError):
            readHistory(_write(rows, self.directory), spectrograph=4)

    def testInterruptMustBeAWarmUpEnd(self):
        # Past the history's start, an interrupt is a warm-up end.
        rows = _rows()
        rows[2]["role"] = "interrupt"
        self.checkRefused(rows)

    def testTheHistoryMayStartAnywhere(self):
        # Its first row may be an interrupt at any visit: the state is assumed zero there.
        rows = _rows()
        rows[1]["visit"] = 148200
        rows[1]["note"] = "history start, no warm-up recorded: state zero assumed"
        self.assertEqual(self.read(rows)[1].role, "interrupt")

    def testTemplatedNeedsAMeasuredTemplateAndScale(self):
        for key, value in (("template", ""), ("scale", ""), ("template", 152400)):
            with self.subTest(key=key, value=value):
                rows = _rows()
                rows[4][key] = value
                self.checkRefused(rows)

    def testMeasuredNeedsACollection(self):
        rows = _rows()
        rows[3]["collection"] = ""
        self.checkRefused(rows)


class HistoryEventsTestCase(_Case):
    def setUp(self):
        super().setUp()
        self.history = self.read()
        self.doses = _Doses()
        self.events = HistoryEvents(self.history, spectrograph=1, doses=self.doses, timing=_Timing())
        self.timing = _Timing()

    def eventsOf(self, index):
        return self.events.events(self.history[index])

    def testExcludedAndUnreadTestsGiveNothing(self):
        self.assertEqual(self.eventsOf(0), [])
        self.assertEqual(self.eventsOf(9), [])

    def testLeakedVisitMarksTheStateUnreliable(self):
        rows = _rows()
        rows[0]["visit"] = 152284             # the room light of 2026-10-16
        history = self.read(rows)
        events = HistoryEvents(history, spectrograph=1, doses=self.doses, timing=_Timing())
        self.assertEqual(events.events(history[0]), [Interrupt(history[0].start, "leak")])

    def testInterruptEmptiesTheStateAtReadZero(self):
        visit = self.history[1]
        read0 = self.timing.readZero(visit)
        self.assertEqual(self.eventsOf(1), [Interrupt(read0, "warmup"), Reset(read0)])

    def testHistoryStartIsAStartInterrupt(self):
        rows = _rows()
        rows[1]["visit"] = 148200
        history = self.read(rows)
        events = HistoryEvents(history, spectrograph=1, doses=self.doses, timing=_Timing())
        read0 = _Timing().readZero(history[1])
        self.assertEqual(events.events(history[1]), [Interrupt(read0, "start"), Reset(read0)])

    def testRampsWithoutLightReset(self):
        for index in (2, 8, 10):
            with self.subTest(visit=self.history[index].visit):
                self.assertEqual(self.eventsOf(index), [Reset(self.timing.readZero(self.history[index]))])

    def testMeasured(self):
        visit = self.history[3]
        reset, exposure = self.eventsOf(3)
        read0 = self.timing.readZero(visit)
        self.assertEqual(reset, Reset(read0))
        start, duration = self.timing.illumination(visit)
        self.assertIsInstance(exposure, Exposure)
        self.assertEqual((exposure.visit, exposure.start, exposure.duration, exposure.source,
                          exposure.efficiency), (152423, start, duration, "measured", 1.0))
        dose = _Doses()(visit)
        np.testing.assert_array_equal(exposure.charge, dose.charge)
        np.testing.assert_array_equal(exposure.mask, dose.mask)
        self.assertEqual(exposure.ramp, dose.ramp(read0))

    def testTemplated(self):
        visit = self.history[4]
        (exposure,) = self.eventsOf(4)
        template = _Doses()(self.history[3])
        self.assertEqual((exposure.visit, exposure.start, exposure.duration, exposure.source),
                         (152446, visit.start, visit.lampTime, "templated"))
        self.assertEqual(exposure.efficiency, IDLE_EFFICIENCY[1])
        self.assertIsNone(exposure.ramp)
        np.testing.assert_allclose(exposure.charge, template.charge*47.25/46.866, rtol=1e-6)
        np.testing.assert_array_equal(exposure.mask, template.mask)
        self.assertEqual(self.doses.calls, [152423])

    def testTemplateScaleMustAgreeWithThePolicy(self):
        rows = _rows()
        rows[4]["scale"] = "0.5"
        history = self.read(rows)
        with self.assertRaises(ValueError):
            HistoryEvents(history, spectrograph=1, doses=self.doses, timing=_Timing()).events(history[4])

    def testHiddenZero(self):
        for index, duration in ((5, 10.007), (6, 60.0)):
            visit = self.history[index]
            with self.subTest(visit=visit.visit):
                (exposure,) = self.eventsOf(index)
                self.assertEqual((exposure.start, exposure.duration, exposure.source, exposure.efficiency),
                                 (visit.start, duration, "zero", IDLE_EFFICIENCY[1]))
                self.assertIsNone(exposure.charge)

    def testUndosedIsAReadOutZero(self):
        # Read out, so timed like a measured visit: its light never precedes its read 0.
        visit = self.history[7]
        reset, exposure = self.eventsOf(7)
        self.assertEqual(reset, Reset(self.timing.readZero(visit)))
        start, _ = self.timing.illumination(visit)
        self.assertEqual((exposure.start, exposure.duration, exposure.source, exposure.efficiency),
                         (start, 5.0, "zero", 1.0))
        self.assertGreaterEqual(exposure.time, reset.time)

    def testHiddenLightRunningIntoTheNextRampIsClipped(self):
        # Registry times are good to a few seconds; the next ramp's read 0 comes first.
        rows = _rows()
        rows[6]["start"] = f"{T0 + 3400.0 - 1.0 - 58.0:.3f}"     # 60 s of sky ending 2 s into 152511's read 0
        history = self.read(rows)
        events = HistoryEvents(history, spectrograph=1, doses=self.doses, timing=_Timing())
        byVisit = dict((visit.visit, evs) for visit, evs in events)
        (hidden,) = byVisit[152500]
        read0 = _Timing().readZero(history[7])
        self.assertAlmostEqual(hidden.start + hidden.duration/SECONDS_PER_DAY, read0, places=9)
        self.assertEqual([visit for visit, _ in events.clipped], [152500])
        self.assertAlmostEqual(events.clipped[0][1], 2.0, places=3)

    def testDosesAreReadOnlyWhenNeeded(self):
        for index in (0, 1, 2, 5, 6, 7, 8, 9, 10):
            self.eventsOf(index)
        self.assertEqual(self.doses.calls, [])

    def testIterationIsInTimeOrder(self):
        visits = [visit.visit for visit, _ in self.events]
        self.assertEqual(visits, [v.visit for v in self.history])

    def testSummary(self):
        # An undosed visit was read out, not hidden: it is counted apart from the zero doses.
        summary = self.events.summary()
        self.assertEqual(summary["measured"], {"visits": 2, "seconds": 46.866 + 900.0})
        self.assertEqual(summary["templated"], {"visits": 1, "seconds": 47.25})
        self.assertEqual(summary["zero"], {"visits": 2, "seconds": 10.007 + 60.0})
        self.assertEqual(summary["undosed"], {"visits": 1, "seconds": 5.0})
        total = 46.866 + 900.0 + 47.25 + 10.007 + 60.0 + 5.0
        self.assertAlmostEqual(summary["templatedFraction"], 47.25/total, places=12)
        self.assertAlmostEqual(summary["zeroFraction"], 70.007/total, places=12)
        self.assertAlmostEqual(summary["undosedFraction"], 5.0/total, places=12)
        self.assertEqual(summary["undosedVisits"], [152511])


class _FillDoses:
    """Doses that say which pixels are fillable: lamps CDS, science UTR.

    Every dose has the static set (BAD in each); science doses add their own
    one-off pixels, ``oneOffs[visit]``.
    """

    def __init__(self, static, oneOffs=None):
        self.static = static
        self.oneOffs = oneOffs or {}
        self.calls = []

    def __call__(self, visit):
        self.calls.append(visit.visit)
        y, x = np.indices(SHAPE)
        charge = np.asarray(1000.0 + 100.0*y + 7.0*(x - 3.0)**2, dtype=np.float32)
        fillable = np.zeros(SHAPE, dtype=bool)
        for pixel in self.static.get(visit.visit, self.static[None]) + self.oneOffs.get(visit.visit, []):
            fillable[pixel] = True
        lamp = visit.obsType in ("flat", "comparison")
        return Dose(visit=visit.visit, charge=charge, mask=fillable.copy(), reads=(0, 6) if lamp else (2, 3),
                    estimator="cds" if lamp else "utr", frame=7.00762, fillable=fillable)


def _lampAfter(rows):
    """``rows`` plus a measured arc and a science visit after 152800."""
    return rows + [
        _row(152810, "measured", "comparison", start=5000.0, exptime=46.847, lampTime=46.866,
             collection="run/c", lampKey="Ne_eng"),
        _row(152820, "measured", "science", start=6000.0, exptime=900.0, lampTime=900.0,
             collection="run/d"),
    ]


class FillTestCase(_Case):
    """Pixels BAD in one ramp only are filled; the camera's static set stays masked.

    The static set is what the latest CDS lamp dose flags (ISR's per-ramp
    detectors run on UTR ramps only, so a lamp dose carries nothing else); a
    visit before the history's first lamp dose takes that one's.
    """

    def events(self, history, doses, spectrograph=1, maxOneOffFraction=0.03):
        return HistoryEvents(history, spectrograph=spectrograph, doses=doses, timing=_Timing(),
                             maxOneOffFraction=maxOneOffFraction)

    def testOneOffPixelsAreFilledAndFlagged(self):
        history = self.read()
        doses = _FillDoses({None: [(1, 2)]}, {152800: [(3, 4)]})
        byVisit = {visit.visit: evs for visit, evs in self.events(history, doses)}
        _, exposure = byVisit[152800]
        static = np.zeros(SHAPE, dtype=bool)
        static[1, 2] = True
        np.testing.assert_array_equal(exposure.mask, static)
        oneOff = np.zeros(SHAPE, dtype=bool)
        oneOff[3, 4] = True
        np.testing.assert_array_equal(exposure.filled, oneOff)
        dose = doses(history[11])
        self.assertEqual(exposure.charge[3, 4], 0.5*(dose.charge[2, 4] + dose.charge[4, 4]))
        _, lamp = byVisit[152423]
        np.testing.assert_array_equal(lamp.mask, static)
        self.assertFalse(lamp.filled.any())

    def testBeforeTheFirstLampDoseTheStaticSetIsThatOnes(self):
        history = self.read()
        doses = _FillDoses({None: [(1, 2)]}, {152800: [(3, 4)]})
        _, exposure = self.events(history, doses).events(history[11])
        self.assertEqual(doses.calls, [152800, 152423])
        self.assertTrue(exposure.mask[1, 2])
        self.assertTrue(exposure.filled[3, 4])

    def testTheStaticSetFollowsTheLatestLampDose(self):
        # A defect appears from 152810 on: masked in 152820, not filled.
        history = self.read(_lampAfter(_rows()))
        doses = _FillDoses({None: [(1, 2)], 152810: [(1, 2), (0, 5)], 152820: [(1, 2), (0, 5)]})
        events = self.events(history, doses)
        byVisit = {visit.visit: evs for visit, evs in events}
        _, exposure = byVisit[152820]
        self.assertTrue(exposure.mask[0, 5] and exposure.mask[1, 2])
        self.assertFalse(exposure.filled.any())
        self.assertEqual([visit for visit, _ in events.staticFrom], [152423, 152810])
        self.assertEqual(events.staticFrom[1][1], 2/np.prod(SHAPE))

    def testFilledFractionsAreRecorded(self):
        history = self.read()
        events = self.events(history, _FillDoses({None: [(1, 2)]}, {152800: [(3, 4)]}))
        list(events)
        # The templated 152446 is 152423's dose, filled against the static set at its time.
        self.assertEqual(events.filledFractions, [(152423, 0.0), (152446, 0.0), (152800, 1/np.prod(SHAPE))])

    def testADoseFarOverTheStaticSetIsRefused(self):
        history = self.read()
        doses = _FillDoses({None: [(1, 2)]}, {152800: [(3, 4), (4, 4)]})      # 4.2% one-off
        with self.assertRaisesRegex(ValueError, "152800.*Data \\+ Eval"):
            list(self.events(history, doses))

    def testAnAcceptedDoseIsFilled(self):
        rows = _rows()
        rows[11]["visit"] = 152587                       # accepted on n3 and n4 (exclusions.maskAccepted)
        history = readHistory(_write(rows, self.directory), spectrograph=4)
        doses = _FillDoses({None: [(1, 2)]}, {152587: [(3, 4), (4, 4)]})
        _, exposure = self.events(history, doses, spectrograph=4).events(history[11])
        self.assertTrue(exposure.filled[3, 4] and exposure.filled[4, 4])

    def testAFaultyLampDoseDoesNotBecomeTheStaticSet(self):
        history = self.read(_lampAfter(_rows()))
        doses = _FillDoses({None: [(1, 2)], 152810: [(1, 2), (0, 5), (0, 6)]})
        with self.assertRaisesRegex(ValueError, "152810"):
            list(self.events(history, doses))

    def testDosesWithoutFillInformationAreUsedAsTheyAre(self):
        history = self.read()
        events = HistoryEvents(history, spectrograph=1, doses=_Doses(), timing=_Timing())
        _, exposure = events.events(history[3])
        self.assertIsNone(exposure.filled)

    def testDefaultGuard(self):
        self.assertEqual(MAX_ONE_OFF_FRACTION, 0.02)


SATURATED = ((3, 4), (4, 4))


def _saturatedDose(visit, fillable=None, saturated=SATURATED, estimator="cds"):
    """A dose whose `SATURATED` pixels are masked, as ISR leaves them."""
    rng = np.random.RandomState(visit.visit % 1000)
    flagged = np.zeros(SHAPE, dtype=bool)
    for pixel in saturated:
        flagged[pixel] = True
    mask = flagged.copy()
    if fillable is not None:
        mask |= fillable
    return Dose(visit=visit.visit, charge=np.asarray(rng.uniform(0, 1e4, SHAPE), dtype=np.float32),
                mask=mask, reads=(0, 6) if estimator == "cds" else tuple(range(2, 127)),
                estimator=estimator, frame=7.00762, fillable=fillable, saturated=flagged)


class _Saturation:
    """Raw reads of the saturated pixels: 100 and 200 e-/s, within range until read 32."""

    def __init__(self, known=True):
        self.known = known
        self.calls = []

    def __call__(self, visit, dose):
        self.calls.append(visit.visit)
        if not self.known:
            return None
        ys, xs = np.nonzero(dose.saturated)
        reads = np.array([1, 2, 4, 8, 16, 32, 64, 129])
        rate = 100.0*(1 + np.arange(len(ys)))
        charge = np.asarray(np.clip(reads[:, None]*7.00762 - 10.0, 0.0, None)*rate[None, :], dtype=np.float32)
        unsaturated = np.repeat((reads <= 32)[:, None], len(ys), axis=1)
        return SaturationReads(y=ys, x=xs, reads=reads, charge=charge, unsaturated=unsaturated,
                               top=np.full(len(ys), 8.0e4, dtype=np.float32), nRead=130, width=SHAPE[1])


class SaturationTestCase(_Case):
    """A saturated pixel of a measured dose is dosed with its lower bound.

    The bound comes from the pixel's raw reads and the visit's own read 0 and
    light window; a pixel no bound could be measured for stays masked.
    """

    def setUp(self):
        super().setUp()
        self.history = self.read()
        self.timing = _Timing()
        self.saturation = _Saturation()

    def events(self, doses=_saturatedDose, saturation="default", **kwargs):
        saturation = self.saturation if saturation == "default" else saturation
        return HistoryEvents(self.history, spectrograph=1, doses=doses, timing=self.timing,
                             saturation=saturation, **kwargs)

    def expected(self, visit):
        dose = _saturatedDose(visit)
        start, duration = self.timing.illumination(visit)
        return lowerBound(_Saturation()(visit, dose), self.timing.readZero(visit), dose.frame, start,
                          duration)

    def testSaturatedPixelsGetTheirBound(self):
        events = self.events()
        visit = self.history[11]
        _, exposure = events.events(visit)
        bound = self.expected(visit)
        self.assertGreater(bound.min(), 8.0e4)
        for pixel, value in zip(SATURATED, bound):
            self.assertEqual(exposure.charge[pixel], value)
            self.assertFalse(exposure.mask[pixel])
            self.assertTrue(exposure.bounded[pixel])
        self.assertEqual(int(exposure.bounded.sum()), len(SATURATED))
        self.assertEqual(events.boundedPixels, {152800: len(SATURATED)})
        self.assertEqual(self.saturation.calls, [152800])

    def testWithoutASourceOfBoundsTheyStayMasked(self):
        events = self.events(saturation=None)
        _, exposure = events.events(self.history[11])
        for pixel in SATURATED:
            self.assertTrue(exposure.mask[pixel])
        self.assertIsNone(exposure.bounded)
        self.assertEqual(events.boundedPixels, {})

    def testAVisitNoBoundCouldBeMeasuredForStaysMasked(self):
        events = self.events(saturation=_Saturation(known=False))
        _, exposure = events.events(self.history[11])
        for pixel in SATURATED:
            self.assertTrue(exposure.mask[pixel])
        self.assertEqual(events.boundedPixels, {152800: 0})

    def testADoseWithoutSaturatedPixelsAsksForNothing(self):
        events = self.events(doses=lambda visit: _saturatedDose(visit, saturated=()))
        _, exposure = events.events(self.history[11])
        self.assertEqual(self.saturation.calls, [])
        self.assertIsNone(exposure.bounded)
        self.assertEqual(events.boundedPixels, {})

    def testATemplateBringsItsBoundsScaled(self):
        events = self.events()
        (exposure,) = events.events(self.history[4])
        template = self.history[3]
        bound = self.expected(template)
        for pixel, value in zip(SATURATED, bound):
            self.assertAlmostEqual(float(exposure.charge[pixel]), float(value)*47.25/46.866, delta=0.5)
            self.assertFalse(exposure.mask[pixel])
            self.assertTrue(exposure.bounded[pixel])
        # Measured for the template visit, with the template's own read 0 and light.
        self.assertEqual(self.saturation.calls, [152423])
        self.assertEqual(events.boundedPixels, {152446: len(SATURATED)})

    def testAClippedHiddenExposureKeepsItsBounds(self):
        rows = _rows()
        rows[4]["start"] = f"{T0 + 3200.0 - 42.25:.3f}"      # 47.25 s of lamp ending 5 s into 152485
        self.history = self.read(rows)
        events = self.events()
        byVisit = dict((visit.visit, evs) for visit, evs in events)
        (hidden,) = byVisit[152446]
        self.assertEqual([visit for visit, _ in events.clipped], [152446])
        self.assertAlmostEqual(hidden.duration, 42.25, places=3)
        for pixel in SATURATED:
            self.assertTrue(hidden.bounded[pixel])
            self.assertFalse(hidden.mask[pixel])

    def testTheBoundGoesInBeforeTheFill(self):
        # A pixel BAD in this ramp only, between a good pixel and a bounded one, is filled from both.
        fillable = np.zeros(SHAPE, dtype=bool)
        fillable[2, 4] = True
        static = np.zeros(SHAPE, dtype=bool)

        def doses(visit):
            if visit.obsType == "comparison":
                return _saturatedDose(visit, fillable=static, saturated=())
            return _saturatedDose(visit, fillable=fillable, estimator="utr")

        events = self.events(doses=doses, maxOneOffFraction=0.03)
        visit = self.history[11]
        _, exposure = events.events(visit)
        bound = self.expected(visit)
        self.assertTrue(exposure.filled[2, 4])
        self.assertAlmostEqual(float(exposure.charge[2, 4]),
                               0.5*(float(doses(visit).charge[1, 4]) + float(bound[0])), delta=0.5)
        self.assertFalse(exposure.filled[3, 4])
        self.assertTrue(exposure.bounded[3, 4])


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
