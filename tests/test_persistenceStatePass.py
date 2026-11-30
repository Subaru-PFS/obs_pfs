"""The state pass: a detector's history carried through the engine, night by night.

The pass is bookkeeping around `advance`: it writes the state at the start of
each read-out ramp's read 0 for the nights asked for (the state ISR corrects
that ramp from), and a checkpoint at the end of every night, from which a later
pass resumes. Its states are those of one `advance` over the whole history:
exactly in a lossless store, within half the step in the store's default
quantised one.
"""
import os
import shutil
import tempfile
import unittest

import numpy as np

import lsst.afw.image as afwImage
import lsst.utils.tests

from lsst.obs.pfs.persistence.dose import Dose
from lsst.obs.pfs.persistence.engine import Exposure, Reset, advance
from lsst.obs.pfs.persistence.grids import BlockGrid, Parameter
from lsst.obs.pfs.persistence.historyFile import HistoryEvents, HistoryVisit
from lsst.obs.pfs.persistence.io import STATE_STEP
from lsst.obs.pfs.persistence.models import SHARED_TAU, SumOfExponentials
from lsst.obs.pfs.persistence.state import SECONDS_PER_DAY
from lsst.obs.pfs.persistence.onset import Onset
from lsst.obs.pfs.persistence.saturation import SaturationReads, readLadder
from lsst.obs.pfs.persistence.statePass import (ButlerDoses, ButlerOnsetFit, ButlerSaturation, RawHeaders,
                                                StoredOnsets, StoredSaturation, initialState, parseArgs,
                                                runStatePass)
from lsst.obs.pfs.persistence.store import PersistenceStore
from lsst.obs.pfs.persistence.task import PersistenceTask
from lsst.obs.pfs.persistence.types import PersistenceModel

SHAPE = (6, 8)
MJD0 = 61340.2
NIGHTS = (20261030, 20261031, 20261101)


def _visit(visit, dayObs, role, start, exptime=900.0, lampTime=0.0, readOnN=True, template=None,
           scale=None, obsType="science"):
    return HistoryVisit(visit=visit, dayObs=dayObs, obsType=obsType, lamps="", lampKey="",
                        start=start, end=start + exptime/SECONDS_PER_DAY, exptime=exptime,
                        lampTime=lampTime, readOnN=readOnN, role=role,
                        collection="run/a" if role == "measured" else None, template=template,
                        scale=scale, note="")


def _history():
    """Three nights: a warm-up end, science, a hidden templated lamp, hidden sky, darks."""
    visits = [_visit(152314, NIGHTS[0], "interrupt", MJD0, obsType="dark")]
    t = MJD0 + 0.02
    number = 152400
    for night, dayObs in enumerate(NIGHTS):
        t = MJD0 + night + 0.3
        for i in range(3):
            visits.append(_visit(number, dayObs, "measured", t, lampTime=900.0))
            number, t = number + 1, t + 1000.0/SECONDS_PER_DAY
        visits.append(_visit(number, dayObs, "templated", t, exptime=30.0, lampTime=30.0, readOnN=False,
                             template=number - 1, scale=round(0.87*30.0/900.0, 5)))
        number, t = number + 1, t + 100.0/SECONDS_PER_DAY
        visits.append(_visit(number, dayObs, "zero", t, exptime=60.0, lampTime=60.0, readOnN=False))
        number, t = number + 1, t + 100.0/SECONDS_PER_DAY
        for i in range(2):
            visits.append(_visit(number, dayObs, "dark", t, obsType="dark"))
            number, t = number + 1, t + 950.0/SECONDS_PER_DAY
    return visits


class _Timing:
    def readZero(self, visit):
        return visit.start - 1.0/SECONDS_PER_DAY

    def illumination(self, visit):
        return visit.start + 2.0/SECONDS_PER_DAY, visit.lampTime


def _dose(visit):
    rng = np.random.RandomState(visit.visit % 1000)
    return Dose(visit=visit.visit, charge=np.asarray(rng.uniform(0, 3e4, SHAPE), dtype=np.float32),
                mask=np.zeros(SHAPE, dtype=bool), reads=tuple(range(2, 129)), estimator="utr",
                frame=7.00762)


def _model():
    alpha = Parameter(np.linspace(0.02, 0.002, len(SHARED_TAU)).reshape(-1, 1, 1), BlockGrid(*SHAPE))
    return PersistenceModel(form=SumOfExponentials(SHARED_TAU, alpha=alpha))


def _events(history):
    return HistoryEvents(history, spectrograph=1, doses=_dose, timing=_Timing())


def _end(events):
    return max(e.start + e.duration/SECONDS_PER_DAY if isinstance(e, Exposure) else e.time for e in events)


class StatePassTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="statePass-")
        self.store = PersistenceStore(self.root, stateStep=None)
        self.model = _model()
        self.task = PersistenceTask()
        self.history = _history()

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def runPass(self, history=None, state=None, nights=(NIGHTS[-1],)):
        events = _events(self.history if history is None else history)
        if state is None:
            state = initialState(events, self.model, modelTag="m", doseTag="d", shape=SHAPE)
        return runStatePass(events, self.model, state, self.task, self.store, writeStatesFor=nights)

    def testStartsFromZeroAtTheWarmUpEnd(self):
        state = initialState(_events(self.history), self.model, modelTag="m", doseTag="d", shape=SHAPE)
        self.assertEqual(state.mjd, _Timing().readZero(self.history[0]))
        self.assertFalse(state.trapped.any())
        self.assertEqual((state.modelTag, state.doseTag, state.spectrograph), ("m", "d", 1))

    def testHistoryMustStartWithAWarmUpEnd(self):
        with self.assertRaises(ValueError):
            initialState(_events(self.history[1:]), self.model, modelTag="m", doseTag="d", shape=SHAPE)

    def testFinalStateIsOneAdvanceOverTheWholeHistory(self):
        final = self.runPass()
        events = [e for _, evs in _events(self.history) for e in evs]
        start = initialState(_events(self.history), self.model, modelTag="m", doseTag="d", shape=SHAPE)
        expected = advance(start, self.model, events, _end(events))
        self.assertAlmostEqual(final.mjd, expected.mjd, places=9)
        np.testing.assert_allclose(final.trapped, expected.trapped, rtol=1e-5, atol=1e-3)
        self.assertEqual(final.visits, expected.visits)

    def testStatesAtReadZeroOfTheRequestedNightsRamps(self):
        self.runPass()
        events = _events(self.history)
        start = initialState(events, self.model, modelTag="m", doseTag="d", shape=SHAPE)
        written = sorted(os.listdir(os.path.join(self.root, "state", "m", "d", str(NIGHTS[-1]))))
        ramps = [v for v in self.history if v.dayObs == NIGHTS[-1] and v.readOnN]
        self.assertEqual(written, sorted(f"state-{v.visit}-n1.fits" for v in ramps))
        self.assertFalse(os.path.exists(os.path.join(self.root, "state", "m", "d", str(NIGHTS[0]))))
        visit = ramps[1]
        read0 = _Timing().readZero(visit)
        before = [e for v, evs in events for e in evs if v.start < visit.start]
        expected = advance(start, self.model, before, read0)
        got = self.store.readState("m", "d", visit.dayObs, visit.visit, 1)
        self.assertAlmostEqual(got.mjd, read0, places=9)
        np.testing.assert_allclose(got.trapped, expected.trapped, rtol=1e-5, atol=1e-3)

    def testCheckpointAtTheEndOfEveryNight(self):
        self.runPass()
        for dayObs in NIGHTS:
            with self.subTest(dayObs=dayObs):
                last = [v for v in self.history if v.dayObs == dayObs][-1]
                checkpoint = self.store.readCheckpoint("m", "d", dayObs, 1)
                self.assertAlmostEqual(checkpoint.mjd, _end(_events(self.history).events(last)), places=9)

    def testResumingFromACheckpointChangesNothing(self):
        whole = self.runPass()
        resumed = self.store.readCheckpoint("m", "d", NIGHTS[1], 1)
        later = [v for v in self.history if v.dayObs > NIGHTS[1]]
        shutil.rmtree(os.path.join(self.root, "state", "m", "d", str(NIGHTS[-1])))
        final = self.runPass(history=self.history, state=resumed)
        np.testing.assert_allclose(final.trapped, whole.trapped, rtol=1e-5, atol=1e-3)
        self.assertEqual(final.visits[-len(later):], whole.visits[-len(later):])

    def testTheDefaultStoreKeepsStatesWithinHalfAStep(self):
        self.store = PersistenceStore(self.root)
        self.runPass()
        events = _events(self.history)
        start = initialState(events, self.model, modelTag="m", doseTag="d", shape=SHAPE)
        visit = [v for v in self.history if v.dayObs == NIGHTS[-1] and v.readOnN][1]
        read0 = _Timing().readZero(visit)
        before = [e for v, evs in events for e in evs if v.start < visit.start]
        expected = advance(start, self.model, before, read0)
        got = self.store.readState("m", "d", visit.dayObs, visit.visit, 1)
        self.assertGreater(np.abs(expected.trapped).max(), 10*STATE_STEP)
        np.testing.assert_allclose(got.trapped, expected.trapped, rtol=0.0, atol=0.5*STATE_STEP + 1e-3)

    def testResumingFromAQuantisedCheckpointIsWithinHalfAStep(self):
        self.store = PersistenceStore(self.root)
        whole = self.runPass()
        resumed = self.store.readCheckpoint("m", "d", NIGHTS[1], 1)
        shutil.rmtree(os.path.join(self.root, "state", "m", "d", str(NIGHTS[-1])))
        final = self.runPass(history=self.history, state=resumed)
        np.testing.assert_allclose(final.trapped, whole.trapped, rtol=0.0, atol=0.5*STATE_STEP + 1e-3)

    def testStatesForChosenVisitsOnly(self):
        ramps = [v for v in self.history if v.dayObs == NIGHTS[-1] and v.readOnN]
        chosen = {ramps[0].visit, ramps[-1].visit}
        events = _events(self.history)
        state = initialState(events, self.model, modelTag="m", doseTag="d", shape=SHAPE)
        runStatePass(events, self.model, state, self.task, self.store, writeStatesFor=(NIGHTS[-1],),
                     visits=chosen)
        written = sorted(os.listdir(os.path.join(self.root, "state", "m", "d", str(NIGHTS[-1]))))
        self.assertEqual(written, sorted(f"state-{v}-n1.fits" for v in chosen))

    def testAVisitOverlappingThePreviousOneIsAnError(self):
        # A visit is skipped only when it lies wholly before the state (resuming); one that
        # overlaps the previous visit is a timing error, never silently dropped.
        history = list(self.history)
        first = next(i for i, v in enumerate(history) if v.role == "measured" and v.dayObs == NIGHTS[1])
        # The second science ramp starts 100 s into the first one's 900 s of light.
        history[first + 1] = _visit(history[first + 1].visit, NIGHTS[1], "measured",
                                    history[first].start + 100.0/SECONDS_PER_DAY, lampTime=900.0)
        with self.assertRaises(ValueError):
            self.runPass(history=history)

    def testEveryFileRecordsWhereReadZerosCameFrom(self):
        asked = []

        def record(visit=None):
            asked.append(visit)
            return {"counts": {"flux": len(asked)}} if visit is None else {"visit": {"source": "flux"}}

        events = _events(self.history)
        state = initialState(events, self.model, modelTag="m", doseTag="d", shape=SHAPE)
        runStatePass(events, self.model, state, self.task, self.store, writeStatesFor=(NIGHTS[-1],),
                     readZeroRecord=record)
        ramps = [v for v in self.history if v.dayObs == NIGHTS[-1] and v.readOnN]
        for visit in ramps:
            state = self.store.readState("m", "d", NIGHTS[-1], visit.visit, 1)
            self.assertEqual(state.provenance["readZero"], {"visit": {"source": "flux"}})
        for night in NIGHTS:
            checkpoint = self.store.readCheckpoint("m", "d", night, 1)
            self.assertNotIn("visit", checkpoint.provenance["readZero"])
        self.assertEqual([a for a in asked if a is not None], [v.visit for v in ramps])
        self.assertEqual(asked.count(None), len(NIGHTS))

    def testEveryFileCountsTheBoundedPixelsOfTheVisitsItHolds(self):
        def dose(visit):
            plain = _dose(visit)
            saturated = np.zeros(SHAPE, dtype=bool)
            saturated[2, 3] = saturated[2, 4] = True
            return Dose(visit=plain.visit, charge=plain.charge, mask=saturated.copy(), reads=plain.reads,
                        estimator=plain.estimator, frame=plain.frame, saturated=saturated)

        def saturation(visit, dose):
            ys, xs = np.nonzero(dose.saturated)
            ladder = np.array(readLadder(130))
            return SaturationReads(y=ys, x=xs, reads=ladder,
                                   charge=np.zeros((len(ladder), len(ys)), dtype=np.float32),
                                   unsaturated=np.ones((len(ladder), len(ys)), dtype=bool),
                                   top=np.full(len(ys), 8.0e4, dtype=np.float32), nRead=130, width=SHAPE[1])

        events = HistoryEvents(self.history, spectrograph=1, doses=dose, timing=_Timing(),
                               saturation=saturation)
        state = initialState(events, self.model, modelTag="m", doseTag="d", shape=SHAPE)
        final = runStatePass(events, self.model, state, self.task, self.store, writeStatesFor=(NIGHTS[-1],))
        lit = [v.visit for v in self.history if v.role in ("measured", "templated")]
        self.assertEqual(final.provenance["saturation"]["boundedPixels"], {str(v): 2 for v in lit})
        self.assertEqual(final.flags[2, 3], 16)
        first = [v for v in self.history if v.dayObs == NIGHTS[-1] and v.readOnN][0]
        atFirst = self.store.readState("m", "d", NIGHTS[-1], first.visit, 1)
        self.assertEqual(atFirst.provenance["saturation"]["boundedPixels"],
                         {str(v): 2 for v in lit if v < first.visit})

    def testWithoutBoundsNothingIsCounted(self):
        final = self.runPass()
        self.assertNotIn("saturation", final.provenance)

    def testOnlyRampsGetStates(self):
        self.runPass(nights=NIGHTS)
        hidden = [v for v in self.history if not v.readOnN]
        for visit in hidden:
            self.assertFalse(self.store.statePath("m", "d", visit.dayObs, visit.visit, 1).exists())

    def testResetsAndExposuresComeAfterTheWrittenState(self):
        # The state ISR corrects a ramp from is the one before its own reset and light.
        events = _events(self.history)
        visit = [v for v in self.history if v.role == "measured" and v.dayObs == NIGHTS[-1]][0]
        kinds = [type(e) for e in events.events(visit)]
        self.assertEqual(kinds, [Reset, Exposure])
        self.runPass()
        got = self.store.readState("m", "d", visit.dayObs, visit.visit, 1)
        self.assertNotIn(visit.visit, [v.visit for v in got.visits])


class _Butler:
    """Hands out postISRCCDs and records what was asked for."""

    def __init__(self):
        self.calls = []

    def get(self, datasetType, dataId, collections):
        self.calls.append((datasetType, dict(dataId), tuple(collections)))
        exposure = afwImage.ExposureF(SHAPE[1], SHAPE[0])
        exposure.image.array[:] = dataId["visit"] % 1000
        metadata = exposure.getMetadata()
        for key, value in {"W_VISIT": dataId["visit"], "W_H4FRMT": 7.00758, "W_H4IRPN": 4,
                           "H4READ0": 1, "H4READ1": 132, "H4UTRWT": True}.items():
            metadata.set(key, value)
        return exposure


class ButlerDosesTestCase(lsst.utils.tests.TestCase):
    def testReadsThePostIsrOfTheVisitsRun(self):
        butler = _Butler()
        doses = ButlerDoses(butler, spectrograph=3)
        visit = _visit(152800, NIGHTS[-1], "measured", MJD0)
        dose = doses(visit)
        self.assertEqual(butler.calls, [("postISRCCD", dict(instrument="PFS", visit=152800, arm="n",
                                                            spectrograph=3), ("run/a",))])
        self.assertEqual(dose.visit, 152800)
        self.assertEqual(dose.reads, tuple(range(2, 133)))
        np.testing.assert_array_equal(dose.charge, 800.0)

    def testRecentDosesAreKept(self):
        butler = _Butler()
        doses = ButlerDoses(butler, spectrograph=1, cacheSize=2)
        visits = [_visit(152800 + i, NIGHTS[-1], "measured", MJD0) for i in range(3)]
        for visit in (visits[0], visits[1], visits[0], visits[2], visits[1]):
            doses(visit)
        self.assertEqual([call[1]["visit"] for call in butler.calls], [152800, 152801, 152802, 152801])

    def testOnlyMeasuredVisitsHaveDoses(self):
        with self.assertRaises(ValueError):
            ButlerDoses(_Butler(), spectrograph=1)(_visit(152800, NIGHTS[-1], "dark", MJD0))


class _RawButler:
    def __init__(self, present):
        self.present = present
        self.calls = 0

    def get(self, datasetType, dataId, collections):
        self.calls += 1
        if datasetType != "raw.metadata" or tuple(collections) != ("PFS/raw/sps",):
            raise AssertionError(f"unexpected {datasetType} from {collections}")
        if (dataId["visit"], dataId["spectrograph"]) not in self.present:
            raise LookupError("no such raw")
        return {"MJD-STR": 61345.0 + dataId["spectrograph"], "W_VISIT": dataId["visit"]}


class RawHeadersTestCase(lsst.utils.tests.TestCase):
    def testHeaderOrNone(self):
        butler = _RawButler({(152800, 1)})
        headers = RawHeaders(butler)
        self.assertEqual(headers(152800, 1)["MJD-STR"], 61346.0)
        self.assertIsNone(headers(152800, 2))

    def testEachHeaderIsReadOnce(self):
        butler = _RawButler({(152800, 1)})
        headers = RawHeaders(butler)
        for _ in range(3):
            headers(152800, 1)
            headers(152800, 2)
        self.assertEqual(butler.calls, 2)


class StoredOnsetsTestCase(lsst.utils.tests.TestCase):
    """Onsets are fitted once: the store's table of the night answers after that."""

    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="statePass-")
        self.store = PersistenceStore(self.root)
        self.fitted = []
        self.science = _visit(152800, NIGHTS[-1], "measured", MJD0)
        self.faint = _visit(152801, NIGHTS[-1], "measured", MJD0 + 0.02)

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def fit(self, visit):
        self.fitted.append(visit.visit)
        return None if visit.visit == 152801 else Onset(on=1.07, off=10.5, plateau=20.0, rms=0.8, nReads=9)

    def testFitsOnceAndKeepsTheResultInTheStore(self):
        onsets = StoredOnsets(self.store, 2, self.fit)
        first = onsets(self.science)
        self.assertEqual(first.on, 1.07)
        self.assertIsNone(onsets(self.faint))
        self.assertEqual(onsets(self.science), first)
        self.assertIsNone(onsets(self.faint))
        self.assertEqual(self.fitted, [152800, 152801])
        self.assertEqual(onsets.fitted, [152800, 152801])

        again = StoredOnsets(self.store, 2, self.fit)
        self.assertEqual(again(self.science), first)
        self.assertIsNone(again(self.faint))
        self.assertEqual(self.fitted, [152800, 152801])
        self.assertEqual(again.fitted, [])

    def testAnotherRunsImageIsFittedAfresh(self):
        StoredOnsets(self.store, 2, self.fit)(self.science)
        other = _visit(152800, NIGHTS[-1], "measured", MJD0)
        other = HistoryVisit(**{**other.__dict__, "collection": "another/run"})
        StoredOnsets(self.store, 2, self.fit)(other)
        self.assertEqual(self.fitted, [152800, 152800])
        self.assertEqual(len(self.store.readOnsets(NIGHTS[-1], 2)), 2)

    def testRowsAnotherPassWroteAreKept(self):
        mine = StoredOnsets(self.store, 2, self.fit)
        mine(self.science)
        theirs = StoredOnsets(self.store, 2, self.fit)
        theirs(self.faint)
        mine(self.science)
        self.assertEqual(set(self.store.readOnsets(NIGHTS[-1], 2)),
                         {(152800, self.science.collection), (152801, self.faint.collection)})

    def testCamerasAreKeptApart(self):
        StoredOnsets(self.store, 2, self.fit)(self.science)
        StoredOnsets(self.store, 3, self.fit)(self.science)
        self.assertEqual(self.fitted, [152800, 152800])


class _OnsetButler:
    """A raw ramp lit from 1.3 frames after read 0, and its reduced image."""

    HEIGHT, WIDTH, N_READ = 256, 960, 12

    def __init__(self):
        rng = np.random.RandomState(11)
        lit = np.zeros((self.HEIGHT, self.WIDTH), dtype=bool)
        lit[::10] = True
        time = np.arange(self.N_READ)[:, None, None] + (np.arange(self.WIDTH)/self.WIDTH)[None, None, :]
        self.reads = np.asarray(1000.0 + np.clip(time - 1.3, 0.0, None)*np.where(lit, 40.0, 0.0)[None]
                                + rng.normal(0.0, 1.0, time.shape[:1] + lit.shape), dtype=np.float32)
        self.exposure = afwImage.ExposureF(self.WIDTH, self.HEIGHT)
        self.exposure.image.array[:] = np.where(lit, 36000.0, 0.0) + rng.normal(0.0, 5.0, lit.shape)
        # A defect that would wreck the lit pixels' median, were it not masked.
        self.reads[4:, ::10, ::2] += 9000.0
        self.exposure.mask.array[::10, ::2] = self.exposure.mask.getPlaneBitMask("BAD")
        self.calls = []

    def getNumReads(self):
        return self.N_READ

    def getNirRead(self, readNum):
        self.calls.append(("read", readNum))
        return afwImage.ImageF(self.reads[readNum - 1])

    def get(self, datasetType, dataId=None, collections=None):
        self.calls.append((datasetType, dataId["visit"], dataId["spectrograph"], tuple(collections)))
        return self if datasetType == "raw" else self.exposure


class ButlerOnsetFitTestCase(lsst.utils.tests.TestCase):
    def testFitsTheFirstReadsOfTheRawAgainstTheVisitsReducedImage(self):
        butler = _OnsetButler()
        visit = _visit(152800, NIGHTS[-1], "measured", MJD0)
        onset = ButlerOnsetFit(butler, 3, rawCollection="raws", nReads=7)(visit)
        self.assertAlmostEqual(onset.on, 1.3, delta=0.03)
        self.assertEqual(onset.nReads, 7)
        self.assertIn(("raw", 152800, 3, ("raws",)), butler.calls)
        self.assertIn(("postISRCCD", 152800, 3, (visit.collection,)), butler.calls)
        self.assertEqual([c[1] for c in butler.calls if c[0] == "read"], list(range(1, 8)))

    def testAShortRampGivesWhatItHas(self):
        butler = _OnsetButler()
        onset = ButlerOnsetFit(butler, 3, nReads=40)(_visit(152800, NIGHTS[-1], "measured", MJD0))
        self.assertEqual(onset.nReads, butler.N_READ)

    def testOnlyMeasuredVisitsHaveReducedImages(self):
        with self.assertRaises(ValueError):
            ButlerOnsetFit(_OnsetButler(), 3)(_visit(152800, NIGHTS[-1], "dark", MJD0, obsType="dark"))


def _saturationReads(nPixel=3, seed=0):
    rng = np.random.RandomState(seed)
    ladder = np.array(readLadder(86))
    return SaturationReads(y=np.arange(nPixel), x=np.arange(nPixel) + 5, reads=ladder,
                           charge=np.asarray(rng.uniform(0, 9e4, (len(ladder), nPixel)), dtype=np.float32),
                           unsaturated=np.ones((len(ladder), nPixel), dtype=bool),
                           top=np.full(nPixel, 8.0e4, dtype=np.float32), nRead=86, width=64)


class StoredSaturationTestCase(lsst.utils.tests.TestCase):
    """A visit's saturated pixels are read from its raw once, and kept in the store."""

    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="statePass-")
        self.store = PersistenceStore(self.root)
        self.visit = _visit(152800, NIGHTS[-1], "measured", MJD0)
        self.calls = []
        self.result = _saturationReads()

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def measure(self, visit, dose):
        self.calls.append((visit.visit, visit.collection))
        return self.result

    def testMeasuresOnceAndKeepsTheResultInTheStore(self):
        stored = StoredSaturation(self.store, 1, self.measure)
        first = stored(self.visit, None)
        np.testing.assert_array_equal(first.charge, self.result.charge)
        self.assertEqual(stored.measured, [152800])
        again = StoredSaturation(self.store, 1, self.measure)
        np.testing.assert_array_equal(again(self.visit, None).charge, self.result.charge)
        self.assertEqual(again.measured, [])
        self.assertEqual(self.calls, [(152800, "run/a")])

    def testAnotherRunsImageIsMeasuredAfresh(self):
        StoredSaturation(self.store, 1, self.measure)(self.visit, None)
        other = HistoryVisit(**{**self.visit.__dict__, "collection": "run/b"})
        self.result = _saturationReads(nPixel=5, seed=1)
        got = StoredSaturation(self.store, 1, self.measure)(other, None)
        self.assertEqual(len(got), 5)
        self.assertEqual(self.calls, [(152800, "run/a"), (152800, "run/b")])
        kept, collection = self.store.readSaturation(NIGHTS[-1], 152800, 1)
        self.assertEqual((len(kept), collection), (5, "run/b"))

    def testAVisitThatCouldNotBeMeasuredIsNotKept(self):
        self.result = None
        stored = StoredSaturation(self.store, 1, self.measure)
        self.assertIsNone(stored(self.visit, None))
        self.assertIsNone(self.store.readSaturation(NIGHTS[-1], 152800, 1))
        self.assertIsNone(stored(self.visit, None))
        self.assertEqual(len(self.calls), 2)

    def testCamerasAreKeptApart(self):
        StoredSaturation(self.store, 1, self.measure)(self.visit, None)
        StoredSaturation(self.store, 2, self.measure)(self.visit, None)
        self.assertEqual(len(self.calls), 2)


class _Amplifier:
    def getGain(self):
        return 3.2


class _SaturationButler:
    """A raw ramp rising 300 ADU a read at two pixels, and the calibs to linearise it."""

    HEIGHT, WIDTH, N_READ = 6, 16, 10

    def __init__(self, linearity=True):
        self.slope = np.full((self.HEIGHT, self.WIDTH), 2.0)
        self.slope[1, 3] = self.slope[4, 9] = 300.0
        self.fitMax = np.full((self.HEIGHT, self.WIDTH), 2000.0, dtype=np.float32)
        self.linearity = linearity
        self.calls = []

    def dose(self):
        saturated = self.slope > 100.0
        return Dose(visit=152800, charge=np.zeros(saturated.shape, dtype=np.float32), mask=saturated.copy(),
                    reads=(0, 9), estimator="cds", frame=7.00762, saturated=saturated)

    def getNumReads(self):
        return self.N_READ

    def getNirRead(self, readNum):
        self.calls.append(("read", readNum))
        return afwImage.ImageF(np.asarray(9000.0 + self.slope*(readNum - 1), dtype=np.float32))

    def applyFrame(self, linearity, frame):
        assert linearity is self
        return 1.5*np.asarray(frame), np.zeros(frame.shape, dtype=bool)

    def get(self, datasetType, dataId=None, collections=None):
        self.calls.append((datasetType, dataId["visit"], dataId["spectrograph"], tuple(collections)))
        if datasetType == "h4Linearity" and not self.linearity:
            raise LookupError("no h4Linearity for this visit")
        return [_Amplifier()] if datasetType == "postISRCCD.detector" else self


class ButlerSaturationTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.visit = _visit(152800, NIGHTS[-1], "measured", MJD0)

    def measure(self, butler):
        return ButlerSaturation(butler, 3, rawCollection="raws", calibCollections=("calibs",),
                                applyFrame=butler.applyFrame)(self.visit, butler.dose())

    def testLinearisesALadderOfRawReadsAtTheSaturatedPixels(self):
        butler = _SaturationButler()
        reads = self.measure(butler)
        self.assertEqual((reads.y.tolist(), reads.x.tolist()), ([1, 4], [3, 9]))
        self.assertEqual(reads.reads.tolist(), [1, 2, 4, 8, 9])
        self.assertFloatsAlmostEqual(reads.charge[:, 0], 3.2*1.5*300.0*np.array([1, 2, 4, 8, 9]), rtol=1e-6)
        # 300 ADU a read against a top of 2000 ADU: above it from read 8.
        self.assertEqual(reads.unsaturated[:, 1].tolist(), [True, True, True, False, False])
        self.assertFloatsAlmostEqual(reads.top, np.full(2, 3.2*1.5*2000.0), rtol=1e-6)
        self.assertEqual((reads.nRead, reads.width), (10, 16))
        self.assertIn(("raw", 152800, 3, ("raws",)), butler.calls)
        self.assertIn(("h4Linearity", 152800, 3, ("calibs",)), butler.calls)
        self.assertIn(("postISRCCD.detector", 152800, 3, (self.visit.collection,)), butler.calls)
        self.assertEqual([c[1] for c in butler.calls if c[0] == "read"], [1, 2, 3, 5, 9, 10])

    def testWithoutALinearityCalibThereIsNoBound(self):
        self.assertIsNone(self.measure(_SaturationButler(linearity=False)))

    def testOnlyMeasuredVisitsHaveRawReadsToBound(self):
        butler = _SaturationButler()
        dark = _visit(152800, NIGHTS[-1], "dark", MJD0, obsType="dark")
        with self.assertRaises(ValueError):
            ButlerSaturation(butler, 3)(dark, butler.dose())


class ParseArgsTestCase(lsst.utils.tests.TestCase):
    def testDefaults(self):
        args = parseArgs(["--history", "events-n2.csv", "--spectrograph", "2", "--model-tag", "m",
                          "--dose-tag", "d"])
        self.assertEqual((args.history, args.spectrograph, args.modelTag, args.doseTag),
                         ("events-n2.csv", 2, "m", "d"))
        self.assertEqual(args.threads, 8)            # the most a night-time job may use
        self.assertEqual(args.statesFor, [])
        self.assertIsNone(args.visits)
        self.assertFalse(args.resume)
        self.assertFalse(args.lossless)
        self.assertEqual(args.readZero, "flux")
        self.assertEqual(args.onsetReads, 9)
        self.assertEqual(args.repo, "/work/datastore")
        self.assertEqual(args.saturated, "bound")
        self.assertEqual(args.calib, "PFS/defaults")

    def testStatesFor(self):
        args = parseArgs(["--history", "h", "--spectrograph", "1", "--model-tag", "m", "--dose-tag", "d",
                          "--states-for", "20261101", "20261102", "--threads", "4", "--resume",
                          "--visits", "152800", "152801", "--lossless", "--read-zero", "header",
                          "--onset-reads", "6", "--saturated", "masked", "--calib", "u/cpl/calib"])
        self.assertEqual((args.saturated, args.calib), ("masked", "u/cpl/calib"))
        self.assertTrue(args.lossless)
        self.assertEqual((args.readZero, args.onsetReads), ("header", 6))
        self.assertEqual(args.statesFor, [20261101, 20261102])
        self.assertEqual(args.visits, [152800, 152801])
        self.assertEqual(args.threads, 4)
        self.assertTrue(args.resume)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
