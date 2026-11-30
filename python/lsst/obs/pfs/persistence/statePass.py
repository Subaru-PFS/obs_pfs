"""The state pass: a detector's history carried through the engine, night by night.

`runStatePass` is bookkeeping around `PersistenceTask.advance`. For each visit
of a `HistoryEvents` in time order it carries the state to the visit's events;
for a read-out ramp of a night asked for, it first writes the state at the
start of the ramp's read 0 (before its reset and its own light: the state ISR
corrects that ramp from). At the end of every night it writes a checkpoint, the
state after the night's last visit, from which a later pass resumes. The states
are those of one `advance` over the whole history, to float rounding.

`ButlerDoses`, `RawHeaders`, `ButlerOnsetFit` and `ButlerSaturation` read doses,
raw headers, first raw reads and the raw reads at saturated pixels from a
butler (read-only) for the command-line state pass, `main`
(``bin.src/persistenceState.py``). `StoredOnsets` and `StoredSaturation` keep
each fitted light onset and each visit's saturated-pixel reads in the store,
so a visit's raw is read once for each. Every state and checkpoint counts, by
visit, the saturated pixels dosed with a lower bound among the visits it
holds (its provenance's ``saturation``).
"""

from __future__ import annotations

import argparse
import logging
import os
import sys
from collections import OrderedDict
from typing import Callable, Collection, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np

from .dose import MAX_FILL_GAP, Dose
from .engine import Event, Exposure, Interrupt, Reset
from .historyFile import HistoryEvents, HistoryVisit, readHistory
from .io import STATE_STEP
from .onset import DIRTY_PLANES, ONSET_READS, Onset, measureOnset
from .saturation import SaturationReads, measureSaturation
from .state import SECONDS_PER_DAY, PersistenceState
from .store import PersistenceStore
from .task import PersistenceConfig, PersistenceTask
from .timing import HeaderTiming

__all__ = ("ButlerDoses", "RawHeaders", "ButlerOnsetFit", "StoredOnsets", "ButlerSaturation",
           "StoredSaturation", "initialState", "runStatePass", "parseArgs", "main")

#: Days by which an event may precede the state and still be at its time.
_TOLERANCE = 1.0e-9


class ButlerDoses:
    """The doses of measured visits: each one's n ``postISRCCD`` in the run its history names.

    Parameters
    ----------
    butler : `lsst.daf.butler.Butler`
        Read from only.
    spectrograph : `int`
        The camera.
    cacheSize : `int`
        Doses kept: a templated visit reuses its template's, often several
        times in a row.
    """

    def __init__(self, butler, spectrograph: int, cacheSize: int = 4):
        self.butler = butler
        self.spectrograph = spectrograph
        self.cacheSize = cacheSize
        self._cache: "OrderedDict[Tuple[int, str], Dose]" = OrderedDict()

    def __call__(self, visit: HistoryVisit) -> Dose:
        if visit.role != "measured" or visit.collection is None:
            raise ValueError(f"visit {visit.visit} is {visit.role}: only measured visits have doses")
        key = (visit.visit, visit.collection)
        if key in self._cache:
            self._cache.move_to_end(key)
            return self._cache[key]
        dataId = dict(instrument="PFS", visit=visit.visit, arm="n", spectrograph=self.spectrograph)
        dose = Dose.fromExposure(self.butler.get("postISRCCD", dataId=dataId,
                                                 collections=[visit.collection]))
        self._cache[key] = dose
        while len(self._cache) > self.cacheSize:
            self._cache.popitem(last=False)
        return dose


class RawHeaders:
    """Raw n headers by (visit, spectrograph), each read once; `None` where there is no raw.

    Parameters
    ----------
    butler : `lsst.daf.butler.Butler`
        Read from only.
    collection : `str`
        The raw collection.
    """

    def __init__(self, butler, collection: str = "PFS/raw/sps"):
        self.butler = butler
        self.collection = collection
        self._headers: Dict[Tuple[int, int], Optional[Mapping]] = {}

    def __call__(self, visit: int, spectrograph: int) -> Optional[Mapping]:
        key = (visit, spectrograph)
        if key not in self._headers:
            dataId = dict(instrument="PFS", visit=visit, arm="n", spectrograph=spectrograph)
            try:
                self._headers[key] = self.butler.get("raw.metadata", dataId=dataId,
                                                     collections=[self.collection])
            except LookupError:
                self._headers[key] = None
        return self._headers[key]


class ButlerOnsetFit:
    """Fits the light onset of a measured visit from its first raw reads.

    The lit pixels come from the visit's n ``postISRCCD`` in the run its
    history names, clear of `~lsst.obs.pfs.persistence.onset.DIRTY_PLANES`.

    Parameters
    ----------
    butler : `lsst.daf.butler.Butler`
        Read from only.
    spectrograph : `int`
        The camera.
    rawCollection : `str`
        The raw collection.
    nReads : `int`
        Reads fitted, from read 0 (fewer if the ramp is shorter).
    """

    def __init__(self, butler, spectrograph: int, rawCollection: str = "PFS/raw/sps",
                 nReads: int = ONSET_READS):
        self.butler = butler
        self.spectrograph = spectrograph
        self.rawCollection = rawCollection
        self.nReads = nReads

    def __call__(self, visit: HistoryVisit) -> Optional[Onset]:
        if visit.role != "measured" or visit.collection is None:
            raise ValueError(f"visit {visit.visit} is {visit.role}: only measured visits have a reduced "
                             "image to choose lit pixels from")
        dataId = dict(instrument="PFS", visit=visit.visit, arm="n", spectrograph=self.spectrograph)
        raw = self.butler.get("raw", dataId=dataId, collections=[self.rawCollection])
        count = min(self.nReads, raw.getNumReads())
        reads = np.array([raw.getNirRead(number).array for number in range(1, count + 1)],
                         dtype=np.float32)
        exposure = self.butler.get("postISRCCD", dataId=dataId, collections=[visit.collection])
        mask = exposure.mask
        dirty = mask.getPlaneBitMask([plane for plane in DIRTY_PLANES if plane in mask.getMaskPlaneDict()])
        return measureOnset(reads, exposure.image.array, (mask.array & dirty) == 0)


class ButlerSaturation:
    """The raw reads at a measured visit's saturated pixels, through a butler.

    A ladder of the visit's raw reads, each less read 0, linearised with the
    camera's ``h4Linearity`` and scaled by the gain of the visit's reduced
    image, at the pixels that image flags as saturated
    (`~lsst.obs.pfs.persistence.saturation.measureSaturation`).

    Parameters
    ----------
    butler : `lsst.daf.butler.Butler`
        Used read-only.
    spectrograph : `int`
        The camera.
    rawCollection : `str`
        Where the raws are.
    calibCollections : sequence of `str`
        Where the linearity calib is.
    applyFrame : callable, optional
        ``applyFrame(linearity, frame)`` gives the linearised frame first;
        `~lsst.obs.pfs.h4Linearity.applyFrame` by default.
    """

    def __init__(self, butler, spectrograph: int, rawCollection: str = "PFS/raw/sps",
                 calibCollections: Sequence[str] = ("PFS/defaults",), applyFrame: Optional[Callable] = None):
        if applyFrame is None:
            from ..h4Linearity import applyFrame
        self.butler = butler
        self.spectrograph = spectrograph
        self.rawCollection = rawCollection
        self.calibCollections = tuple(calibCollections)
        self.applyFrame = applyFrame

    def __call__(self, visit: HistoryVisit, dose: Dose) -> Optional[SaturationReads]:
        """The reads at ``dose``'s saturated pixels; `None` without a linearity calib."""
        if visit.role != "measured" or visit.collection is None:
            raise ValueError(f"visit {visit.visit} is {visit.role}: only measured visits have a reduced "
                             "image whose saturated pixels to bound")
        dataId = dict(instrument="PFS", visit=visit.visit, arm="n", spectrograph=self.spectrograph)
        try:
            linearity = self.butler.get("h4Linearity", dataId=dataId, collections=list(self.calibCollections))
        except LookupError:
            return None
        raw = self.butler.get("raw", dataId=dataId, collections=[self.rawCollection])
        detector = self.butler.get("postISRCCD.detector", dataId=dataId, collections=[visit.collection])
        return measureSaturation(lambda read: raw.getNirRead(read + 1).array, dose.saturated,
                                 linearity.fitMax, lambda frame: self.applyFrame(linearity, frame)[0],
                                 detector[0].getGain(), raw.getNumReads())


class StoredSaturation:
    """Raw reads at saturated pixels from the store, measured and added where it has none.

    Parameters
    ----------
    store : `PersistenceStore`
        Holds each visit's file.
    spectrograph : `int`
        The camera.
    measure : callable
        ``measure(visit, dose)`` gives a measured `HistoryVisit`'s
        `SaturationReads`, or `None`.

    Attributes
    ----------
    measured : `list` [`int`]
        Visits measured by this object, the rest having come from the store.
    """

    def __init__(self, store: PersistenceStore, spectrograph: int,
                 measure: Callable[[HistoryVisit, Dose], Optional[SaturationReads]]):
        self.store = store
        self.spectrograph = spectrograph
        self.measure = measure
        self.measured: List[int] = []

    def __call__(self, visit: HistoryVisit, dose: Dose) -> Optional[SaturationReads]:
        stored = self.store.readSaturation(visit.dayObs, visit.visit, self.spectrograph)
        if stored is not None and stored[1] == visit.collection:
            return stored[0]
        reads = self.measure(visit, dose)
        self.measured.append(visit.visit)
        if reads is not None:
            # A visit that could not be measured is asked for again: its calib may yet arrive.
            self.store.writeSaturation(reads, visit.collection, visit.dayObs, visit.visit, self.spectrograph)
        return reads


class StoredOnsets:
    """Light onsets from the store's tables, fitted and added where a table has none.

    Parameters
    ----------
    store : `PersistenceStore`
        Holds each night's table.
    spectrograph : `int`
        The camera.
    fit : callable
        ``fit(visit)`` gives a measured `HistoryVisit`'s `Onset`, or `None`.

    Attributes
    ----------
    fitted : `list` [`int`]
        Visits fitted by this object, the rest having come from the store.
    """

    def __init__(self, store: PersistenceStore, spectrograph: int,
                 fit: Callable[[HistoryVisit], Optional[Onset]]):
        self.store = store
        self.spectrograph = spectrograph
        self.fit = fit
        self.fitted: List[int] = []
        self._tables: Dict[int, Dict[Tuple[int, str], Optional[Onset]]] = {}

    def __call__(self, visit: HistoryVisit) -> Optional[Onset]:
        if visit.dayObs not in self._tables:
            self._tables[visit.dayObs] = self.store.readOnsets(visit.dayObs, self.spectrograph)
        table = self._tables[visit.dayObs]
        key = (visit.visit, visit.collection)
        if key not in table:
            onset = self.fit(visit)
            self.fitted.append(visit.visit)
            # Another pass may have added rows since this one read the table.
            table.update({**self.store.readOnsets(visit.dayObs, self.spectrograph), **table, key: onset})
            self.store.writeOnsets(table, visit.dayObs, self.spectrograph)
        return table[key]


def _end(events: List[Event]) -> float:
    return max(e.start + e.duration/SECONDS_PER_DAY if isinstance(e, Exposure) else e.time for e in events)


def initialState(history: HistoryEvents, model, modelTag: str, doseTag: str,
                 shape: Tuple[int, int] = (4096, 4096)) -> PersistenceState:
    """The zero state at the read 0 of the history's first visit: a warm-up end, or its start.

    Raises
    ------
    ValueError
        If the history's first visit that is not excluded is not an
        ``interrupt``: a history starts from a known or declared state.
    """
    first = next((v for v in history.history if v.role != "excluded"), None)
    if first is None or first.role != "interrupt":
        raise ValueError(f"the history must start with an interrupt (a warm-up end or its start), not "
                         f"{None if first is None else (first.visit, first.role)}")
    tau = np.asarray(model.tau, dtype=float)
    return PersistenceState(trapped=np.zeros((tau.size,) + tuple(shape), dtype=np.float32), tau=tau,
                            mjd=history.timing.readZero(first), spectrograph=history.spectrograph,
                            modelTag=modelTag, doseTag=doseTag)


def runStatePass(history: HistoryEvents, model, state: PersistenceState, task, store: PersistenceStore,
                 writeStatesFor: Collection[int] = (), visits: Optional[Collection[int]] = None,
                 log: Optional[logging.Logger] = None,
                 readZeroRecord: Optional[Callable[..., Mapping]] = None) -> PersistenceState:
    """Carry ``state`` through ``history``, writing states and checkpoints to ``store``.

    Parameters
    ----------
    history : `HistoryEvents`
        The camera's visits and their events.
    model : `~lsst.obs.pfs.persistence.types.PersistenceModel`
        The model.
    state : `PersistenceState`
        The starting state: `initialState`, or a checkpoint. Visits wholly
        before it are skipped.
    task : `~lsst.obs.pfs.persistence.task.PersistenceTask`
        Carries the state forward (its config sets bands and threads).
    store : `PersistenceStore`
        Where states and checkpoints go.
    writeStatesFor : collection of `int`
        The nights (``day_obs``) whose read-out ramps get a state.
    visits : collection of `int`, optional
        Only these visits of those nights get a state (a state is 805 MB).
    log : `logging.Logger`, optional
        Progress, one line per visit.
    readZeroRecord : callable, optional
        ``readZeroRecord(visit)`` gives where read 0s came from so far, with
        that visit's own source, and ``readZeroRecord()`` the same without
        one (`~lsst.obs.pfs.persistence.timing.HeaderTiming.record`). Each
        state and checkpoint carries it as its provenance's ``readZero``.

    Returns
    -------
    state : `PersistenceState`
        After the history's last visit.
    """
    def countBounded(state: PersistenceState) -> None:
        # Pixels dosed with a lower bound, for the visits this state holds.
        bounded = getattr(history, "boundedPixels", None)
        if getattr(history, "saturation", None) is None or bounded is None:
            return
        held = {integrated.visit for integrated in state.visits}
        record = dict(state.provenance.get("saturation", {}))
        record["boundedPixels"] = {**record.get("boundedPixels", {}),
                                   **{str(visit): count for visit, count in sorted(bounded.items())
                                      if visit in held}}
        state.provenance["saturation"] = record

    def checkpoint(state: PersistenceState, night: int) -> None:
        if readZeroRecord is not None:
            state.provenance["readZero"] = dict(readZeroRecord())
        countBounded(state)
        store.writeCheckpoint(state, night)

    night = None
    for visit, events in history:
        # A visit wholly before the state is one a checkpoint already holds; one that only
        # overlaps it is a timing error, left for `advance` to refuse.
        if not events or (_end(events) <= state.mjd + _TOLERANCE
                          and min(e.time for e in events) < state.mjd - _TOLERANCE):
            continue
        if night is not None and visit.dayObs != night:
            checkpoint(state, night)
        night = visit.dayObs
        resets = [e for e in events if isinstance(e, Reset)]
        if resets and visit.dayObs in writeStatesFor and (visits is None or visit.visit in visits):
            read0 = resets[0].time
            before = [e for e in events
                      if e.time < read0 or (isinstance(e, Interrupt) and e.time <= read0)]
            state = task.advance(state, model, before, read0)
            if readZeroRecord is not None:
                state.provenance["readZero"] = dict(readZeroRecord(visit.visit))
            countBounded(state)
            path = store.writeState(state, visit.dayObs, visit.visit)
            if log is not None:
                log.info("visit %d: state at read 0 written to %s", visit.visit, store.relative(path))
            events = [e for e in events if not any(e is b for b in before)]
        if events:
            state = task.advance(state, model, events, max(_end(events), state.mjd))
        if log is not None:
            log.info("visit %d (%s, day_obs %d) integrated", visit.visit, visit.role, visit.dayObs)
    if night is not None:
        checkpoint(state, night)
    countBounded(state)
    return state


def parseArgs(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """The state pass's command line."""
    parser = argparse.ArgumentParser(
        prog="persistenceState.py",
        description="Carry a detector's persistence state through its history (Data + Eval's "
                    "events-n<d>.csv), writing the state at read 0 of the requested nights' ramps "
                    "and a checkpoint at the end of every night into the engine's store. Numpy's own "
                    "threads add to --threads: cap them (OMP_NUM_THREADS etc.).")
    parser.add_argument("--history", required=True, help="the camera's events CSV")
    parser.add_argument("--spectrograph", type=int, required=True, choices=(1, 2, 3, 4))
    parser.add_argument("--model-tag", dest="modelTag", required=True)
    parser.add_argument("--dose-tag", dest="doseTag", required=True,
                        help="names the reductions the doses come from")
    parser.add_argument("--states-for", dest="statesFor", type=int, nargs="*", default=[],
                        metavar="DAY_OBS", help="nights whose read-out ramps get a state")
    parser.add_argument("--visits", type=int, nargs="*", default=None, metavar="VISIT",
                        help="only these visits of the --states-for nights get a state")
    parser.add_argument("--resume", action="store_true",
                        help="start from the latest checkpoint before the first --states-for night "
                             "instead of from zero at the history's warm-up end")
    parser.add_argument("--store", default=PersistenceConfig().storeRoot, help="the engine's store root")
    parser.add_argument("--lossless", action="store_true",
                        help=f"write states and checkpoints as float32 instead of at the store's "
                             f"{STATE_STEP} e- step")
    parser.add_argument("--read-zero", dest="readZero", choices=("flux", "header"), default="flux",
                        help="flux: a measured science visit's read 0 is the grid point the light in its "
                             "first raw reads picks (fitted once, kept in the store's timing tables); "
                             "header: every read 0 from the header rule")
    parser.add_argument("--onset-reads", dest="onsetReads", type=int, default=ONSET_READS,
                        help="raw reads an onset is fitted to")
    parser.add_argument("--saturated", choices=("bound", "masked"), default="bound",
                        help="bound: a saturated pixel of a measured dose is dosed with a lower bound from "
                             "its raw reads (read once, kept in the store's saturation files); masked: "
                             "it is not dosed")
    parser.add_argument("--calib", default="PFS/defaults",
                        help="collection holding the linearity calib the bounds are linearised with")
    parser.add_argument("--repo", default="/work/datastore", help="butler repository (read only)")
    parser.add_argument("--raw-collection", dest="rawCollection", default="PFS/raw/sps")
    parser.add_argument("--threads", type=int, default=8, help="bands carried forward at once")
    parser.add_argument("--band-rows", dest="bandRows", type=int, default=PersistenceConfig().bandRows)
    parser.add_argument("--log-level", dest="logLevel", default="INFO")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> PersistenceState:
    """Run the state pass from the command line."""
    from lsst.daf.butler import Butler

    args = parseArgs(argv)
    logging.basicConfig(level=args.logLevel, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    log = logging.getLogger("persistenceState")
    butler = Butler(args.repo)
    store = PersistenceStore(args.store, stateStep=None if args.lossless else STATE_STEP)
    history = readHistory(args.history, args.spectrograph)
    onsets = None
    if args.readZero == "flux":
        onsets = StoredOnsets(store, args.spectrograph,
                              ButlerOnsetFit(butler, args.spectrograph, args.rawCollection, args.onsetReads))
    timing = HeaderTiming(history, args.spectrograph, RawHeaders(butler, args.rawCollection), onsets=onsets)
    saturation = None
    if args.saturated == "bound":
        saturation = StoredSaturation(store, args.spectrograph,
                                      ButlerSaturation(butler, args.spectrograph, args.rawCollection,
                                                       (args.calib,)))
    events = HistoryEvents(history, args.spectrograph, ButlerDoses(butler, args.spectrograph), timing,
                           saturation=saturation)
    model = store.readModel(args.modelTag, args.spectrograph)

    config = PersistenceConfig()
    config.storeRoot = args.store
    config.modelTag = args.modelTag
    config.doseTag = args.doseTag
    config.threads = args.threads
    config.bandRows = args.bandRows
    task = PersistenceTask(config=config)

    if args.resume:
        first = min(args.statesFor) if args.statesFor else None
        dayObs = store.latestCheckpoint(args.modelTag, args.doseTag, args.spectrograph, before=first)
        if dayObs is None:
            raise RuntimeError(f"no checkpoint for {args.modelTag}/{args.doseTag} n{args.spectrograph} "
                               f"before {first}")
        state = store.readCheckpoint(args.modelTag, args.doseTag, dayObs, args.spectrograph)
        state.checkpoint = store.relative(store.checkpointPath(args.modelTag, args.doseTag, dayObs,
                                                               args.spectrograph))
        log.info("resuming from %s", state.checkpoint)
    else:
        state = initialState(events, model, args.modelTag, args.doseTag)
    state.provenance.update(
        history=os.path.abspath(args.history), doseSummary=events.summary(),
        timing=dict(stampAfterReadZero=timing.stampAfterReadZero, lightDelays=timing.lightDelays,
                    margin=timing.margin),
        doseFill=dict(maxGap=MAX_FILL_GAP, maxOneOffFraction=events.maxOneOffFraction,
                      staticFrom="the latest measured CDS lamp dose"),
        saturation=dict(mode=args.saturated, calib=args.calib if args.saturated == "bound" else None),
        command=" ".join([os.path.basename(sys.argv[0])] + list(argv if argv is not None else sys.argv[1:])))

    final = runStatePass(events, model, state, task, store, writeStatesFor=args.statesFor,
                         visits=args.visits, log=log, readZeroRecord=timing.record)
    log.info("integrated %d visits; flags set on %d pixels", len(final.visits), int((final.flags != 0).sum()))
    if events.clipped:
        log.info("hidden exposures clipped at the next visit (visit, seconds): %s", events.clipped)
    log.info("static BAD set from lamp doses (visit, fraction): %s",
             [(visit, round(fraction, 5)) for visit, fraction in events.staticFrom])
    if events.filledFractions:
        fractions = np.array([fraction for _, fraction in events.filledFractions])
        worst = events.filledFractions[int(np.argmax(fractions))]
        log.info("dose pixels filled: median %.5f, max %.5f (visit %d) of the frame, over %d doses",
                 np.median(fractions), worst[1], worst[0], len(fractions))
    if saturation is not None:
        log.info("saturated pixels dosed with a lower bound (visit: pixels): %s; visits read from raw in "
                 "this pass: %d", events.boundedPixels, len(saturation.measured))
        unbounded = [visit for visit, count in events.boundedPixels.items() if count == 0]
        if unbounded:
            log.warning("visits whose saturated pixels stay masked (no linearity calib): %s", unbounded)
    if timing.borrowed:
        log.info("nights whose frame grid came from other nights' darks: %s", timing.borrowed)
    record = timing.record()
    log.info("read 0 by source: %s", record["counts"])
    if onsets is not None:
        log.info("onsets fitted in this pass: %d; the rest came from the store", len(onsets.fitted))
    if record["moved"]:
        log.info("read 0 moved from the header rule's by the flux (visit: frames): %s", record["moved"])
    if record["notFitted"]:
        log.warning("science visits left to the header rule: %s", record["notFitted"])
    if timing.ambiguous:
        log.warning("read 0 may be a frame off for visits %s", timing.ambiguous)
    return final
