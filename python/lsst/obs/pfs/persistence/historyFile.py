"""A detector's history as an event list, and the engine events each visit gives.

Data + Eval write one CSV per camera (``events-n<d>.csv``): every visit in
time order, with columns ``visit day_obs type lamps lampKey seq start end
exptime lampTime onN role collection template scale note``. ``start`` and
``end`` are the registry timespan in UTC MJD seconds; ``lampTime`` is the
seconds of lamp light (or the exposure time); ``onN`` is 1 when n read the
visit out. Each visit's role says what it does to the traps:

=============  ================================================================
``interrupt``  a warm-up end: the state is zero from this ramp's read 0
``measured``   a dose: the ``postISRCCD`` in ``collection``
``templated``  hidden lamp light: ``template``'s dose times the lamp-time ratio,
               at the camera's idle efficiency (``scale`` is their product)
``zero``       a zero dose (hidden on-sky, or a lamp that did not fire)
``undosed``    read out, but its light was not measured: a zero dose
``dark``,      a ramp without light: a reset
``bias``
``test``       a reset if n read it
``excluded``   left out (cooling transients, short tests, ramps with no n raw)
=============  ================================================================

`readHistory` checks the list against the exclusions table. `HistoryEvents`
gives each visit's events, reading doses only for the visits that need them,
so a night can be carried forward one visit at a time. A read-out ramp takes
its read 0 and illumination window from a `VisitTiming`; a hidden exposure
takes its window from the registry.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from typing import Callable, Dict, Iterator, List, Optional, Protocol, Sequence, Tuple

from . import exclusions
from .dose import IDLE_EFFICIENCY, Dose
from .engine import Event, Exposure, Interrupt, Reset
from .state import SECONDS_PER_DAY

__all__ = ("HISTORY_ROLES", "HistoryVisit", "VisitTiming", "readHistory", "HistoryEvents")

HISTORY_ROLES = ("interrupt", "measured", "templated", "zero", "undosed", "excluded", "dark", "bias",
                 "test")

#: How far a templated visit's ``scale`` may be from the lamp-time ratio times
#: the idle efficiency: the CSV writes it to five decimals.
_SCALE_TOLERANCE = 1.0e-5


@dataclass(frozen=True)
class HistoryVisit:
    """One visit of a detector's history.

    Attributes
    ----------
    visit : `int`
    dayObs : `int`
    obsType : `str`
    lamps, lampKey : `str`
    start, end : `float`
        Registry timespan, MJD.
    exptime, lampTime : `float`
        Seconds.
    readOnN : `bool`
        Whether n read this visit out.
    role : `str`
        One of `HISTORY_ROLES`.
    collection : `str` or `None`
        The run holding a measured visit's ``postISRCCD``.
    template : `int` or `None`
        The measured visit a templated one copies.
    scale : `float` or `None`
        A templated visit's dose relative to its template's.
    note : `str`
    """

    visit: int
    dayObs: int
    obsType: str
    lamps: str
    lampKey: str
    start: float
    end: float
    exptime: float
    lampTime: float
    readOnN: bool
    role: str
    collection: Optional[str]
    template: Optional[int]
    scale: Optional[float]
    note: str

    @property
    def lightSeconds(self) -> float:
        """Seconds of light: the lamp time, or the exposure time when there is none."""
        return self.lampTime if self.lampTime > 0.0 else self.exptime


class VisitTiming(Protocol):
    """When a read-out ramp ran on its camera's clock."""

    def readZero(self, visit: HistoryVisit) -> float:
        """MJD at which the ramp's read 0 starts."""

    def illumination(self, visit: HistoryVisit) -> Tuple[float, float]:
        """(MJD the light starts, seconds of light)."""


def _float(text: str) -> float:
    return float(text) if text.strip() else 0.0


def _optional(text: str, kind):
    return kind(text) if text.strip() else None


def _parse(row: Dict[str, str]) -> HistoryVisit:
    return HistoryVisit(
        visit=int(row["visit"]), dayObs=int(row["day_obs"]), obsType=row["type"], lamps=row["lamps"],
        lampKey=row["lampKey"], start=float(row["start"])/SECONDS_PER_DAY,
        end=float(row["end"])/SECONDS_PER_DAY, exptime=_float(row["exptime"]),
        lampTime=_float(row["lampTime"]), readOnN=bool(int(row["onN"])), role=row["role"],
        collection=_optional(row["collection"], str), template=_optional(row["template"], int),
        scale=_optional(row["scale"], float), note=row["note"],
    )


def readHistory(path: str, spectrograph: int) -> List[HistoryVisit]:
    """Read a camera's event list and check it against the exclusions table.

    Raises
    ------
    ValueError
        If a role is unknown, the visits are not in time order, a visit the
        exclusions table skips is not ``excluded``, an unread one is not
        hidden, an interrupt is not at a warm-up end, a measured visit names
        no collection, or a templated one names no measured template or scale.
    """
    with open(path, newline="") as fd:
        history = [_parse(row) for row in csv.DictReader(fd)]
    byVisit = {visit.visit: visit for visit in history}
    warmUpEnds = exclusions.warmUpEnds(spectrograph)
    for previous, visit in zip([None] + history[:-1], history):
        where = f"{path}: visit {visit.visit}"
        if visit.role not in HISTORY_ROLES:
            raise ValueError(f"{where}: unknown role {visit.role!r}")
        if previous is not None and visit.start < previous.start:
            raise ValueError(f"{where} starts before visit {previous.visit}")
        if exclusions.skip(spectrograph, visit.visit) and visit.role != "excluded":
            raise ValueError(f"{where} is {visit.role} but the exclusions table skips it")
        if exclusions.unread(spectrograph, visit.visit) and (visit.readOnN or visit.role == "measured"):
            raise ValueError(f"{where}: its raw carries no signal (exclusions.unread), so it must be hidden")
        if visit.role == "interrupt" and visit.visit not in warmUpEnds:
            raise ValueError(f"{where}: an interrupt must be at a warm-up end {warmUpEnds}")
        if visit.role == "measured" and visit.collection is None:
            raise ValueError(f"{where} is measured but names no collection")
        if visit.role == "templated":
            if visit.template is None or visit.scale is None:
                raise ValueError(f"{where} is templated but names no template or scale")
            template = byVisit.get(visit.template)
            if template is None or template.role != "measured":
                raise ValueError(f"{where}: template {visit.template} is not a measured visit")
    return history


class HistoryEvents:
    """The engine events of each visit of a camera's history.

    Parameters
    ----------
    history : sequence of `HistoryVisit`
        From `readHistory`.
    spectrograph : `int`
        The camera.
    doses : callable
        ``doses(visit)`` gives a measured `HistoryVisit`'s `Dose`.
    timing : `VisitTiming`
        Read 0 and the illumination window of read-out ramps.
    """

    def __init__(self, history: Sequence[HistoryVisit], spectrograph: int,
                 doses: Callable[[HistoryVisit], Dose], timing: VisitTiming):
        self.history = list(history)
        self.spectrograph = spectrograph
        self.doses = doses
        self.timing = timing
        self.clipped: List[Tuple[int, float]] = []
        self._byVisit = {visit.visit: visit for visit in self.history}

    def __iter__(self) -> Iterator[Tuple[HistoryVisit, List[Event]]]:
        """Each visit and its events, in time order.

        A hidden exposure is timed by the registry, good to a few seconds,
        while the next read-out ramp's read 0 is on the camera's clock; one
        that would run into the next visit's first event ends there instead,
        and is listed in `clipped` with the seconds taken off.
        """
        visits = iter(self.history)
        current = next(visits, None)
        events = self.events(current) if current is not None else []
        while current is not None:
            following = next(visits, None)
            nextEvents = self.events(following) if following is not None else []
            if nextEvents:
                self._clip(current, events, min(e.time for e in nextEvents))
            yield current, events
            current, events = following, nextEvents

    def events(self, visit: HistoryVisit) -> List[Event]:
        """The events ``visit`` gives, in time order."""
        events: List[Event] = []
        if exclusions.leaked(visit.visit):
            events.append(Interrupt(visit.start, "leak"))
        role = visit.role
        if role == "excluded" or (role == "test" and not visit.readOnN):
            return events
        if role in ("templated", "zero") and not visit.readOnN:
            return events + [self._hidden(visit)]

        read0 = self.timing.readZero(visit)
        if role == "interrupt":
            events.append(Interrupt(read0, "warmup"))
        events.append(Reset(read0))
        if role == "measured":
            events.append(self._measured(visit, read0))
        elif role in ("undosed", "zero"):
            start, _ = self.timing.illumination(visit)
            events.append(Exposure(visit.visit, start, visit.lightSeconds, None, "zero"))
        elif role == "templated":
            raise ValueError(f"visit {visit.visit} is templated but n read it out")
        return events

    def _clip(self, visit: HistoryVisit, events: List[Event], limit: float) -> None:
        for i, event in enumerate(events):
            if not isinstance(event, Exposure) or event.ramp is not None or visit.readOnN:
                continue
            end = event.start + event.duration/SECONDS_PER_DAY
            if end > limit:
                kept = max((limit - event.start)*SECONDS_PER_DAY, 0.0)
                events[i] = Exposure(event.visit, event.start, kept, event.charge, event.source,
                                     event.efficiency, mask=event.mask)
                self.clipped.append((visit.visit, event.duration - kept))

    def _measured(self, visit: HistoryVisit, read0: float) -> Exposure:
        dose = self.doses(visit)
        if dose.visit != visit.visit:
            raise ValueError(f"asked for the dose of visit {visit.visit}, got visit {dose.visit}'s")
        start, duration = self.timing.illumination(visit)
        return Exposure(visit.visit, start, duration, dose.charge, "measured", 1.0,
                        ramp=dose.ramp(read0), mask=dose.mask)

    def _hidden(self, visit: HistoryVisit) -> Exposure:
        efficiency = IDLE_EFFICIENCY[self.spectrograph]
        if visit.role == "zero":
            return Exposure(visit.visit, visit.start, visit.lightSeconds, None, "zero", efficiency)
        template = self._byVisit[visit.template]
        ratio = visit.lampTime/template.lampTime
        if abs(ratio*efficiency - visit.scale) > _SCALE_TOLERANCE:
            raise ValueError(f"visit {visit.visit}: scale {visit.scale} is not the lamp-time ratio "
                             f"{ratio:.6f} times the idle efficiency {efficiency}")
        dose = self.doses(template).scaled(ratio)
        return Exposure(visit.visit, visit.start, visit.lampTime, dose.charge, "templated", efficiency,
                        mask=dose.mask)

    def summary(self) -> Dict[str, object]:
        """Visits and seconds of light by role, their fractions, and the undosed visits.

        ``zero`` counts the zero-dose role (hidden sky, lamps that did not
        fire); ``undosed`` the read-out visits whose light was not measured,
        which the engine also integrates as zero doses.
        """
        roles = ("measured", "templated", "zero", "undosed")
        summary: Dict[str, object] = {}
        for role in roles:
            visits = [visit for visit in self.history if visit.role == role]
            summary[role] = {"visits": len(visits), "seconds": sum(v.lightSeconds for v in visits)}
        total = sum(summary[role]["seconds"] for role in roles)
        for role in ("templated", "zero", "undosed"):
            summary[f"{role}Fraction"] = summary[role]["seconds"]/total if total else 0.0
        summary["undosedVisits"] = [visit.visit for visit in self.history if visit.role == "undosed"]
        return summary
