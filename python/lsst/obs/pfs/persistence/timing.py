"""When a ramp ran on its camera's clock.

The H4 ASIC clocks frames continuously, so every ramp's read 0 starts on the
camera's frame grid ``t0 + k*frame`` (integer ``k``), whatever the ramp's type.
A dark's ``MJD-STR`` is its read-0 start, so a night's darks fix the grid and
refine the frame (`FrameGrid.fit`); the four cameras' grids have their own
phases, and their frames differ by a few tens of microseconds.

Science, arc and most flat headers carry instead one ``MJD-STR`` shared by
every camera: a stamp a fixed time after the last camera's ramp started (all
four start at their next grid point after one command, so within a frame of
each other). Each camera's read 0 is then its latest grid point at or before
the stamp less a little under that time (`HeaderTiming`), and the light starts
a type-dependent delay after the stamp. A header whose ``MJD-STR`` matches no
other camera's is that camera's own read-0 start, as a dark's is.

That header rule is a frame late when a stamp falls more than a frame after
the camera's read 0 (5 of 356 science camera-visits on 20260905 and 20261101).
A science stamp is the start of the shutter's opening to 1 ms, so where the
light of a measured science visit starts in its own first reads
(`~lsst.obs.pfs.persistence.onset`) picks the grid point without doubt: read 0
is the grid point nearest the stamp plus the light's delay less the fitted
onset. Lamps are not timed by the stamp, so arcs and flats keep the header
rule, as does a science visit whose fit is poor or lands off the grid.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np

from ..raw import trueFrameTime
from .historyFile import HistoryVisit
from .onset import Onset
from .state import SECONDS_PER_DAY

__all__ = ("FrameGrid", "HeaderTiming", "STAMP_AFTER_READ_ZERO", "LIGHT_DELAYS", "ONSET_TOLERANCE",
           "MAX_ONSET_RMS")

#: Seconds subtracted from a shared stamp before taking a camera's latest grid
#: point: a little under the stamp's distance from the last camera's read 0
#: (11.2 +- 0.4 s to the light for science). Measured from first-read flux on
#: every measured visit of 20261101, four cameras: 235/236 science camera-visits
#: right for any value in 9.95-10.44 s (the miss is a stamp 1.4 s late).
STAMP_AFTER_READ_ZERO = 10.2

#: Seconds from a shared stamp to the start of the light, by ``DATA-TYP``
#: (medians on 20261101; the shutter starts opening 0.05-0.12 s after the stamp
#: and takes ~0.4 s).
LIGHT_DELAYS = {"object": 0.39, "comparison": 0.20, "flat": 2.72}

#: ``DATA-TYP`` of the ramps whose light the stamp times (the shutter).
_SHUTTER_TIMED = "object"

#: The furthest, s, a fitted onset may put the light from where a grid point
#: and the stamp put it, and still pick that grid point. Fits on 20260905 and
#: 20261101 lie within 0.4 s (the shutter's opening); the one poor fit is 2.0 s
#: out, and the next grid point 7.0 s.
ONSET_TOLERANCE = 1.0

#: The largest residual of an onset fit, as a fraction of its plateau, that
#: picks a grid point (science fits: 0.02-0.17).
MAX_ONSET_RMS = 0.3

#: Stamps of one visit closer than this (s) are one shared stamp.
_SHARED = 0.05
#: A camera's own read-0 stamp lies this close (s) to its grid.
_ON_GRID = 0.2

#: Frames by which a time may fall short of a grid point and still be on it
#: (float MJDs carry ~1 us).
_ON_POINT = 1.0e-6


@dataclass(frozen=True)
class FrameGrid:
    """A camera's frame grid: read-0 starts at ``t0 + k*frame``.

    Attributes
    ----------
    t0 : `float`
        MJD of one grid point.
    frame : `float`
        Seconds per frame.
    """

    t0: float
    frame: float

    def _frames(self, mjd: float) -> float:
        return (mjd - self.t0)*SECONDS_PER_DAY/self.frame

    def floor(self, mjd: float) -> float:
        """MJD of the latest grid point at or before ``mjd``."""
        return self.t0 + np.floor(self._frames(mjd) + _ON_POINT)*self.frame/SECONDS_PER_DAY

    def phase(self, mjd: float) -> float:
        """Frames since the latest grid point at or before ``mjd``, in [0, 1)."""
        frames = self._frames(mjd)
        return max(frames - np.floor(frames + _ON_POINT), 0.0)

    def nearest(self, mjd: float) -> float:
        """MJD of the grid point nearest ``mjd``."""
        return self.t0 + np.round(self._frames(mjd))*self.frame/SECONDS_PER_DAY

    def offset(self, mjd: float) -> float:
        """Seconds from the nearest grid point to ``mjd`` (positive after it)."""
        frames = self._frames(mjd)
        return (frames - np.round(frames))*self.frame

    @classmethod
    def fit(cls, readZeros: Sequence[float], frame: float, tolerance: float = 0.2) -> "FrameGrid":
        """The grid through ramps' read-0 starts (e.g. a night's darks' ``MJD-STR``).

        Parameters
        ----------
        readZeros : sequence of `float`
            MJDs of read-0 starts, at least two.
        frame : `float`
            Starting frame, s (the true frame of their headers); refined.
        tolerance : `float`
            The largest offset, s, of a read-0 start from the fitted grid.

        Raises
        ------
        ValueError
            If there are fewer than two starts, or one is further than
            ``tolerance`` from the grid.
        """
        times = np.sort(np.asarray(readZeros, dtype=float))
        if times.size < 2:
            raise ValueError(f"a frame grid needs at least two read-0 starts, got {times.size}")
        seconds = (times - times[0])*SECONDS_PER_DAY
        start = 0.0
        for _ in range(3):
            counts = np.round((seconds - start)/frame)
            design = np.vstack([np.ones_like(counts), counts]).T
            (start, frame), *_ = np.linalg.lstsq(design, seconds, rcond=None)
        residuals = seconds - (start + counts*frame)
        worst = int(np.argmax(np.abs(residuals)))
        if abs(residuals[worst]) > tolerance:
            raise ValueError(f"the read-0 start at MJD {times[worst]:.8f} is {residuals[worst]:+.3f} s "
                             f"off the grid fitted to {times.size} starts (tolerance {tolerance} s)")
        return cls(t0=times[0] + start/SECONDS_PER_DAY, frame=float(frame))


class HeaderTiming:
    """Read 0 and the light of a camera's read-out ramps, from raw headers and frame grids.

    A `~lsst.obs.pfs.persistence.historyFile.VisitTiming`.

    Parameters
    ----------
    history : sequence of `HistoryVisit`
        The camera's history: its darks fix each night's grid.
    spectrograph : `int`
        The camera.
    headers : callable
        ``headers(visit, spectrograph)`` gives that camera's raw header (a
        mapping with ``MJD-STR``, ``DATA-TYP`` and the frame cards), or `None`
        if it has no raw.
    stampAfterReadZero : `float`
        Seconds subtracted from a shared stamp before taking the latest grid
        point.
    lightDelays : `dict` [`str`, `float`]
        Seconds from a shared stamp to the light, by lower-case ``DATA-TYP``.
    margin : `float`
        A visit whose stamp less ``stampAfterReadZero`` is closer than this
        (s) to a grid point of the camera is listed in `ambiguous`: its read
        0 may be a frame off.
    onsets : callable, optional
        ``onsets(visit)`` gives the `~lsst.obs.pfs.persistence.onset.Onset`
        fitted to a measured `HistoryVisit`'s first reads on this camera, or
        `None` if it has none. Asked for measured science visits only;
        without it every shared stamp takes the header rule.
    onsetTolerance : `float`
        The furthest, s, a fitted onset may put the light from where a grid
        point and the stamp put it, and still pick that grid point.
    maxOnsetRms : `float`
        The largest residual of an onset fit, as a fraction of its plateau,
        that picks a grid point.

    Attributes
    ----------
    ambiguous : `list` [`int`]
        Visits whose read 0, from the header rule, may be a frame off.
    borrowed : `dict` [`int`, `list` [`int`]]
        Nights whose grid came from other nights' darks, and those nights.
    sources : `dict` [`int`, `dict`]
        Where each visit's read 0 came from, once asked for. ``source`` is
        ``stamp`` (the camera's own ``MJD-STR``), ``header`` (the header
        rule) or ``flux`` (the grid point the fitted onset picks). A
        ``flux`` entry has ``on`` (the onset, frames after read 0),
        ``offGrid`` (s from where the stamp puts the light to where the fit
        does) and ``framesFromHeader`` (frames from the header rule's read 0
        to this one). A ``header`` entry of a visit that was fitted, or
        should have been, has the ``reason`` the fit was not used.
    """

    def __init__(self, history: Sequence[HistoryVisit], spectrograph: int,
                 headers: Callable[[int, int], Optional[Mapping]],
                 stampAfterReadZero: float = STAMP_AFTER_READ_ZERO,
                 lightDelays: Mapping[str, float] = LIGHT_DELAYS, margin: float = 0.3,
                 onsets: Optional[Callable[[HistoryVisit], Optional[Onset]]] = None,
                 onsetTolerance: float = ONSET_TOLERANCE, maxOnsetRms: float = MAX_ONSET_RMS):
        self.history = list(history)
        self.spectrograph = spectrograph
        self.headers = headers
        self.stampAfterReadZero = stampAfterReadZero
        self.lightDelays = dict(lightDelays)
        self.margin = margin
        self.onsets = onsets
        self.onsetTolerance = onsetTolerance
        self.maxOnsetRms = maxOnsetRms
        self.ambiguous: List[int] = []
        self.borrowed: Dict[int, List[int]] = {}
        self.sources: Dict[int, Dict[str, object]] = {}
        self._grids: Dict[int, FrameGrid] = {}
        self._darks: Optional[Dict[int, List[Tuple[float, float]]]] = None
        self._readZeros: Dict[int, float] = {}

    def _darkStarts(self) -> Dict[int, List[Tuple[float, float]]]:
        """(MJD-STR, true frame) of this camera's read-out darks, by night."""
        if self._darks is None:
            self._darks = {}
            for visit in self.history:
                if visit.obsType != "dark" or not visit.readOnN:
                    continue
                header = self.headers(visit.visit, self.spectrograph)
                if header is not None:
                    self._darks.setdefault(visit.dayObs, []).append(
                        (float(header["MJD-STR"]), trueFrameTime(header, f"visit {visit.visit}")))
        return self._darks

    def grid(self, dayObs: int) -> FrameGrid:
        """This camera's frame grid on ``dayObs``.

        From the night's darks; a night with fewer than two takes the grid
        from its nearest nights with darks, before and after it together (the
        frame clock runs on across nights), or the nearer of them alone if the
        two do not lie on one grid. `borrowed` records the nights used.

        Raises
        ------
        ValueError
            If no night, or pair of nights, gives a grid.
        """
        if dayObs in self._grids:
            return self._grids[dayObs]
        darks = self._darkStarts()
        own = darks.get(dayObs, [])
        if len(own) >= 2:
            self._grids[dayObs] = FrameGrid.fit([t for t, _ in own], own[-1][1])
            return self._grids[dayObs]
        times = [v.start for v in self.history if v.dayObs == dayObs]
        reference = float(np.median(times)) if times else None
        sides = [night for night in (max((d for d in darks if d < dayObs), default=None),
                                     min((d for d in darks if d > dayObs), default=None))
                 if night is not None]
        if reference is not None:
            sides.sort(key=lambda night: min(abs(t - reference) for t, _ in darks[night]))
        mine = [dayObs] if own else []
        for nights in [mine + sides] + [mine + [night] for night in sides]:
            starts = [start for night in nights for start in darks[night]]
            if len(starts) < 2:
                continue
            try:
                grid = FrameGrid.fit([t for t, _ in starts], starts[-1][1])
            except ValueError:
                continue
            self._grids[dayObs] = grid
            self.borrowed[dayObs] = sorted(set(nights) - {dayObs})
            return grid
        raise ValueError(f"day_obs {dayObs}: no frame grid for n{self.spectrograph} from this night's "
                         f"{len(own)} dark(s) or its neighbours'")

    def _stamps(self, visit: HistoryVisit) -> Tuple[float, Optional[float]]:
        """(this camera's MJD-STR, the stamp shared by the other cameras or `None`)."""
        header = self.headers(visit.visit, self.spectrograph)
        if header is None:
            raise ValueError(f"visit {visit.visit} has no raw on n{self.spectrograph}")
        own = float(header["MJD-STR"])
        others = []
        for spectrograph in (1, 2, 3, 4):
            if spectrograph != self.spectrograph:
                other = self.headers(visit.visit, spectrograph)
                if other is not None:
                    others.append(float(other["MJD-STR"]))
        for i, stamp in enumerate(others):
            matches = [o for o in [own] + others[:i] + others[i + 1:]
                       if abs(o - stamp)*SECONDS_PER_DAY < _SHARED]
            if matches:
                return own, stamp
        return own, None

    def _isOwn(self, visit: HistoryVisit, own: float, shared: Optional[float]) -> bool:
        if shared is not None:
            return abs(own - shared)*SECONDS_PER_DAY >= _SHARED
        return abs(self.grid(visit.dayObs).offset(own)) < _ON_GRID

    def readZero(self, visit: HistoryVisit) -> float:
        """MJD of the start of ``visit``'s read 0 on this camera."""
        if visit.visit not in self._readZeros:
            self._readZeros[visit.visit] = self._readZero(visit)
        return self._readZeros[visit.visit]

    def _readZero(self, visit: HistoryVisit) -> float:
        own, shared = self._stamps(visit)
        if self._isOwn(visit, own, shared):
            self.sources[visit.visit] = {"source": "stamp"}
            return own
        grid = self.grid(visit.dayObs)
        target = own - self.stampAfterReadZero/SECONDS_PER_DAY
        header = grid.floor(target)
        source: Dict[str, object] = {"source": "header"}
        if self.onsets is not None and visit.role == "measured" and self._kind(visit) == _SHUTTER_TIMED:
            fitted = self._fromFlux(visit, own, grid)
            if isinstance(fitted, str):
                source["reason"] = fitted
            else:
                read0, on, offGrid = fitted
                frames = int(np.round((read0 - header)*SECONDS_PER_DAY/grid.frame))
                self.sources[visit.visit] = {"source": "flux", "on": round(float(on), 4),
                                             "offGrid": round(float(offGrid), 4),
                                             "framesFromHeader": frames}
                return read0
        self.sources[visit.visit] = source
        clearance = (target - header)*SECONDS_PER_DAY
        if min(clearance, grid.frame - clearance) < self.margin and visit.visit not in self.ambiguous:
            self.ambiguous.append(visit.visit)
        return header

    def _kind(self, visit: HistoryVisit) -> str:
        header = self.headers(visit.visit, self.spectrograph)
        return str(header.get("DATA-TYP", "")).strip().lower()

    def _fromFlux(self, visit: HistoryVisit, stamp: float, grid: FrameGrid):
        """(read 0, onset in frames, s off the grid) from the visit's onset, or why not."""
        onset = self.onsets(visit)
        if onset is None:
            return "no onset could be fitted"
        if not onset.plateau > 0.0 or onset.rms > self.maxOnsetRms*onset.plateau:
            return (f"the onset fit's rms is {onset.rms:.2f} ADU on a plateau of {onset.plateau:.2f} "
                    f"(limit {self.maxOnsetRms} of it)")
        light = stamp + self.lightDelays[_SHUTTER_TIMED]/SECONDS_PER_DAY
        read0 = grid.nearest(light - onset.on*grid.frame/SECONDS_PER_DAY)
        offGrid = (read0 - light)*SECONDS_PER_DAY + onset.on*grid.frame
        if abs(offGrid) > self.onsetTolerance:
            return (f"the fitted onset puts the light {offGrid:+.2f} s off the grid "
                    f"(tolerance {self.onsetTolerance} s)")
        return read0, onset.on, offGrid

    def record(self, visit: Optional[int] = None) -> Dict[str, object]:
        """Where the read 0s asked for so far came from, for a state's provenance.

        Parameters
        ----------
        visit : `int`, optional
            A visit whose own entry of `sources` to include, as ``visit``.

        Returns
        -------
        record : `dict`
            ``counts`` of visits by source; ``moved``, the frames from the
            header rule's read 0 for each visit the flux put elsewhere;
            ``notFitted``, the reason for each science visit left to the
            header rule; and the rule's parameters.
        """
        counts: Dict[str, int] = {}
        for source in self.sources.values():
            counts[source["source"]] = counts.get(source["source"], 0) + 1
        record: Dict[str, object] = {
            "counts": counts,
            "moved": {str(v): s["framesFromHeader"] for v, s in sorted(self.sources.items())
                      if s.get("framesFromHeader", 0) != 0},
            "notFitted": {str(v): s["reason"] for v, s in sorted(self.sources.items()) if "reason" in s},
            "flux": self.onsets is not None,
            "onsetTolerance": self.onsetTolerance,
            "maxOnsetRms": self.maxOnsetRms,
        }
        if visit is not None:
            record["visit"] = self.sources[visit]
        return record

    def illumination(self, visit: HistoryVisit) -> Tuple[float, float]:
        """(MJD the light starts, seconds of light).

        The light starts the type's delay after the shared stamp and lasts the
        lamp time, or the exposure time of an exposure without one (the shutter).
        """
        own, shared = self._stamps(visit)
        stamp = shared if shared is not None else own
        kind = self._kind(visit)
        if kind not in self.lightDelays:
            raise ValueError(f"visit {visit.visit}: no light delay for DATA-TYP {kind!r}")
        if self._isOwn(visit, own, shared) and shared is None:
            stamp = own + self.stampAfterReadZero/SECONDS_PER_DAY
        start = max(stamp + self.lightDelays[kind]/SECONDS_PER_DAY, self.readZero(visit))
        return start, visit.lightSeconds
