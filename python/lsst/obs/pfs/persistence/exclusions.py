"""Visits a detector's history leaves out, and the events it must mark.

The table, per camera (spectrograph):

- n2 151243-151286: power-cycled during the 2026-09-28 recovery and flooded
  (wrong bias/reset on power-up), then engineering tests and a 10 K warm-up.
  The warm-up cleared ~96% of the IIS pattern, so n2's history starts again
  at its first post-warm-up dark (151287; `historyReset`).
- 151231-151242 on every camera: failed acquisitions (missing or 1-read); the
  IIS lamp did not fire for the failed flats, so they carry no light.
- 152145 (47 reads) and 152146 (1 read): aborted flash-in-ramp attempts.
- From 2026-10-12 22:00 UTC on-site hardware work was expected to leak light:
  samples from then until the first settled dark after warm-up 2 (152314,
  2026-10-16 12:49:33 UTC) are leak-suspect (`leakSuspect`). Every later dark
  through 152533 (10-30) is flat in the wide gap at -0.001..-0.008 e-/s on all
  four cameras.
- Light leaks seen (`leaked`): 152152 a slight leak; 152162-152169 the real
  leak and its decay; 152183 a blast (n1 especially) with leak-induced
  persistence on n1 through at least 152200; the room light of 2026-10-16
  01:11 UTC, 152284-152287 (n1 ~25 ke- in 152284); the April 2026 stray light,
  141070-141130 (a room light from 2026-04-11 16:29 UTC for 34 h). A leak is an
  unrecorded dose in any history that spans it.
- Warm burn-off (2026-10-14/15, `warm`): 110 K instead of 101 K from 152191 to
  152212 (n2-n4) and to 152222 (n1); it changes the trap state (release
  accelerated 3-13x). Cooling transients, unusable (`skip`): n2/n4
  152213-152215, n3 152213-152217, n1 152223-152225. 152221-152222 are 300 s
  no-lamp test darks (n1 shows extra release there).
- Warm-up 2 (2026-10-16): 111 K on all four, step 152295-152296, warm
  152297-152310; cooling 152311-152313 (n1, n2, n4) and 152311-152315 (n3);
  settled from 152314 (n1, n2, n4) and 152316 (n3).
- 152534, 152592, 152674, 152757 (2026-10-31, 11-01): ``test`` exposures of
  1-2 reads, too short for ISR.
- n4 152673-152683 (2026-10-31): an ASIC fault; every read is mid-scale noise
  with no signal (`unread`): a hidden exposure on n4.
- 152587 on n3 and n4: a dose over the BAD/INTRP guard, its flagged pixels
  checked (a transient in a few channel groups, ordinary signal) and accepted
  as measured (`maskAccepted`).

After a warm-up a history starts again from zero at the first settled visit
(`warmUpEnds`).
"""

from __future__ import annotations

from typing import List, Optional

from .state import SECONDS_PER_DAY

__all__ = ("skip", "warm", "warmUpEnds", "leaked", "leakSuspect", "historyReset", "unread",
           "maskAccepted")

_N2_FLOOD = (151243, 151286)
_FAILED = frozenset(range(151231, 151243)) | {152145, 152146}
_NOLAMP_TEST = frozenset({152221, 152222})
_SHORT_TESTS = frozenset({152534, 152592, 152674, 152757})

#: MJD of 2026-10-12T22:00:00 UTC, from when light may have leaked.
_LEAK_FROM = 5298559200.0/SECONDS_PER_DAY
#: MJD of 2026-10-16T12:49:33 UTC, the start of 152314: the leak-suspect period ends.
_LEAK_END = 5298871773.0/SECONDS_PER_DAY
_LEAKED = frozenset({152152})
_LEAK_RANGES = (
    (141070, 141130),     # the April 2026 stray light
    (152162, 152169),     # the leak of 2026-10-12/13 and its decay (152170-171 clean)
    (152183, 152190),     # the blast of 2026-10-14 and n1's leak tail, up to the warm burn-off
    (152284, 152287),     # the room light of 2026-10-16
)

#: Per camera, (first, last) visits: warm-up 1 at 110 K, warm-up 2 at 111 K (its step included).
_WARM = {1: ((152191, 152222), (152295, 152310)), 2: ((152191, 152212), (152295, 152310)),
         3: ((152191, 152212), (152295, 152310)), 4: ((152191, 152212), (152295, 152310))}
#: Per camera, (first, last) visits cooling after each warm-up.
_COOLING = {1: ((152223, 152225), (152311, 152313)), 2: ((152213, 152215), (152311, 152313)),
            3: ((152213, 152217), (152311, 152315)), 4: ((152213, 152215), (152311, 152313))}

#: Per camera, (first, last) visits whose raw carries no detector signal.
_UNREAD = {4: ((152673, 152683),)}
#: Per camera, visits whose dose exceeds the BAD/INTRP guard, checked and accepted.
_MASK_ACCEPTED = {3: frozenset({152587}), 4: frozenset({152587})}

#: Per camera, the MJD after which earlier history no longer applies.
_HISTORY_RESETS = {2: 5297404741.44/SECONDS_PER_DAY}


def _inRanges(visit: int, ranges) -> bool:
    return any(first <= visit <= last for first, last in ranges)


def skip(spectrograph: int, visit: int) -> bool:
    """True if this camera's visit is unusable and left out of its history.

    Failed acquisitions, the n2 flood, cooling transients, the no-lamp test
    darks and the short 2026-11 tests. Warm visits are not skipped: see
    `warm`.
    """
    return (visit in _FAILED or visit in _NOLAMP_TEST or visit in _SHORT_TESTS
            or _inRanges(visit, _COOLING.get(spectrograph, ()))
            or (spectrograph == 2 and _N2_FLOOD[0] <= visit <= _N2_FLOOD[1]))


def warm(spectrograph: int, visit: int) -> bool:
    """True if this camera was warm (110-111 K) for this visit."""
    return _inRanges(visit, _WARM.get(spectrograph, ()))


def warmUpEnds(spectrograph: int) -> List[int]:
    """The first settled visit after each warm-up: the history starts again from zero there."""
    return [last + 1 for _, last in _COOLING.get(spectrograph, ())]


def leaked(visit: int) -> bool:
    """True for a visit with leaked light in it: an unrecorded dose."""
    return visit in _LEAKED or _inRanges(visit, _LEAK_RANGES)


def leakSuspect(mjd: float) -> bool:
    """True for a time (MJD) inside the 2026-10-12..16 leak-suspect period."""
    return _LEAK_FROM <= mjd < _LEAK_END


def historyReset(spectrograph: int) -> Optional[float]:
    """MJD of this camera's latest history reset, or `None`."""
    return _HISTORY_RESETS.get(spectrograph)


def unread(spectrograph: int, visit: int) -> bool:
    """True if this camera's raw for the visit carries no detector signal: a hidden exposure."""
    return _inRanges(visit, _UNREAD.get(spectrograph, ()))


def maskAccepted(spectrograph: int, visit: int) -> bool:
    """True if this camera's dose exceeds the BAD/INTRP guard but is accepted as measured."""
    return visit in _MASK_ACCEPTED.get(spectrograph, ())
