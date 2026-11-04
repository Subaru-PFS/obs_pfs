#!/usr/bin/env python
"""Fit an H4 persistence model from a dose-and-decay sequence.

The sequence is a dark to establish that the traps start empty, one short flat
to fill them -- the stimulus exposure -- and a long run of darks watching the charge come
back out. Input is ``rawISRCube``: linearized, CR-corrected, cumulative
per-read electrons, taken before the flat field, which is the quantity the
model is defined in.

Memory governs the shape of this script. Each cube is ~2 GB at 4096 x 4096 x 29,
and a five-hour illumination is fifty of them, so nothing accumulates cubes. The stimulus
is read once to fix the illumination map and the pixel selection; after that
each dark is opened, reduced to a handful of numbers per sampled interval, and
closed. Only a few planes are ever resident.

The reads sampled per dark default to three -- first, middle, last -- rather
than all of them. Interval-integrated basis functions make that exact, not an
approximation, and the components fine sampling would buy are the fast ones,
which a sequence that starts sampling a minute after the stimulus exposure cannot measure
however densely it samples. See ``persistence.fit`` for how to reach those.

Example::

    fitPersistence.py /work/datastore \\
        --input u/cloomis/persistence/cubes \\
        --baseline 140879 --stimulus 140880 --darks 140881..140930 \\
        --detectors n1,n3,n4 \\
        --output /work/cloomis/outputs/persistence
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np

from lsst.daf.butler import Butler

from lsst.obs.pfs.persistence.fit import alphaFromTrapped, fitTrapped
from lsst.obs.pfs.persistence.grids import BlockGrid, Parameter
from lsst.obs.pfs.persistence.models.sumOfExponentials import SumOfExponentials
from lsst.obs.pfs.persistence.types import PersistenceModel
from lsst.obs.pfs.persistence.io import saveFits

#: Tulloch & George span a decade grid; this is the starting point, not a result.
DEFAULT_TAU = (1.0, 10.0, 100.0, 1000.0, 10000.0)

#: Mask planes that disqualify a pixel from the illuminated set or the control.
REJECT_PLANES = ("BAD", "SAT", "NO_DATA", "UNMASKEDNAN", "SUSPECT",
                 "LINEARITY_DEFECT", "DARK_DEFECT", "UNSTABLE", "RATE_UNSTABLE")

SECONDS_PER_DAY = 86400.0


def parseVisits(text):
    """Expand ``A..B`` and comma-separated lists into a sorted visit list."""
    visits = set()
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        if ".." in part:
            first, last = part.split("..")
            visits.update(range(int(first), int(last) + 1))
        else:
            visits.add(int(part))
    return sorted(visits)


def rampInfo(butler, visit, arm, spectrograph, collections):
    """Cube, ramp-start MJD, cadence and anchor read for one visit.

    A ``rawISRCube`` holds one plane fewer than the ramp has reads: it is
    anchored at read ``r0`` (the ``H4READ0`` card), so plane ``i`` is
    ``read[r0 + i + 1] - read[r0]``.
    """
    dataId = dict(instrument="PFS", visit=visit, arm=arm, spectrograph=spectrograph)
    cube = butler.get("rawISRCube", dataId, collections=collections)
    metadata = cube.metadata
    return (cube,
            float(metadata["MJD-STR"]),
            float(metadata["W_H4FRMT"]),
            int(metadata.get("H4READ0", 0)),
            float(metadata.get("EXPTIME", 0.0)),
            float(metadata["MJD-END"]))


def planeTimes(nPlanes, frameTime, r0):
    """Seconds from the ramp start to the end of each cube plane.

    Read ``k`` completes at ``(k + 1)*frameTime``, and plane ``i`` ends at read
    ``r0 + i + 1``, hence the offset of two frames rather than one. Getting
    this wrong shifts the whole decay curve by a read time, which a fit will
    absorb into the amplitudes rather than reject.
    """
    return (np.arange(nPlanes, dtype=float) + r0 + 2.0)*frameTime


def planeSpan(nPlanes, frameTime):
    """Elapsed time the last plane accumulates over, in seconds."""
    return nPlanes*frameTime


def totalCharge(cube):
    """Charge in the last plane, i.e. over the whole anchored ramp, in electrons."""
    return np.asarray(cube.getReadArray(cube.getNumReads() - 1), dtype=np.float64)


def tailRate(cube, frameTime, tailFraction=0.5):
    """Accumulation rate over the settled part of a ramp, in electrons/second.

    Every ramp opens with a large reset transient -- tens of electrons in the
    first read of an illuminated pixel -- so a whole-ramp average is a biased
    estimate of the steady rate, and subtracting it over-corrects the longer
    illumination ramps into negative territory.
    """
    n = cube.getNumReads()
    lo = int(n*tailFraction)
    hi = n - 1
    if hi <= lo:
        lo, hi = 0, n - 1
    first = np.asarray(cube.getReadArray(lo), dtype=np.float64)
    last = np.asarray(cube.getReadArray(hi), dtype=np.float64)
    return (last - first)/((hi - lo)*frameTime)


def rejectionMask(butler, visit, spectrograph, collections, planes):
    """Pixels disqualified by the ISR mask of ``visit``.

    Defects, saturated and unstable pixels say nothing about persistence, and
    left in they bias every mean this script forms.
    """
    exposure = butler.get("postISRCCD",
                          dict(instrument="PFS", visit=visit, arm="n",
                               spectrograph=spectrograph), collections=collections)
    bits = 0
    for name in planes:
        try:
            bits |= exposure.mask.getPlaneBitMask(name)
        except Exception:
            continue          # a plane this ISR run did not define
    return (exposure.mask.array & bits) == 0


def sampleIndices(nPlanes, count):
    """Plane indices to sample, always including the first and last."""
    count = max(2, min(count, nPlanes))
    return np.unique(np.linspace(0, nPlanes - 1, count).round().astype(int))


def fitDetector(butler, args, spectrograph, log):
    """Fit one detector; returns the model and the diagnostic curve."""
    collections = args.input
    arm = "n"

    # --- the stimulus exposure: illumination map and the pixels worth fitting ----------
    stimulusCube, stimulusStart, stimulusFrame, _, stimulusExpTime, stimulusEnd = rampInfo(
        butler, args.stimulus, arm, spectrograph, collections)
    # MJD-STR and MJD-END bracket the *illumination*, not the ramp: on the
    # stimulus they differ by EXPTIME (20.004 s) while DARKTIME is the 54.3 s
    # ramp. The detector reads for one full frame before the lamps come on and
    # for at least one after they go out. So the decay clock starts at
    # MJD-END, and the stimulus is the collected charge spread over EXPTIME --
    # neither quantity needs reconstructing from the cadence.
    stimulusDuration = stimulusExpTime if stimulusExpTime > 0.0 else \
        planeSpan(stimulusCube.getNumReads(), stimulusFrame)
    doseCharge = totalCharge(stimulusCube)
    del stimulusCube

    # --- the pre-stimulus dark: whatever the nirDark subtraction left behind --
    baseCube, _, baseFrame, _, _, _ = rampInfo(
        butler, args.baseline, arm, spectrograph, collections)
    residualRate = tailRate(baseCube, baseFrame)
    del baseCube

    # A hot pixel collects enough during the flat to pass an illumination cut
    # on raw flat rate alone, and then contributes an excess that never decays
    # -- a persistence floor that is not persistence. Charge it for its own
    # dark current before deciding what was illuminated.
    stimulus = doseCharge/stimulusDuration - residualRate
    good = rejectionMask(butler, args.stimulus, spectrograph, collections, REJECT_PLANES)

    illuminated = good & (stimulus > args.minIllumination)
    # Unilluminated pixels carry no persistence, so whatever they show at the
    # same moment is common mode -- residual dark current, reference-pixel
    # drift -- and subtracting it keeps such drifts out of the long time
    # constants, which is exactly where they would otherwise hide.
    control = good & (np.abs(stimulus) < args.controlMax)
    nIlluminated = int(illuminated.sum())
    nControl = int(control.sum())
    log(f"n{spectrograph}: {nIlluminated} pixels above {args.minIllumination} e-/s "
        f"(median stimulus {np.median(stimulus[illuminated]) if nIlluminated else 0:.1f} "
        f"e-/s), {nControl} control pixels, "
        f"{100.0*good.mean():.2f}% of pixels unmasked")
    if nIlluminated < args.minPixels:
        raise RuntimeError(
            f"n{spectrograph}: only {nIlluminated} illuminated pixels, "
            f"need at least {args.minPixels}"
        )
    if nControl < args.minPixels:
        raise RuntimeError(
            f"n{spectrograph}: only {nControl} control pixels, "
            f"need at least {args.minPixels}"
        )

    # The response is per unit stimulus, so that detectors and epochs of
    # different brightness are comparable. Take the ratio of the summed charge
    # to the summed stimulus rather than the mean of per-pixel ratios: pixels
    # just above the selection threshold have small phi, and dividing by it
    # pixel-by-pixel gives them enormous leverage on the mean. That single
    # choice is the difference between a signal-dominated curve and a
    # noise-dominated one.
    meanStimulus = float(np.mean(stimulus[illuminated]))
    baselineIll = residualRate[illuminated]
    baselineCtl = residualRate[control]

    starts, ends, values = [], [], []
    for visit in args.darks:
        cube, start, frameTime, r0, _, _ = rampInfo(
            butler, visit, arm, spectrograph, collections)
        nPlanes = cube.getNumReads()
        indices = sampleIndices(nPlanes, args.readsPerDark)
        times = planeTimes(nPlanes, frameTime, r0)

        planes = {}
        for i in indices:
            plane = np.asarray(cube.getReadArray(i), dtype=np.float64)
            planes[i] = (plane[illuminated], plane[control])
        del cube

        offset = (start - stimulusEnd)*SECONDS_PER_DAY
        for lower, upper in zip(indices[:-1], indices[1:]):
            width = times[upper] - times[lower]
            chargeIll = np.mean(planes[upper][0] - planes[lower][0]
                                - baselineIll*width)
            chargeCtl = np.mean(planes[upper][1] - planes[lower][1]
                                - baselineCtl*width)
            # Seconds from the end of the stimulus exposure to each interval edge.
            starts.append(offset + times[lower])
            ends.append(offset + times[upper])
            values.append((chargeIll - chargeCtl)/meanStimulus)
        del planes

    starts = np.asarray(starts)
    ends = np.asarray(ends)
    values = np.asarray(values)
    order = np.argsort(starts)
    starts, ends, values = starts[order], ends[order], values[order]

    tau = np.asarray(args.tau, dtype=float)
    result = fitTrapped(tau, starts, ends, values)

    # `values` is charge per unit stimulus rate, so the fitted populations are
    # per unit rate too and the stimulus rate divides out of alpha.
    alpha = np.zeros(len(tau))
    live = ~result.frozen
    if live.any():
        alpha[live] = alphaFromTrapped(
            tau[live], result.trapped[live], 1.0, stimulusDuration)

    log(f"n{spectrograph}: frozen={result.frozen.astype(int)} "
        f"alpha={np.array2string(alpha, precision=5)} "
        f"residualRms={result.residualRms:.4g} cond={result.conditionNumber:.3g}")

    detectorGrid = BlockGrid(4096, 4096)  # one value for the whole H4
    model = PersistenceModel(
        form=SumOfExponentials(tau, alpha=Parameter(alpha.reshape(-1, 1, 1), detectorGrid)),
        weight=Parameter(np.full((len(tau), 1, 1), float(nIlluminated)), detectorGrid),
        frozen={"alpha": np.asarray(result.frozen, dtype=bool).reshape(-1, 1, 1)},
        provenance={
            "residualRms": float(result.residualRms),
            "condNumber": float(result.conditionNumber),
            "nPoints": int(result.nPoints),
            "nPixels": nIlluminated,
            "stimulusVisit": int(args.stimulus),
            "stimulusDuration": float(stimulusDuration),
            "nDarks": len(args.darks),
        },
    )
    curve = dict(starts=starts, ends=ends, values=values,
                 trapped=result.trapped, tau=tau, frozen=result.frozen)
    return model, curve


def makePlot(curves, path):
    """One page, one panel per detector: measured decay against the fit."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from lsst.obs.pfs.persistence.fit import releaseBasis

    fig, axes = plt.subplots(len(curves), 1, figsize=(8, 3.2*len(curves)),
                             squeeze=False, sharex=True)
    for ax, (name, curve) in zip(axes[:, 0], sorted(curves.items())):
        mid = 0.5*(curve["starts"] + curve["ends"])
        width = curve["ends"] - curve["starts"]
        # Per-second rates read more naturally than per-interval charge when
        # the intervals are not all the same length.
        ax.plot(mid, curve["values"]/width, ".", ms=4, label="measured")
        basis = releaseBasis(curve["tau"], curve["starts"], curve["ends"])
        ax.plot(mid, (basis @ curve["trapped"])/width, "-", lw=1.5, label="fit")
        ax.set_xscale("log")
        ax.set_ylabel("release rate\n(e-/s per e-/s stimulus)")
        ax.set_title(f"{name}   frozen={curve['frozen'].astype(int)}", fontsize=9)
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    axes[-1, 0].set_xlabel("time since end of stimulus (s)")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def makeParser():
    parser = argparse.ArgumentParser(
        description="Fit an H4 persistence model from a dose-and-decay sequence.")
    parser.add_argument("repo", help="Butler repository.")
    parser.add_argument("--input", required=True,
                        help="Collection holding the rawISRCube ramps.")
    parser.add_argument("--baseline", type=int, required=True,
                        help="Dark visit before the stimulus exposure, fixing the residual dark rate.")
    parser.add_argument("--stimulus", type=int, required=True,
                        help="The illuminating visit.")
    parser.add_argument("--darks", required=True,
                        help="Post-stimulus darks, e.g. 140881..140930.")
    parser.add_argument("--detectors", default="n1,n2,n3,n4",
                        help="Comma-separated NIR detectors to fit.")
    parser.add_argument("--output", required=True,
                        help="Directory for the fitted models and the diagnostic plot.")
    parser.add_argument("--tau", default=",".join(str(t) for t in DEFAULT_TAU),
                        help="Comma-separated time constants in seconds, ascending.")
    parser.add_argument("--reads-per-dark", type=int, default=3, dest="readsPerDark",
                        help="Reads sampled per dark ramp (first and last always included).")
    parser.add_argument("--min-illumination", type=float, default=50.0,
                        dest="minIllumination",
                        help="Minimum stimulus rate for a pixel to be fitted, e-/s.")
    parser.add_argument("--min-pixels", type=int, default=1000, dest="minPixels",
                        help="Refuse to fit a detector with fewer illuminated pixels.")
    parser.add_argument("--control-max", type=float, default=5.0, dest="controlMax",
                        help="Pixels with |stimulus| below this, in e-/s, form the "
                             "unilluminated control used to remove common-mode drift.")
    return parser


def main():
    args = makeParser().parse_args()
    args.darks = parseVisits(args.darks)
    args.tau = [float(t) for t in args.tau.split(",")]
    os.makedirs(args.output, exist_ok=True)

    def log(message):
        print(message, flush=True)

    butler = Butler(args.repo)
    curves = {}
    failures = []
    for name in args.detectors.split(","):
        name = name.strip()
        spectrograph = int(name[1:])
        try:
            model, curve = fitDetector(butler, args, spectrograph, log)
        except Exception as exc:                       # noqa: BLE001 - reported below
            log(f"{name}: FAILED: {exc}")
            failures.append(name)
            continue
        path = os.path.join(args.output, f"persistenceModel-{name}.fits")
        saveFits(path, model)
        log(f"{name}: wrote {path}")
        curves[name] = curve

    if curves:
        plotPath = os.path.join(args.output, "persistenceFit.pdf")
        makePlot(curves, plotPath)
        log(f"wrote {plotPath}")

    if failures:
        log(f"FAILED detectors: {', '.join(failures)}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
