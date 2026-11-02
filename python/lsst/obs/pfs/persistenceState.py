"""Build the trap state a visit inherits from the exposures before it.

Persistence depends on everything the detector has seen recently, which is a
different shape of dependency from every other calibration in the pipeline:
not a property of the detector, and not a property of this exposure, but a
property of the *sequence*. Rather than give ISR that dependency, this task
integrates the history once and hands ISR a plain per-visit product.

Keeping it separate buys three things. ISR stays a pure function of its
inputs. The state is a real dataset, so it can be plotted and argued about
while the model is still moving. And re-running the correction with a new
model does not mean re-reading the ramps.

The history is read from ``postISRCCD``, which is the total charge each pixel
collected, so the exposures preceding a visit must already have been reduced.
That makes reduction two-pass in time order: reduce a block, then use its
outputs as an input collection for the next. There is no per-visit fluence
summary yet; ``postISRCCD`` is 2-D and cheap enough that one is not needed to
close the loop.
"""

from __future__ import annotations

import numpy as np
from astropy.time import TimeDelta

import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase
from lsst.pipe.base import PipelineTaskConnections, Struct
from lsst.pipe.base.connectionTypes import Output as OutputConnection
from lsst.pipe.base.connectionTypes import PrerequisiteInput as PrerequisiteConnection

from .imageCube import ImageCube
from .persistence.history import Stimulus, integrateHistory

__all__ = ("PersistenceStateTask", "PersistenceStateConfig", "PersistenceStateConnections")

#: How far back the *graph* reaches for candidate exposures, in hours.
#:
#: Deliberately more generous than any sensible integration window: the
#: references are deferred, so an unused one costs nothing, and the task
#: trims to ``config.lookbackSeconds`` at runtime where the value is
#: configurable. A lookup function cannot see the task config, so the
#: alternative would be baking the real window in here.
GRAPH_LOOKBACK_HOURS = 36.0


def lookupPriorExposures(datasetType, registry, quantumDataId, collections):
    """Find reduced exposures on this detector that precede this visit.

    A prerequisite lookup rather than an ordinary input: the history comes
    from an *earlier* reduction, in an input collection, not from this run.
    That is what keeps the quantum graph acyclic -- the alternative, making
    each visit depend on the ISR output of the one before it, would serialise
    the whole night.
    """
    visitRecord = next(iter(registry.queryDimensionRecords(
        "visit", dataId=quantumDataId)), None)
    if visitRecord is None:
        return []

    # For NIR, dark_time is the ramp duration; the visit timespan ends at
    # MJD-STR + EXPTIME, which is shorter. Use the earlier of the two edges
    # so nothing overlapping the target ramp is pulled in.
    end = visitRecord.timespan.begin
    begin = end - TimeDelta(GRAPH_LOOKBACK_HOURS*3600.0, format="sec")

    refs = []
    for ref in registry.queryDatasets(
        datasetType,
        collections=collections,
        findFirst=True,
        where="instrument = inst AND arm = armName AND spectrograph = spec",
        bind=dict(inst=quantumDataId["instrument"],
                  armName=quantumDataId["arm"],
                  spec=quantumDataId["spectrograph"]),
    ):
        other = next(iter(registry.queryDimensionRecords("visit", dataId=ref.dataId)), None)
        if other is None or other.id == visitRecord.id:
            continue
        if other.timespan.begin >= end:
            continue
        if other.timespan.begin < begin:
            continue
        refs.append(ref)
    return refs


class PersistenceStateConnections(
    PipelineTaskConnections, dimensions=("instrument", "visit", "arm", "spectrograph")
):
    """Connections for `PersistenceStateTask`."""

    persistenceModel = PrerequisiteConnection(
        name="persistenceModel",
        doc="Fitted H4 image-persistence model (per-detector)",
        storageClass="PersistenceModel",
        dimensions=["instrument", "arm", "spectrograph"],
        isCalibration=True,
    )
    priorExposures = PrerequisiteConnection(
        name="postISRCCD",
        doc="Reduced exposures preceding this visit on the same detector, "
            "supplying the charge that filled the traps.",
        storageClass="ExposureF",
        dimensions=["instrument", "visit", "arm", "spectrograph"],
        deferLoad=True,
        multiple=True,
        lookupFunction=lookupPriorExposures,
        minimum=0,  # an isolated visit inherits nothing, which is a valid state
    )
    flat = PrerequisiteConnection(
        name="fiberFlat",
        doc="Flat used to reduce the prior exposures; divided out of "
            "postISRCCD and multiplied back to recover collected charge.",
        storageClass="ExposureF",
        dimensions=["instrument", "arm", "spectrograph"],
        isCalibration=True,
        minimum=0,
    )
    persistenceState = OutputConnection(
        name="persistenceState",
        doc="Trap populations at the start of this visit's ramp, one plane "
            "per model component, in electrons.",
        storageClass="ImageCube",
        dimensions=["instrument", "visit", "arm", "spectrograph"],
    )


class PersistenceStateConfig(
    pipeBase.PipelineTaskConfig, pipelineConnections=PersistenceStateConnections
):
    """Configuration for `PersistenceStateTask`."""

    lookbackSeconds = pexConfig.Field(
        dtype=float,
        default=24*3600.0,
        doc="How far back to integrate the exposure history, in seconds. "
            "Exposures older than this are dropped; the traps that outlive it "
            "are the ones the model cannot constrain anyway.",
    )
    doUndoFlat = pexConfig.Field(
        dtype=bool,
        default=True,
        doc="Multiply the flat back into postISRCCD? Persistence responds to "
            "the charge a pixel actually collected, not to the flat-fielded "
            "estimate of what fell on it.",
    )
    maxRate = pexConfig.Field(
        dtype=float,
        default=1.0e6,
        doc="Reject per-pixel illumination rates above this, in electrons per "
            "second. Guards against cosmic rays and unmasked defects in the "
            "history being read as enormous trap-filling stimuli.",
    )


class PersistenceStateTask(pipeBase.PipelineTask):
    """Integrate the exposure history into the trap state a visit starts with."""

    ConfigClass = PersistenceStateConfig
    _DefaultName = "persistenceState"

    def runQuantum(self, butlerQC, inputRefs, outputRefs):
        inputs = butlerQC.get(inputRefs)
        visitRecord = next(iter(
            butlerQC.registry.queryDimensionRecords("visit", dataId=outputRefs.persistenceState.dataId)
        ))
        outputs = self.run(targetVisit=visitRecord, **inputs)
        butlerQC.put(outputs, outputRefs)

    def run(self, targetVisit, persistenceModel, priorExposures, flat=None):
        """Propagate the trap populations up to the start of ``targetVisit``.

        Parameters
        ----------
        targetVisit : visit dimension record
            The visit whose ramp start the state is wanted at.
        persistenceModel : `lsst.obs.pfs.persistence.PersistenceModel`
            Fitted model, supplying the time constants and capture law.
        priorExposures : `list` of `DeferredDatasetHandle`
            Reduced exposures preceding the target, in any order.
        flat : `lsst.afw.image.ExposureF`, optional
            Flat to multiply back out of the prior exposures.

        Returns
        -------
        result : `lsst.pipe.base.Struct`
            ``persistenceState``, an `ImageCube` of trap populations.
        """
        history = self._orderHistory(targetVisit, priorExposures)
        if not history:
            raise pipeBase.NoWorkFound(
                f"no usable exposure history for visit {targetVisit.id}; "
                "nothing to build a persistence state from"
            )

        flatArray = None
        if flat is not None and self.config.doUndoFlat:
            # postISRCCD has been divided by the flat, but persistence responds
            # to the charge the pixel actually collected.
            flatArray = np.asarray(flat.image.array, dtype=float)

        stimuli = []
        for record, handle in history:
            duration = float(record.dark_time or record.exposure_time or 0.0)
            if duration <= 0.0:
                self.log.warn("visit %s has no usable duration; skipping it", record.id)
                continue
            charge = np.asarray(handle.get().image.array, dtype=float)
            if flatArray is not None:
                charge = charge*flatArray
            stimuli.append(Stimulus(mjd=record.timespan.begin.utc.mjd,
                                    duration=duration, charge=charge))

        if not stimuli:
            raise pipeBase.NoWorkFound(
                f"no usable exposure history for visit {targetVisit.id}; "
                "every candidate had an unusable duration"
            )

        tau = np.asarray(persistenceModel.tau, dtype=float)
        state = integrateHistory(
            persistenceModel.model, persistenceModel.alpha, stimuli,
            targetVisit.timespan.begin.utc.mjd, maxRate=self.config.maxRate)

        metadata = {
            "PERSMJD": state.mjd,
            "PERSNCMP": len(tau),
            "PERSNVIS": len(stimuli),
            "PERSMODL": persistenceModel.model.modelName,
        }
        for i, value in enumerate(tau):
            metadata[f"PERSTAU{i + 1}"] = float(value)

        cube = ImageCube.fromCube(np.asarray(state.trapped, dtype=np.float32), metadata)
        return Struct(persistenceState=cube)

    def _orderHistory(self, targetVisit, priorExposures):
        """Sort the history into time order and drop what is out of window.

        Order matters: the populations are propagated forward, so an
        out-of-order visit would try to move time backwards.
        """
        earliest = targetVisit.timespan.begin - _seconds(self.config.lookbackSeconds)
        history = []
        for handle in priorExposures:
            record = handle.dataId.records["visit"]
            if record.timespan.begin >= targetVisit.timespan.begin:
                continue
            if record.timespan.begin < earliest:
                continue
            history.append((record, handle))
        history.sort(key=lambda item: item[0].timespan.begin)
        self.log.info("integrating %d prior exposures for visit %s",
                      len(history), targetVisit.id)
        return history


def _seconds(value):
    """Seconds as an astropy `TimeDelta`, for arithmetic on visit timespans."""
    return TimeDelta(value, format="sec")
