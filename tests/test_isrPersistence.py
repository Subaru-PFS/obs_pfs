"""Persistence correction in ISR: `PersistenceTask.correct` and its hook in `PfsIsrTask`.

The correction runs on the linearised cumulative ramp, before the delta
conversion and CR detection, in ADU (the gain is applied to the 2-D image
afterwards). The cube there is anchored at read ``r0``, so what comes off
plane ``k`` is the release from read ``r0``'s sample to read ``r0 + k + 1``'s,
per column phase. The image the correction reports is that release formed by
the same estimator ISR uses (UTR or CDS), in electrons, so the uncorrected
minus the corrected image is exactly it.
"""
import types
import unittest

import numpy as np

import lsst.utils.tests
import lsst.geom as geom
from lsst.afw.cameraGeom.testUtils import DetectorWrapper
from lsst.afw.image import VisitInfo
from lsst.daf.base import PropertyList

from lsst.obs.pfs.persistence.engine import predict, rampImage
from lsst.obs.pfs.persistence.grids import BlockGrid, Parameter
from lsst.obs.pfs.persistence.models import SumOfExponentials
from lsst.obs.pfs.persistence.state import PersistenceState
from lsst.obs.pfs.persistence.task import PersistenceTask
from lsst.obs.pfs.persistence.types import PersistenceModel

from testUtils import HAS_DRP_STELLA, requireDrpStella

if HAS_DRP_STELLA:
    from lsst.obs.pfs.isrTask import PfsIsrTaskConfig, PfsIsrTask
    from lsst.obs.pfs.h4Linearity.models import PolynomialModel
    from lsst.obs.pfs.h4Linearity.types import Diagnostics, LinearityCorrection

TAU = np.array([3.16, 31.6, 316.0, 3160.0])
SHAPE = (16, 24)
NREADS = 14
FRAME = 7.00762
GAIN = 2.1  # e-/ADU, as on an H4
MJD = 61345.1


class _FakeRaw:
    """The parts of a PfsRaw that the NIR ramp path reads, over a small image."""

    def __init__(self, reads, obsType="dark"):
        self.reads = reads                      # (NREADS, H, W) cumulative ADU
        height, width = reads.shape[1:]
        bbox = geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(width, height))
        builder = DetectorWrapper(bbox=bbox, numAmps=1).detector.rebuild()
        for amp in builder.getAmplifiers():
            amp.setGain(GAIN)
        self.detector = builder.finish()
        self.obsInfo = types.SimpleNamespace(observation_type=obsType, ext_arm="n",
                                             ext_spectrograph=1, observing_day=20261101,
                                             exposure_id=152800)
        self.visitInfo = VisitInfo()
        self.metadata = PropertyList()
        self.frameTime = FRAME
        self.irpN = 0

    def getNumReads(self):
        return self.reads.shape[0]

    def positiveIndex(self, n):
        return range(self.getNumReads())[n]

    def isNir(self):
        return True


def _state(seed=1, scale=400.0):
    trapped = np.random.RandomState(seed).uniform(0.0, scale, size=(len(TAU),) + SHAPE)
    return PersistenceState(trapped=np.asarray(trapped, dtype=np.float32), tau=TAU, mjd=MJD,
                            spectrograph=1, modelTag="m", doseTag="d")


def _model(badPixelMask=None):
    alpha = Parameter(np.full((len(TAU), 1, 1), 0.01), BlockGrid(*SHAPE))
    return PersistenceModel(form=SumOfExponentials(TAU, alpha=alpha), badPixelMask=badPixelMask)


def _sinceRead(trapped, anchor, reads):
    """Release in the dark from read ``anchor``'s sample to each of ``reads``', brute force."""
    phase = np.arange(SHAPE[1])/SHAPE[1]
    times = (np.asarray(reads, dtype=float)[:, None] + phase[None, :])*FRAME
    t0 = (anchor + phase)*FRAME
    return predict(trapped, TAU, times) - predict(trapped, TAU, t0[None, :])


class CorrectTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.task = PersistenceTask()
        self.raw = _FakeRaw(np.zeros((NREADS,) + SHAPE, dtype=np.float32))
        self.gain = self.raw.detector[0].getGain()
        self.state = _state()

    def testRemovesTheReleaseSinceTheAnchorRead(self):
        r0 = 2
        nPlanes = 9
        cube = np.random.RandomState(2).uniform(0.0, 1e3, size=SHAPE + (nPlanes,)).astype(np.float32)
        before = cube.copy()
        self.task.correct(self.raw, cube, self.state, _model(), r0)
        release = _sinceRead(np.asarray(self.state.trapped, dtype=float), r0,
                             range(r0 + 1, r0 + nPlanes + 1))
        np.testing.assert_allclose(before - cube, release/self.gain, rtol=1e-4, atol=1e-4)
        self.assertEqual(cube.dtype, np.float32)

    def testImageIsTheUtrOfTheRelease(self):
        r0, nPlanes = 1, 10
        cube = np.zeros(SHAPE + (nPlanes,), dtype=np.float32)
        image = self.task.correct(self.raw, cube, self.state, _model(), r0)
        release = _sinceRead(np.asarray(self.state.trapped, dtype=float), r0,
                             range(r0 + 1, r0 + nPlanes + 1))
        np.testing.assert_allclose(image, rampImage(release, "utr"), rtol=1e-5)
        np.testing.assert_allclose(image, rampImage(-cube*self.gain, "utr"), rtol=1e-4)
        self.assertEqual(image.shape, SHAPE)

    def testCdsImage(self):
        r0, r1 = 0, NREADS - 1
        adu = np.full(SHAPE, 5000.0, dtype=np.float32)
        image = self.task.correctImage(self.raw, adu, self.state, _model(), r0, r1)
        release = _sinceRead(np.asarray(self.state.trapped, dtype=float), r0, [r1])[..., 0]
        np.testing.assert_allclose(image, release, rtol=1e-5)
        # float32 resolves ~3e-4 ADU at 5000.
        np.testing.assert_allclose(5000.0 - adu, release/self.gain, rtol=1e-4, atol=1e-3)

    def testBadModelPixelsAreNotCorrected(self):
        badPixelMask = np.zeros(SHAPE, dtype=np.uint8)
        badPixelMask[4, 5] = 1
        cube = np.zeros(SHAPE + (5,), dtype=np.float32)
        image = self.task.correct(self.raw, cube, self.state, _model(badPixelMask), 0)
        self.assertEqual(image[4, 5], 0.0)
        self.assertFalse(cube[4, 5].any())
        self.assertTrue(image[badPixelMask == 0].all())

    def testBandsEqualTheWholeFrame(self):
        cube = np.zeros(SHAPE + (8,), dtype=np.float32)
        other = cube.copy()
        whole = self.task.correct(self.raw, cube, self.state, _model(), 1)
        task = PersistenceTask(config=PersistenceTask.ConfigClass(correctBandRows=3))
        banded = task.correct(self.raw, other, self.state, _model(), 1)
        np.testing.assert_array_equal(banded, whole)
        np.testing.assert_array_equal(other, cube)

    def testMismatchedShapesAreRejected(self):
        with self.assertRaises(ValueError):
            self.task.correct(self.raw, np.zeros((3, 3, 4), dtype=np.float32), self.state, _model(), 0)

    def testMismatchedClassesAreRejected(self):
        state = PersistenceState(trapped=np.zeros((2,) + SHAPE, dtype=np.float32), tau=[1.0, 10.0],
                                 mjd=MJD, spectrograph=1, modelTag="m", doseTag="d")
        with self.assertRaises(ValueError):
            self.task.correct(self.raw, np.zeros(SHAPE + (4,), dtype=np.float32), state, _model(), 0)


def _linearity():
    height, width = SHAPE
    coefficients = np.zeros((2, height, width), dtype=np.float32)
    coefficients[1] = 1.0
    diagnostics = Diagnostics(
        residualRms=np.zeros(SHAPE, dtype=np.float32),
        maxAbsResidual=np.zeros(SHAPE, dtype=np.float32),
        nPointsUsed=np.full(SHAPE, NREADS, dtype=np.int32),
        monotonic=np.ones(SHAPE, dtype=bool),
        conditionNumber=np.ones(SHAPE, dtype=np.float32),
        summary={},
    )
    return LinearityCorrection(model=PolynomialModel(order=1), coefficients=coefficients,
                               fitMin=np.full(SHAPE, -1e5, dtype=np.float32),
                               fitMax=np.full(SHAPE, 1e5, dtype=np.float32),
                               badPixelMask=np.zeros(SHAPE, dtype=np.uint8),
                               diagnostics=diagnostics)


@requireDrpStella
class IsrHookTestCase(lsst.utils.tests.TestCase):
    """The hook in makeNirExposure, on a fake ramp, against a direct call."""

    def setUp(self):
        rng = np.random.RandomState(3)
        rate = rng.uniform(5.0, 50.0, size=SHAPE)
        k = np.arange(NREADS, dtype=float)[:, None, None]
        self.reads = np.asarray(1000.0 + rate[None]*k, dtype=np.float32)
        self.state = _state(seed=4)
        self.model = _model()

    def _task(self, quickCDS, firstRead=1, lastRead=-2):
        config = PfsIsrTaskConfig()
        config.doDark = False
        config.doFlat = False
        config.doDefect = False
        config.h4.useIRP = False
        config.h4.doIPC = False
        config.h4.doCR = False
        config.h4.doLinearize = True
        config.h4.quickCDS = quickCDS
        config.h4.applyUTRWeights = not quickCDS
        config.h4.firstRead = firstRead
        config.h4.lastRead = lastRead
        task = PfsIsrTask(config=config)
        # The fake ramp is already what the raw-level steps would produce.
        task.makeRawDataArray = lambda pfsRaw, readNum, fromArray=None: np.array(pfsRaw.reads[readNum])
        task.borderCorrect = lambda pfsRaw, image, **kwargs: image
        return task

    def _run(self, task, persistence, captures=()):
        raw = _FakeRaw(self.reads)
        intermediates = {key: None for key in captures}
        model, state = (self.model, self.state) if persistence else (None, None)
        exposure, _ = task.makeNirExposure(raw, None, linearity=_linearity(), defects=None,
                                           persistenceModel=model, persistenceState=state,
                                           intermediates=intermediates)
        return exposure.image.array.copy(), intermediates, raw

    def checkUncorrectedMinusCorrected(self, quickCDS):
        task = self._task(quickCDS)
        plain, _, raw = self._run(task, persistence=False)
        corrected, captured, _ = self._run(task, persistence=True, captures=["persistenceImage"])
        gain = raw.detector[0].getGain()
        image = captured["persistenceImage"]
        self.assertGreater(image.mean(), 1.0)
        np.testing.assert_allclose((plain - corrected)*gain, image, rtol=1e-4, atol=1e-3)

    def testUncorrectedMinusCorrectedIsTheImageUtr(self):
        self.checkUncorrectedMinusCorrected(quickCDS=False)

    def testUncorrectedMinusCorrectedIsTheImageCds(self):
        self.checkUncorrectedMinusCorrected(quickCDS=True)

    def testDirectCallEqualsTheHook(self):
        # isrTask.persistence.correct on the linearised cube gives what the hook gives.
        task = self._task(quickCDS=False)
        _, captured, raw = self._run(task, persistence=True,
                                     captures=["linearized", "persistenceSubbed", "persistenceImage"])
        cube = captured["linearized"]
        image = task.persistence.correct(raw, cube, self.state, self.model, r0=1)
        np.testing.assert_array_equal(cube, captured["persistenceSubbed"])
        np.testing.assert_array_equal(image, captured["persistenceImage"])


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
