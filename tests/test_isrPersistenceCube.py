"""``PfsIsrTask.subtractPersistenceCube`` -- the ISR-side persistence removal.

Two things are specific to this layer rather than to the engine underneath it.

**Units.** The model is fitted in electrons; the ramp at the subtraction point
is still in ADU, because the gain is applied to the 2-D image afterwards. The
prediction is therefore divided by the gain, the same conversion the dark
subtraction makes in the same direction.

**Anchoring.** The cube is anchored at read ``r0``: ``cube[..., i]`` holds the
charge accumulated between the completion of read ``r0`` and read
``r0 + i + 1``. Persistence released before ``r0`` belongs to the baseline that
was differenced away, so it must be propagated and discarded rather than
subtracted. Getting that wrong puts a constant offset into every corrected
science frame taken with a trimmed ramp -- which is all of them, since science
ramps integrate reads 1:-4.
"""
import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.imageCube import ImageCube
from lsst.obs.pfs.persistence.apply import predictCube
from lsst.obs.pfs.persistence.grids import BlockGrid, Parameter
from lsst.obs.pfs.persistence.models.sumOfExponentials import SumOfExponentials
from lsst.obs.pfs.persistence.state import TrapState
from lsst.obs.pfs.persistence.types import PersistenceModel

from testUtils import HAS_DRP_STELLA, requireDrpStella

if HAS_DRP_STELLA:
    from lsst.obs.pfs.isrTask import PfsIsrTask

TAU = np.array([100.0, 1000.0, 10000.0])
GAIN = 2.5
FRAME_TIME = 10.857
NREADS = 12
SHAPE = (4, 6)
MJD_STR = 61134.79


class _FakeChannel:
    def __init__(self, gain):
        self._gain = gain

    def getGain(self):
        return self._gain


class _FakeRaw:
    """Just enough PfsRaw for the timing and gain the method reads."""

    def __init__(self, gain=GAIN, frameTime=FRAME_TIME, nreads=NREADS):
        self.detector = [_FakeChannel(gain)]
        self.frameTime = frameTime
        self._nreads = nreads

    def readTime(self, readNum):
        return (range(self._nreads)[readNum] + 1)*self.frameTime

    def readMjd(self, readNum):
        return MJD_STR + self.readTime(readNum)/86400.0


def _model():
    alpha = Parameter(np.full((len(TAU), 1, 1), 0.01), BlockGrid(4096, 4096))
    return PersistenceModel(form=SumOfExponentials(TAU, alpha=alpha))


@requireDrpStella
class SubtractPersistenceCubeTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="isrPersistence-")
        self.trapped = np.stack([
            np.full(SHAPE, 900.0), np.full(SHAPE, 400.0), np.full(SHAPE, 150.0)])
        self.path = os.path.join(self.root, "persistenceState.fits")
        ImageCube.fromCube(self.trapped.astype("f4"), dict(PERSMJD=MJD_STR)).writeFits(self.path)
        # The method touches no task state, so skip __init__.
        self.task = PfsIsrTask.__new__(PfsIsrTask)

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def _state(self, mjd=None):
        return TrapState(trapped=self.trapped.astype(float).copy(), tau=TAU,
                         mjd=MJD_STR if mjd is None else mjd)

    def testRemovesExactlyThePredictedSignalInAdu(self):
        raw = _FakeRaw()
        readTimes = (np.arange(NREADS) + 1.0)*FRAME_TIME
        predicted = predictCube(self._state(), readTimes)      # electrons
        cube = (predicted/GAIN).astype(np.float32)             # the ramp is in ADU
        self.task.subtractPersistenceCube(
            raw, cube, _model(), ImageCube.readFits(self.path), r0=0)
        np.testing.assert_allclose(cube, 0.0, atol=1e-4)

    def testGainIsAppliedNotIgnored(self):
        # A missing gain conversion would leave a residual of
        # (1 - 1/GAIN) times the prediction, i.e. 60% of it here.
        raw = _FakeRaw()
        readTimes = (np.arange(NREADS) + 1.0)*FRAME_TIME
        predicted = predictCube(self._state(), readTimes)
        cube = (predicted/GAIN).astype(np.float32)
        self.task.subtractPersistenceCube(
            raw, cube, _model(), ImageCube.readFits(self.path), r0=0)
        self.assertLess(np.abs(cube).max(), 1e-3*np.abs(predicted/GAIN).max())

    def testAnchoredRampDropsThePreAnchorRelease(self):
        # With r0 = 3 the cube starts at read 4, and the charge released
        # during reads 1-3 must not appear in it.
        r0 = 3
        nCube = NREADS - r0
        raw = _FakeRaw()

        state = self._state()
        state.expose(raw.readTime(r0))          # released before the anchor
        expected = predictCube(state, (np.arange(nCube) + 1.0)*FRAME_TIME)

        cube = (expected/GAIN).astype(np.float32)
        self.task.subtractPersistenceCube(
            raw, cube, _model(), ImageCube.readFits(self.path), r0=r0)
        np.testing.assert_allclose(cube, 0.0, atol=1e-4)

    def testAnchoringActuallyMatters(self):
        # Guard against the anchoring being a no-op: ignoring r0 would
        # over-subtract by the pre-anchor release, which is not negligible.
        r0 = 3
        nCube = NREADS - r0
        raw = _FakeRaw()
        fromStart = predictCube(self._state(), (np.arange(nCube) + 1.0)*FRAME_TIME)
        state = self._state()
        state.expose(raw.readTime(r0))
        anchored = predictCube(state, (np.arange(nCube) + 1.0)*FRAME_TIME)
        self.assertGreater(np.abs(fromStart - anchored).max(), 1.0)

    def testLeavesRealSignalUntouched(self):
        raw = _FakeRaw()
        rng = np.random.RandomState(2)
        signal = np.cumsum(rng.uniform(0, 50, size=SHAPE + (NREADS,)), axis=-1)
        readTimes = (np.arange(NREADS) + 1.0)*FRAME_TIME
        predicted = predictCube(self._state(), readTimes)
        cube = (signal + predicted/GAIN).astype(np.float32)
        self.task.subtractPersistenceCube(
            raw, cube, _model(), ImageCube.readFits(self.path), r0=0)
        np.testing.assert_allclose(cube, signal, rtol=1e-4, atol=1e-3)

    def testCubeStaysFloat32(self):
        raw = _FakeRaw()
        cube = np.zeros(SHAPE + (NREADS,), dtype=np.float32)
        self.task.subtractPersistenceCube(
            raw, cube, _model(), ImageCube.readFits(self.path), r0=0)
        self.assertEqual(cube.dtype, np.float32)

    def testWrongPlaneCountIsRejected(self):
        path = os.path.join(self.root, "twoPlanes.fits")
        ImageCube.fromCube(self.trapped[:2].astype("f4"), {}).writeFits(path)
        raw = _FakeRaw()
        cube = np.zeros(SHAPE + (NREADS,), dtype=np.float32)
        with self.assertRaises(RuntimeError):
            self.task.subtractPersistenceCube(
                raw, cube, _model(), ImageCube.readFits(path), r0=0)

    def testWrongPlaneShapeIsRejected(self):
        path = os.path.join(self.root, "wrongShape.fits")
        ImageCube.fromCube(np.zeros((len(TAU), 3, 3), dtype="f4"), {}).writeFits(path)
        raw = _FakeRaw()
        cube = np.zeros(SHAPE + (NREADS,), dtype=np.float32)
        with self.assertRaises(RuntimeError):
            self.task.subtractPersistenceCube(
                raw, cube, _model(), ImageCube.readFits(path), r0=0)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    setup_module(sys.modules["__main__"])
    unittest.main(failfast=True)
