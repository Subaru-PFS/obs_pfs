"""The trap state and the file store the engine keeps its products in.

A state is the trapped charge per class per pixel at a moment on the
camera's clock, with the provenance of how it was built. It is stored
losslessly: a state cannot afford the quantisation of ImageCube's writer.
The store lays files out as a pure function of the model tag, dose tag,
night, visit and detector, and writes them atomically.
"""
import os
import tempfile
import shutil
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.grids import BlockGrid, Parameter
from lsst.obs.pfs.persistence.io import loadState, saveState
from lsst.obs.pfs.persistence.models import SHARED_TAU, SumOfExponentials
from lsst.obs.pfs.persistence.state import IntegratedVisit, PersistenceState
from lsst.obs.pfs.persistence.store import PersistenceStore
from lsst.obs.pfs.persistence.types import PersistenceModel

SHAPE = (48, 40)
MJD = 61345.07610762123


def _state(spectrograph=1, mjd=MJD, modelTag="sumexp-v1", doseTag="drpActor+histfill-202611"):
    rng = np.random.RandomState(spectrograph)
    trapped = rng.uniform(0.0, 300.0, size=(len(SHARED_TAU),) + SHAPE).astype(np.float32)
    flags = (rng.uniform(size=SHAPE) < 0.05).astype(np.uint8)
    return PersistenceState(
        trapped=trapped, tau=SHARED_TAU, mjd=mjd, spectrograph=spectrograph,
        modelTag=modelTag, doseTag=doseTag,
        checkpoint="state/sumexp-v1/drpActor+histfill-202611/checkpoint-20261031-n1.fits",
        visits=[IntegratedVisit(152600, "measured"), IntegratedVisit(152601, "templated"),
                IntegratedVisit(152602, "zero")],
        flags=flags,
        provenance={"hiddenFraction": 0.125, "unreliable": []},
    )


class PersistenceStateTestCase(lsst.utils.tests.TestCase):
    def testTrappedIsFloat32(self):
        state = _state()
        trapped = np.asarray(state.trapped, dtype=np.float64)
        rebuilt = PersistenceState(trapped=trapped, tau=SHARED_TAU, mjd=MJD, spectrograph=1,
                                   modelTag="m", doseTag="d")
        self.assertEqual(rebuilt.trapped.dtype, np.float32)

    def testFlagsDefaultToNone(self):
        state = PersistenceState(trapped=np.zeros((2,) + SHAPE, dtype=np.float32),
                                 tau=[10.0, 100.0], mjd=MJD, spectrograph=1, modelTag="m", doseTag="d")
        self.assertEqual(state.flags.shape, SHAPE)
        self.assertEqual(state.flags.dtype, np.uint8)
        self.assertFalse(state.flags.any())

    def testClassCountMustMatchTau(self):
        with self.assertRaises(ValueError):
            PersistenceState(trapped=np.zeros((3,) + SHAPE, dtype=np.float32), tau=[10.0, 100.0],
                             mjd=MJD, spectrograph=1, modelTag="m", doseTag="d")

    def testFlagsMustMatchTheImage(self):
        with self.assertRaises(ValueError):
            PersistenceState(trapped=np.zeros((2,) + SHAPE, dtype=np.float32), tau=[10.0, 100.0],
                             mjd=MJD, spectrograph=1, modelTag="m", doseTag="d",
                             flags=np.zeros((3, 3), dtype=np.uint8))

    def testVisitSourceIsChecked(self):
        with self.assertRaises(ValueError):
            IntegratedVisit(1, "guessed")

    def testCopyIsIndependent(self):
        state = _state()
        other = state.copy()
        other.trapped[0, 0, 0] += 1.0
        other.flags[0, 0] = 7
        other.visits.append(IntegratedVisit(1, "zero"))
        self.assertNotEqual(state.trapped[0, 0, 0], other.trapped[0, 0, 0])
        self.assertEqual(state.flags[0, 0], _state().flags[0, 0])
        self.assertEqual(len(state.visits), 3)


class StateFileTestCase(lsst.utils.tests.TestCase):
    def checkEqual(self, got, state):
        self.assertEqual(got.trapped.dtype, np.float32)
        np.testing.assert_array_equal(got.trapped, state.trapped)
        np.testing.assert_array_equal(got.tau, state.tau)
        self.assertEqual(got.mjd, state.mjd)
        self.assertEqual(got.spectrograph, state.spectrograph)
        self.assertEqual(got.modelTag, state.modelTag)
        self.assertEqual(got.doseTag, state.doseTag)
        self.assertEqual(got.checkpoint, state.checkpoint)
        self.assertEqual(got.visits, state.visits)
        np.testing.assert_array_equal(got.flags, state.flags)
        self.assertEqual(got.provenance, state.provenance)
        self.assertEqual(got.obsPfsVersion, state.obsPfsVersion)

    def testBitForBit(self):
        state = _state()
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            saveState(path, state)
            self.checkEqual(loadState(path), state)

    def testWriteIsAtomic(self):
        state = _state()
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            with open(path, "w") as fd:
                fd.write("an older file")
            saveState(path, state)
            directory, name = os.path.split(path)
            self.assertFalse(os.path.exists(os.path.join(directory, "." + name)))
            self.checkEqual(loadState(path), state)


class PersistenceStoreTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="persistenceStore-")
        self.store = PersistenceStore(self.root)

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def testLayout(self):
        root = self.store.root
        self.assertEqual(self.store.modelPath("m1", 3), root/"models/m1/model-n3.fits")
        self.assertEqual(self.store.statePath("m1", "d1", 20261101, 152749, 2),
                         root/"state/m1/d1/20261101/state-152749-n2.fits")
        self.assertEqual(self.store.checkpointPath("m1", "d1", 20261101, 4),
                         root/"state/m1/d1/checkpoint-20261101-n4.fits")
        self.assertEqual(self.store.imagePath("m1", "d1", 20261101, 152749, 1),
                         root/"image/m1/d1/20261101/image-152749-n1.fits")

    def testTagsMustBeSinglePathComponents(self):
        for tag in ("", "a/b", ".", ".."):
            with self.subTest(tag=tag):
                with self.assertRaises(ValueError):
                    self.store.modelPath(tag, 1)

    def testSpectrographIsOneToFour(self):
        for spectrograph in (0, 5):
            with self.subTest(spectrograph=spectrograph):
                with self.assertRaises(ValueError):
                    self.store.modelPath("m1", spectrograph)

    def testModel(self):
        alpha = Parameter(np.full((len(SHARED_TAU), 1, 1), 0.01), BlockGrid(4096, 4096))
        model = PersistenceModel(form=SumOfExponentials(SHARED_TAU, alpha=alpha),
                                 provenance={"source": "test"})
        path = self.store.writeModel(model, "sumexp-v1", 2)
        self.assertEqual(path, self.store.modelPath("sumexp-v1", 2))
        got = self.store.readModel("sumexp-v1", 2)
        np.testing.assert_array_equal(got.form.parameters["alpha"].values, alpha.values)
        self.assertEqual(got.provenance, model.provenance)

    def testModelsAreWriteOnce(self):
        # A model tag names one parameter version: a changed model gets a new tag.
        alpha = Parameter(np.full((len(SHARED_TAU), 1, 1), 0.01), BlockGrid(4096, 4096))
        model = PersistenceModel(form=SumOfExponentials(SHARED_TAU, alpha=alpha))
        self.store.writeModel(model, "sumexp-v1", 1)
        with self.assertRaises(FileExistsError):
            self.store.writeModel(model, "sumexp-v1", 1)
        self.store.writeModel(model, "sumexp-v1", 1, overwrite=True)

    def testState(self):
        state = _state(spectrograph=3)
        path = self.store.writeState(state, 20261101, 152800)
        self.assertEqual(path, self.store.statePath(state.modelTag, state.doseTag, 20261101, 152800, 3))
        got = self.store.readState(state.modelTag, state.doseTag, 20261101, 152800, 3)
        np.testing.assert_array_equal(got.trapped, state.trapped)
        self.assertEqual(got.mjd, state.mjd)

    def testReadingAStateForTheWrongDetectorFails(self):
        state = _state(spectrograph=3)
        path = self.store.writeState(state, 20261101, 152800)
        os.rename(path, self.store.statePath(state.modelTag, state.doseTag, 20261101, 152800, 1))
        with self.assertRaises(RuntimeError):
            self.store.readState(state.modelTag, state.doseTag, 20261101, 152800, 1)

    def testCheckpoints(self):
        for dayObs in (20261031, 20261101, 20261103):
            self.store.writeCheckpoint(_state(spectrograph=2), dayObs)
        self.store.writeCheckpoint(_state(spectrograph=1), 20261104)
        self.store.writeCheckpoint(_state(spectrograph=2, modelTag="other"), 20261102)
        latest = self.store.latestCheckpoint("sumexp-v1", "drpActor+histfill-202611", 2, before=20261103)
        self.assertEqual(latest, 20261101)
        self.assertIsNone(self.store.latestCheckpoint("sumexp-v1", "drpActor+histfill-202611", 2,
                                                      before=20261031))
        got = self.store.readCheckpoint("sumexp-v1", "drpActor+histfill-202611", latest, 2)
        self.assertEqual(got.spectrograph, 2)

    def testHiddenPartialFilesAreNotCheckpoints(self):
        self.store.writeCheckpoint(_state(spectrograph=2), 20261031)
        path = self.store.checkpointPath("sumexp-v1", "drpActor+histfill-202611", 20261102, 2)
        with open(path.with_name("." + path.name), "w") as fd:
            fd.write("being written")
        self.assertEqual(self.store.latestCheckpoint("sumexp-v1", "drpActor+histfill-202611", 2,
                                                     before=20261104), 20261031)

    def testImage(self):
        rng = np.random.RandomState(3)
        image = rng.normal(size=SHAPE).astype(np.float32)
        metadata = {"PERSMODL": "sumexp-v1", "PERSDOSE": "drpActor+histfill-202611",
                    "PERSSUM": 1234.5}
        path = self.store.writeImage(image, metadata, "sumexp-v1", "drpActor+histfill-202611",
                                     20261101, 152800, 4)
        self.assertEqual(path, self.store.imagePath("sumexp-v1", "drpActor+histfill-202611",
                                                    20261101, 152800, 4))
        gotImage, gotMetadata = self.store.readImage("sumexp-v1", "drpActor+histfill-202611",
                                                     20261101, 152800, 4)
        self.assertEqual(gotImage.dtype, np.float32)
        np.testing.assert_array_equal(gotImage, image)
        for key, value in metadata.items():
            self.assertEqual(gotMetadata[key], value)

    def testRelativePathsForProvenance(self):
        path = self.store.checkpointPath("m1", "d1", 20261101, 1)
        self.assertEqual(self.store.relative(path), "state/m1/d1/checkpoint-20261101-n1.fits")


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
