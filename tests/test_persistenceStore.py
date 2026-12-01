"""The trap state and the file store the engine keeps its products in.

A state is the trapped charge per class per pixel at a moment on the
camera's clock, with the provenance of how it was built. The store writes it
quantised at a fixed absolute step (0.1 e- by default, int32 RICE_1 with the
step in the header); a state file may also be written losslessly, and both
kinds read back. The store lays files out as a pure function of the model
tag, dose tag, night, visit and detector, and writes them atomically.
"""
import csv
import os
import tempfile
import shutil
import unittest
from unittest import mock

import numpy as np

from astropy.io import fits

import lsst.utils.tests

from lsst.obs.pfs.persistence.grids import BlockGrid, Parameter
from lsst.obs.pfs.persistence.io import STATE_STEP, atomicPath, loadState, saveState, writeAtomic
from lsst.obs.pfs.persistence.models import SHARED_TAU, SumOfExponentials
from lsst.obs.pfs.persistence.onset import Onset
from lsst.obs.pfs.persistence.state import IntegratedVisit, PersistenceState
from lsst.obs.pfs.persistence.saturation import SaturationReads
from lsst.obs.pfs.persistence.store import PersistenceStore
from lsst.obs.pfs.persistence.types import PersistenceModel

SHAPE = (48, 40)
MJD = 61345.07610762123
#: The largest error a quantised state may carry: half a step, plus float32 rounding of values
#: up to the test states' 300 e-.
HALF_STEP = 0.5*STATE_STEP + 1e-4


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


def _unwritten():
    """A temporary file path that a refused write leaves absent."""
    return lsst.utils.tests.getTempFilePath(".fits", expectOutput=False)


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


class QuantisedStateFileTestCase(lsst.utils.tests.TestCase):
    """A state written at a fixed absolute step: int32 RICE_1, the step in the header."""

    def roundTrip(self, state, step):
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            saveState(path, state, step=step)
            with fits.open(path) as hdul:
                # A reader that knows only the float32 TRAPPED fails rather than taking the
                # stored integers for electrons.
                self.assertNotIn("TRAPPED", hdul)
                self.assertEqual(hdul["TRAPPEDQ"].header["QSTEP"], step)
                self.assertEqual(hdul["TRAPPEDQ"].data.dtype.kind, "i")
                self.assertEqual(hdul["TRAPPEDQ"].data.dtype.itemsize, 4)
            with fits.open(path, disable_image_compression=True) as hdul:
                self.assertEqual(hdul["TRAPPEDQ"].header["ZCMPTYPE"], "RICE_1")
            return loadState(path)

    def testTheStoresStepIsATenthOfAnElectron(self):
        self.assertEqual(STATE_STEP, 0.1)

    def testValuesAreTheNearestMultipleOfTheStep(self):
        state = _state()
        got = self.roundTrip(state, STATE_STEP)
        self.assertEqual(got.trapped.dtype, np.float32)
        expected = np.asarray(np.round(np.asarray(state.trapped, dtype=float)/STATE_STEP)*STATE_STEP,
                              dtype=np.float32)
        np.testing.assert_allclose(got.trapped, expected, rtol=1e-6, atol=0.0)
        error = np.abs(np.asarray(got.trapped, dtype=float) - state.trapped)
        self.assertLessEqual(error.max(), HALF_STEP)

    def testEverythingElseIsExact(self):
        state = _state()
        got = self.roundTrip(state, STATE_STEP)
        np.testing.assert_array_equal(got.tau, state.tau)
        self.assertEqual(got.mjd, state.mjd)
        self.assertEqual((got.spectrograph, got.modelTag, got.doseTag, got.checkpoint),
                         (state.spectrograph, state.modelTag, state.doseTag, state.checkpoint))
        self.assertEqual(got.visits, state.visits)
        np.testing.assert_array_equal(got.flags, state.flags)
        self.assertEqual(got.provenance, state.provenance)
        self.assertEqual(got.obsPfsVersion, state.obsPfsVersion)

    def testNegativeChargeKeepsItsSign(self):
        state = _state()
        state.trapped[0, 0, :4] = [-0.26, -0.04, 0.04, 0.26]
        got = self.roundTrip(state, STATE_STEP)
        np.testing.assert_allclose(got.trapped[0, 0, :4], [-0.3, 0.0, 0.0, 0.3], rtol=1e-6, atol=1e-7)

    def testRequantisingChangesNothing(self):
        once = self.roundTrip(_state(), STATE_STEP)
        twice = self.roundTrip(once, STATE_STEP)
        np.testing.assert_array_equal(twice.trapped, once.trapped)

    def testStepMustBePositiveAndFinite(self):
        for step in (0.0, -0.1, np.inf, np.nan):
            with self.subTest(step=step), _unwritten() as path:
                with self.assertRaises(ValueError):
                    saveState(path, _state(), step=step)

    def testNonFiniteChargeRefused(self):
        for value in (np.nan, np.inf):
            state = _state()
            state.trapped[2, 5, 7] = value
            with self.subTest(value=value), _unwritten() as path:
                with self.assertRaises(ValueError):
                    saveState(path, state, step=STATE_STEP)
                self.assertFalse(os.path.exists(path))

    def testChargeBeyondTheIntegerRangeRefused(self):
        state = _state()
        state.trapped[0, 0, 0] = 3.0e8
        with _unwritten() as path:
            with self.assertRaises(ValueError):
                saveState(path, state, step=STATE_STEP)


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
        np.testing.assert_allclose(got.trapped, state.trapped, rtol=0.0, atol=HALF_STEP)
        self.assertEqual(got.mjd, state.mjd)

    def testStatesAndCheckpointsAreWrittenAtTheStoresStep(self):
        self.assertEqual(self.store.stateStep, STATE_STEP)
        state = _state(spectrograph=3)
        paths = [self.store.writeState(state, 20261101, 152800), self.store.writeCheckpoint(state, 20261101)]
        for path in paths:
            with self.subTest(path=path.name), fits.open(path) as hdul:
                self.assertEqual(hdul["TRAPPEDQ"].header["QSTEP"], STATE_STEP)

    def testALosslessStoreIsBitForBit(self):
        store = PersistenceStore(self.root, stateStep=None)
        state = _state(spectrograph=3)
        store.writeState(state, 20261101, 152800)
        store.writeCheckpoint(state, 20261101)
        for got in (store.readState(state.modelTag, state.doseTag, 20261101, 152800, 3),
                    store.readCheckpoint(state.modelTag, state.doseTag, 20261101, 3)):
            np.testing.assert_array_equal(got.trapped, state.trapped)

    def testEitherKindOfFileReads(self):
        state = _state(spectrograph=3)
        PersistenceStore(self.root, stateStep=None).writeState(state, 20261101, 152800)
        got = self.store.readState(state.modelTag, state.doseTag, 20261101, 152800, 3)
        np.testing.assert_array_equal(got.trapped, state.trapped)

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


class SaturationReadsTestCase(lsst.utils.tests.TestCase):
    """A visit's raw reads at its saturated pixels, with the run whose image flagged them."""

    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="persistenceStore-")
        self.store = PersistenceStore(self.root)
        rng = np.random.RandomState(4)
        nPixel, ladder = 7, np.array([1, 2, 4, 8, 16, 32, 64, 85])
        self.reads = SaturationReads(
            y=rng.randint(0, 4096, nPixel), x=rng.randint(0, 4096, nPixel), reads=ladder,
            charge=np.asarray(rng.uniform(0.0, 9.0e4, (len(ladder), nPixel)), dtype=np.float32),
            unsaturated=rng.uniform(size=(len(ladder), nPixel)) > 0.5,
            top=np.asarray(rng.uniform(7.0e4, 9.0e4, nPixel), dtype=np.float32), nRead=86, width=4096)

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def assertSameReads(self, got, expected):
        for name in ("y", "x", "reads", "charge", "unsaturated", "top"):
            np.testing.assert_array_equal(getattr(got, name), getattr(expected, name), err_msg=name)
        self.assertEqual(got.charge.dtype, np.float32)
        self.assertEqual(got.unsaturated.dtype, bool)
        self.assertEqual((got.nRead, got.width), (expected.nRead, expected.width))

    def testLayout(self):
        self.assertEqual(self.store.relative(self.store.saturationPath(20250701, 128975, 1)),
                         "saturation/20250701/reads-128975-n1.fits")

    def testAVisitWithoutAFileHasNone(self):
        self.assertIsNone(self.store.readSaturation(20250701, 128975, 1))

    def testRoundTripWithTheRun(self):
        run = "u/cloomis/persistence/eval/uncorrected/e2e-20250701/20261117T092510Z"
        path = self.store.writeSaturation(self.reads, run, 20250701, 128975, 1)
        self.assertEqual(path, self.store.saturationPath(20250701, 128975, 1))
        got, collection = self.store.readSaturation(20250701, 128975, 1)
        self.assertEqual(collection, run)
        self.assertSameReads(got, self.reads)
        self.assertIsNone(self.store.readSaturation(20250701, 128975, 2))

    def testNoPixels(self):
        empty = SaturationReads(y=np.zeros(0, dtype=int), x=np.zeros(0, dtype=int), reads=self.reads.reads,
                                charge=np.zeros((8, 0), dtype=np.float32),
                                unsaturated=np.zeros((8, 0), dtype=bool), top=np.zeros(0, dtype=np.float32),
                                nRead=86, width=4096)
        self.store.writeSaturation(empty, "run/a", 20250701, 128975, 1)
        got, _ = self.store.readSaturation(20250701, 128975, 1)
        self.assertSameReads(got, empty)

    def testWriteIsAtomic(self):
        path = self.store.writeSaturation(self.reads, "run/a", 20250701, 128975, 1)
        self.assertEqual(os.listdir(path.parent), [path.name])


class OnsetTableTestCase(lsst.utils.tests.TestCase):
    """A night's fitted onsets, by visit and the run its reduced image came from."""

    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="persistenceStore-")
        self.store = PersistenceStore(self.root)
        self.onsets = {(152800, "u/run/a"): Onset(on=1.0625, off=10.5, plateau=18.6, rms=0.71, nReads=9),
                       (152801, "u/run/a"): None,
                       (152800, "u/run/b"): Onset(on=2.031, off=10.5, plateau=17.9, rms=0.66, nReads=9)}

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def testLayout(self):
        self.assertEqual(self.store.relative(self.store.onsetsPath(20261101, 3)),
                         "timing/20261101/onsets-n3.csv")

    def testANightWithoutATableHasNoOnsets(self):
        self.assertEqual(self.store.readOnsets(20261101, 3), {})

    def testRoundTripKeepsVisitsWithoutAnOnset(self):
        path = self.store.writeOnsets(self.onsets, 20261101, 3)
        self.assertEqual(path, self.store.onsetsPath(20261101, 3))
        self.assertEqual(self.store.readOnsets(20261101, 3), self.onsets)
        self.assertEqual(self.store.readOnsets(20261101, 4), {})

    def testWriteIsAtomic(self):
        path = self.store.writeOnsets(self.onsets, 20261101, 3)
        self.assertEqual(os.listdir(path.parent), [path.name])

    def testTwoWritersOfOneTable(self):
        # A second state pass writes the night's table while this one is part-way through its own.
        other = {(152802, "u/run/a"): Onset(on=1.07, off=10.5, plateau=20.1, rms=0.5, nReads=9)}
        realWriter = csv.writer
        pending = [other]

        def writer(handle):
            if pending:
                self.store.writeOnsets(pending.pop(), 20261101, 3)
            return realWriter(handle)

        with mock.patch("lsst.obs.pfs.persistence.store.csv.writer", side_effect=writer):
            path = self.store.writeOnsets(self.onsets, 20261101, 3)
        self.assertEqual(self.store.readOnsets(20261101, 3), self.onsets)
        self.assertEqual(os.listdir(path.parent), [path.name])


class AtomicWriteTestCase(lsst.utils.tests.TestCase):
    """Files reach their names whole, whoever else is writing the same one."""

    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="persistenceStore-")
        self.path = os.path.join(self.root, "reads-155756-n1.fits")

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def hdus(self, value):
        return fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(np.full((3, 4), value, dtype=np.float32),
                                                              name="IMAGE")])

    def value(self):
        with fits.open(self.path, memmap=False) as hdul:
            return float(hdul["IMAGE"].data[0, 0])

    def testEachWriterHasItsOwnHiddenFileBesideThePath(self):
        with atomicPath(self.path) as first, atomicPath(self.path) as second:
            self.assertNotEqual(first, second)
            for temporary in (first, second):
                self.assertEqual(str(temporary.parent), self.root)
                self.assertTrue(temporary.name.startswith("."))
                self.assertTrue(temporary.name.endswith(".fits"))
                temporary.write_text("whole")
        self.assertEqual(os.listdir(self.root), ["reads-155756-n1.fits"])

    def testTheFileAppearsOnlyOnceItsWriterIsDone(self):
        with atomicPath(self.path) as temporary:
            temporary.write_text("whole")
            self.assertFalse(os.path.exists(self.path))
        with open(self.path) as fd:
            self.assertEqual(fd.read(), "whole")

    def testAFailedWriteKeepsTheOlderFile(self):
        with open(self.path, "w") as fd:
            fd.write("an older file")
        with self.assertRaises(RuntimeError):
            with atomicPath(self.path) as temporary:
                temporary.write_text("half")
                raise RuntimeError("interrupted")
        with open(self.path) as fd:
            self.assertEqual(fd.read(), "an older file")
        self.assertEqual(os.listdir(self.root), ["reads-155756-n1.fits"])

    def testTwoWritersOfOneFile(self):
        # A second state pass writes and renames the same file while this one is still writing.
        realWrite = fits.HDUList.writeto
        pending = [self.hdus(2.0)]

        def writeto(hdus, *args, **kwargs):
            realWrite(hdus, *args, **kwargs)
            if pending:
                writeAtomic(pending.pop(), self.path)

        with mock.patch.object(fits.HDUList, "writeto", autospec=True, side_effect=writeto):
            writeAtomic(self.hdus(1.0), self.path)
        self.assertEqual(self.value(), 1.0)
        self.assertEqual(os.listdir(self.root), ["reads-155756-n1.fits"])


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
