"""Tests of pickling of the classes that carry data products

Every python type for a butler storage class (as defined in
``gen3/butler.yaml``) provided by obs_pfs should have its pickling tested;
``testCoverage`` checks this.
"""

import os
import pickle
import sys
import unittest

import numpy as np
import yaml

import lsst.utils
import lsst.utils.tests
from lsst.afw.image import ImageF
from lsst.daf.base import PropertyList
from lsst.obs.pfs.h4Linearity import Diagnostics, LinearityCorrection, PolynomialModel
from lsst.obs.pfs.imageCube import ImageCube
from lsst.obs.pfs.nirBadRefPixels import NirBadRefPixels
from lsst.obs.pfs.raw import PfsRaw
from pfs.datamodel.tests import assertObjectsEqual, assertPickleRoundTrip

# Where the pickling of each python type for a butler storage class is tested
PICKLE_TESTS = {
    "lsst.obs.pfs.h4Linearity.LinearityCorrection": "testLinearityCorrection",
    "lsst.obs.pfs.imageCube.ImageCube": "testImageCube*",
    "lsst.obs.pfs.nirBadRefPixels.NirBadRefPixels": "testNirBadRefPixels",
    "lsst.obs.pfs.nirLinearity.NirLinearity": "none: disabled (can't be constructed)",
    "lsst.obs.pfs.raw.PfsRaw": "testPfsRaw",
}


class PickleTestCase(lsst.utils.tests.TestCase):
    """Test that the classes that carry data products can be pickled"""

    def setUp(self):
        self.rng = np.random.default_rng(12345)
        self.metadata = PropertyList()
        self.metadata.set("FOO", "BAR")
        self.metadata.set("BAZ", 42)
        self.numImages = 3
        self.dims = (8, 5)

    def makeImage(self, index: int) -> ImageF:
        """Make an image with values that depend on the index"""
        return ImageF(np.full(self.dims, float(index), dtype=np.float32))

    def assertImageCubeEqual(self, left: ImageCube, right: ImageCube):
        """Assert that two ImageCubes are equal"""
        self.assertEqual(left.getNumReads(), right.getNumReads())
        self.assertEqual(left.metadata, right.metadata)
        self.assertEqual(set(left._images), set(right._images))  # Same images cached
        for ii in range(left.getNumReads()):
            self.assertFloatsEqual(left.getReadArray(ii), right.getReadArray(ii))

    def testImageCubeInMemory(self):
        """Test pickling of an in-memory ImageCube"""
        cube = ImageCube.empty(self.metadata)
        for ii in range(self.numImages):
            cube[ii] = self.makeImage(ii)
        cube.nreads = self.numImages
        self.checkImageCube(cube)

        data = np.stack([self.makeImage(ii).array for ii in range(self.numImages)])
        self.checkImageCube(ImageCube.fromCube(data, self.metadata))

    def testImageCubeFile(self):
        """Test pickling of an ImageCube backed by a file"""
        data = np.stack([self.makeImage(ii).array for ii in range(self.numImages)])
        with lsst.utils.tests.getTempFilePath(".fits") as filename:
            ImageCube.fromCube(data, self.metadata).writeFits(filename)
            with ImageCube.fromFile(filename) as cube:
                self.checkImageCube(cube)  # Nothing read yet
                cube[1]  # Read and cache an image
                cube[2] = self.makeImage(123)  # Set an image
                copy = self.checkImageCube(cube)
                self.assertFloatsEqual(copy[0].array, 0.0)
                self.assertFloatsEqual(copy[2].array, 123.0)
                del copy  # Close the file

    def checkImageCube(self, cube: ImageCube) -> ImageCube:
        """Check that an ImageCube can be pickled"""
        copy = pickle.loads(pickle.dumps(cube))
        self.assertIsInstance(copy, ImageCube)
        self.assertImageCubeEqual(cube, copy)
        return copy

    def testPfsRaw(self):
        """Test pickling of PfsRaw

        The cached detector, ObservationInfo and VisitInfo are not pickled,
        since they can be regenerated from the metadata.
        """
        raw = PfsRaw("/path/to/PFSA12345678.fits", "F")
        copy = assertPickleRoundTrip(self, raw)
        self.assertIsNone(copy._metadata)

        raw._metadata = self.metadata
        raw._detector = object()  # Not pickleable
        copy = pickle.loads(pickle.dumps(raw))
        self.assertIsInstance(copy, PfsRaw)
        self.assertEqual(copy.path, raw.path)
        self.assertEqual(copy.pfsCategory, raw.pfsCategory)
        self.assertEqual(copy.metadata, raw.metadata)
        self.assertIsNone(copy._detector)

    def testNirBadRefPixels(self):
        """Test pickling of NirBadRefPixels"""
        pixels = NirBadRefPixels(np.array([1, 23, 456]), self.metadata)
        copy = pickle.loads(pickle.dumps(pixels))
        self.assertIsInstance(copy, NirBadRefPixels)
        np.testing.assert_array_equal(copy.pixels, pixels.pixels)
        self.assertEqual(copy.pixels.dtype, pixels.pixels.dtype)
        self.assertEqual(copy.metadata, pixels.metadata)

    def testLinearityCorrection(self):
        """Test pickling of LinearityCorrection"""
        height, width = self.dims
        shape = (height, width)
        diagnostics = Diagnostics(
            residualRms=self.rng.uniform(size=shape).astype(np.float32),
            maxAbsResidual=self.rng.uniform(size=shape).astype(np.float32),
            nPointsUsed=np.full(shape, 10, dtype=np.int32),
            monotonic=self.rng.uniform(size=shape) > 0.5,
            conditionNumber=self.rng.uniform(size=shape).astype(np.float32),
            summary={"key": "value"},
        )
        correction = LinearityCorrection(
            model=PolynomialModel(order=2),
            coefficients=self.rng.uniform(size=(3, height, width)).astype(np.float32),
            fitMin=np.zeros(shape, dtype=np.float32),
            fitMax=np.full(shape, 100.0, dtype=np.float32),
            badPixelMask=(self.rng.uniform(size=shape) > 0.9).astype(np.uint8),
            diagnostics=diagnostics,
        )
        copy = assertPickleRoundTrip(self, correction)
        assertObjectsEqual(self, copy.diagnostics, correction.diagnostics)

    def testCoverage(self):
        """Test that every obs_pfs storage class has its pickling tested

        The python types for the storage classes are read from
        ``gen3/butler.yaml``, and compared with ``PICKLE_TESTS``.
        """
        filename = os.path.join(lsst.utils.getPackageDir("obs_pfs"), "gen3", "butler.yaml")
        with open(filename) as fd:
            config = yaml.safe_load(fd)
        pytypes = set()
        for storageClass in config["storageClasses"].values():
            pytype = storageClass.get("pytype") if isinstance(storageClass, dict) else None
            if pytype and pytype.startswith("lsst.obs.pfs."):
                pytypes.add(pytype)
        self.assertGreater(len(pytypes), 0)
        self.assertEqual(
            pytypes - set(PICKLE_TESTS), set(), "Storage class python types without pickle tests"
        )


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    setup_module(sys.modules["__main__"])
    unittest.main()
