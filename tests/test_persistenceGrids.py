"""Parameter grids: model coefficients on any granularity, expanded to pixels.

Dose, state and correction are always per pixel; a model's coefficients are
not. Each parameter declares a grid mapping pixels to the units it varies
over, and the engine expands it to the pixels of a row band before calling
the model, so a model only ever sees per-pixel arrays.
"""
import unittest

import numpy as np
from astropy.io import fits

import lsst.utils.tests

from lsst.obs.pfs.persistence.grids import (BlockGrid, LabelGrid, Parameter,
                                            expandParameters, parametersToHdus,
                                            parametersFromHdus)

SHAPE = (64, 48)


def _perPixel(parameter, shape=SHAPE):
    """Write a parameter out pixel by pixel, the slow and obvious way."""
    height, width = shape
    out = np.full(parameter.values.shape[:-parameter.grid.nUnitAxes] + shape, np.nan)
    for y in range(height):
        for x in range(width):
            if isinstance(parameter.grid, BlockGrid):
                out[..., y, x] = parameter.values[..., y//parameter.grid.by, x//parameter.grid.bx]
            else:
                label = parameter.grid.labels[y, x]
                if label >= 0:
                    out[..., y, x] = parameter.values[..., label]
    return out


class BlockGridTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.rng = np.random.RandomState(12345)

    def testUnitShapeCoversTheImage(self):
        self.assertEqual(BlockGrid(1, 1).unitShape(SHAPE), SHAPE)
        self.assertEqual(BlockGrid(32, 1).unitShape(SHAPE), (2, 48))
        self.assertEqual(BlockGrid(30, 7).unitShape(SHAPE), (3, 7))  # partial blocks at the edge
        self.assertEqual(BlockGrid(*SHAPE).unitShape(SHAPE), (1, 1))

    def testExpansionMatchesPixelByPixel(self):
        for by, bx in [(1, 1), (32, 1), (16, 16), (30, 7), SHAPE]:
            with self.subTest(by=by, bx=bx):
                grid = BlockGrid(by, bx)
                values = self.rng.uniform(size=(3,) + grid.unitShape(SHAPE))
                parameter = Parameter(values, grid)
                np.testing.assert_array_equal(parameter.expand(SHAPE), _perPixel(parameter))

    def testBandIsTheSameRowsOfTheWholeFrame(self):
        grid = BlockGrid(16, 4)
        parameter = Parameter(self.rng.uniform(size=grid.unitShape(SHAPE)), grid)
        whole = parameter.expand(SHAPE)
        for rows in (slice(0, 10), slice(13, 40), slice(60, 64)):
            with self.subTest(start=rows.start, stop=rows.stop):
                np.testing.assert_array_equal(parameter.expand(SHAPE, rows), whole[rows])

    def testPerPixelGridIsTheIdentity(self):
        values = self.rng.uniform(size=(2,) + SHAPE)
        np.testing.assert_array_equal(Parameter(values, BlockGrid(1, 1)).expand(SHAPE), values)

    def testWrongUnitShapeIsRejected(self):
        with self.assertRaises(ValueError):
            Parameter(np.zeros((3, 5)), BlockGrid(32, 1)).expand(SHAPE)

    def testNonPositiveBlockIsRejected(self):
        for by, bx in [(0, 1), (1, -2)]:
            with self.subTest(by=by, bx=bx):
                with self.assertRaises(ValueError):
                    BlockGrid(by, bx)


class LabelGridTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.rng = np.random.RandomState(54321)
        self.labels = self.rng.randint(-1, 5, size=SHAPE).astype(np.int32)
        self.grid = LabelGrid(self.labels)

    def testUnitShapeIsTheNumberOfLabels(self):
        self.assertEqual(self.grid.unitShape(SHAPE), (5,))

    def testExpansionMatchesPixelByPixel(self):
        parameter = Parameter(self.rng.uniform(size=(2, 5)), self.grid)
        np.testing.assert_array_equal(parameter.expand(SHAPE), _perPixel(parameter))

    def testPixelsInNoGroupAreNan(self):
        got = Parameter(self.rng.uniform(size=5), self.grid).expand(SHAPE)
        self.assertTrue(np.all(np.isnan(got[self.labels < 0])))
        self.assertTrue(np.all(np.isfinite(got[self.labels >= 0])))

    def testBandIsTheSameRowsOfTheWholeFrame(self):
        parameter = Parameter(self.rng.uniform(size=5), self.grid)
        whole = parameter.expand(SHAPE)
        np.testing.assert_array_equal(parameter.expand(SHAPE, slice(20, 37)), whole[20:37])

    def testLabelGridEqualsTheBlockGridItDescribes(self):
        # Labels drawn as 16x16 tiles describe the same partition as BlockGrid(16, 16).
        y, x = np.indices(SHAPE)
        tiles = (y//16)*3 + x//16
        values = self.rng.uniform(size=(4, 3))
        byBlock = Parameter(values, BlockGrid(16, 16)).expand(SHAPE)
        byLabel = Parameter(values.reshape(-1), LabelGrid(tiles.astype(np.int32))).expand(SHAPE)
        np.testing.assert_array_equal(byLabel, byBlock)

    def testWrongImageShapeIsRejected(self):
        with self.assertRaises(ValueError):
            Parameter(np.zeros(5), self.grid).expand((32, 48))

    def testWrongNumberOfLabelsIsRejected(self):
        with self.assertRaises(ValueError):
            Parameter(np.zeros(4), self.grid).expand(SHAPE)


class ExpandParametersTestCase(lsst.utils.tests.TestCase):
    def testEveryParameterIsExpandedToTheBand(self):
        rng = np.random.RandomState(1)
        parameters = {
            "alpha": Parameter(rng.uniform(size=(3, 2, 48)), BlockGrid(32, 1)),
            "scale": Parameter(rng.uniform(size=(1, 1)), BlockGrid(*SHAPE)),
        }
        got = expandParameters(parameters, SHAPE, slice(8, 24))
        self.assertEqual(set(got), {"alpha", "scale"})
        self.assertEqual(got["alpha"].shape, (3, 16, 48))
        self.assertEqual(got["scale"].shape, (16, 48))


class FitsTestCase(lsst.utils.tests.TestCase):
    def roundTrip(self, parameters):
        hdus = fits.HDUList([fits.PrimaryHDU()] + parametersToHdus(parameters))
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            hdus.writeto(path)
            with fits.open(path) as hdul:
                return parametersFromHdus(hdul, list(parameters))

    def testBitForBit(self):
        rng = np.random.RandomState(2)
        labels = rng.randint(-1, 3, size=SHAPE).astype(np.int32)
        shared = LabelGrid(labels)
        parameters = {
            "alpha": Parameter(rng.uniform(size=(3, 2, 48)), BlockGrid(32, 1)),
            "index": Parameter(rng.uniform(size=(1, 1)), BlockGrid(*SHAPE)),
            "dsat": Parameter(rng.uniform(size=(3,)), shared),
            "beta": Parameter(rng.uniform(size=(2, 3)), shared),
        }
        got = self.roundTrip(parameters)
        self.assertEqual(list(got), list(parameters))
        for name, parameter in parameters.items():
            with self.subTest(name=name):
                self.assertEqual(got[name].values.dtype, parameter.values.dtype)
                np.testing.assert_array_equal(got[name].values, parameter.values)
                self.assertEqual(got[name].grid, parameter.grid)

    def testSharedLabelsAreWrittenOnce(self):
        labels = np.zeros(SHAPE, dtype=np.int32)
        shared = LabelGrid(labels)
        hdus = parametersToHdus({"a": Parameter(np.ones(1), shared),
                                 "b": Parameter(np.ones(1), shared)})
        self.assertEqual(sum(hdu.name.startswith("LABELS") for hdu in hdus), 1)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
