import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

import lsst.utils.tests
from lsst.daf.butler import Butler, Config, DatasetType, DimensionConfig
from lsst.utils import getPackageDir
from pfs.datamodel import FluxTable, MaskHelper, Observations, PfsObject, Target, TargetType
from pfs.datamodel.drp import PfsCoadd
from lsst.obs.pfs.formatters import convertFiberArray

from testUtils import closeButler, loadScript

try:
    from pfs.drp.stella.datamodel import PfsObject as PfsObjectDrp
except ImportError:
    PfsObjectDrp = None

# Storage classes that don't require drp_stella (which isn't available when
# obs_pfs is built): the standard PfsCoadd storage class's 'single' component
# is drp_stella's PfsObject.
TEST_CONFIG = {
    "storageClasses": {
        "TestPfsObject": dict(pytype="pfs.datamodel.drp.PfsObject"),
        "TestPfsCoadd": dict(
            pytype="pfs.datamodel.drp.PfsCoadd",
            parameters=["objId", "obj_id"],
            derivedComponents=dict(single="TestPfsObject"),
        ),
    },
    "datastore": {"formatters": {"TestPfsCoadd": "lsst.obs.pfs.formatters.PfsCoaddFormatter"}},
}


def makeRepo(root: str) -> Butler:
    """Make a butler repository with the test storage classes

    Parameters
    ----------
    root : `str`
        Path at which to create the repository.

    Returns
    -------
    butler : `lsst.daf.butler.Butler`
        A writeable butler for the newly created repository.
    """
    obsPfsDir = getPackageDir("obs_pfs")
    config = Config(os.path.join(obsPfsDir, "gen3", "butler.yaml"))
    config.update(TEST_CONFIG)
    dimensionConfig = DimensionConfig(os.path.join(obsPfsDir, "gen3", "dimensions.yaml"))
    Butler.makeRepo(root, config=config, dimensionConfig=dimensionConfig)
    butler = Butler(root, writeable=True)
    loadScript("makePfsTestRepo").INSTRUMENTS["PFS"]().register(butler.registry)
    return butler


def makeCoadd(objId: list[int], length: int = 100) -> PfsCoadd:
    """Make a `PfsCoadd` with random values

    Parameters
    ----------
    objId : `list` of `int`
        Object identifiers.
    length : `int`
        Length of each spectrum.

    Returns
    -------
    coadd : `PfsCoadd`
        Coadded spectra.
    """
    rng = np.random.default_rng(12345)
    flags = MaskHelper(BAD=0)
    spectra = []
    for oo in objId:
        target = Target(1, 2, "3,4", oo, 0.1, 0.2, TargetType.SCIENCE, fiberFlux=dict(g=1.0))
        observations = Observations(
            np.array([123]),
            ["r"],
            np.array([1]),
            np.array([456]),
            np.array([oo]),
            np.zeros((1, 2)),
            np.zeros((1, 2)),
            ["2025-01-01T00:00:00"],
            np.array([900.0]),
        )
        fluxTable = FluxTable(
            np.linspace(500, 1000, length),
            np.ones(length, dtype=np.float32),
            np.ones(length, dtype=np.float32),
            np.zeros(length, dtype=np.int32),
            flags,
        )
        spectra.append(
            PfsObject(
                target,
                observations,
                np.linspace(500, 1000, length),
                rng.normal(size=length).astype(np.float32),
                np.zeros(length, dtype=np.int32),
                np.zeros(length, dtype=np.float32),
                np.ones((3, length), dtype=np.float32),
                np.eye(5, dtype=np.float32),
                flags,
                dict(FOO=1),
                fluxTable,
            )
        )
    return PfsCoadd(spectra, dict(BAR=2))


class LocalPfsObject(PfsObject):
    """A subclass of PfsObject, standing in for drp_stella's"""

    pass


class PfsTargetSpectraFormatterTestCase(lsst.utils.tests.TestCase):
    """Test reading subsets of PfsCoadd through the butler"""

    def setUp(self):
        self.root = tempfile.mkdtemp(prefix="pfsTargetSpectraFormatter-")
        self.butler = makeRepo(os.path.join(self.root, "repo"))
        self.run = "u/test/coadd"
        self.butler.registry.registerRun(self.run)
        self.objId = [10, 20, 30, 40]
        self.coadd = makeCoadd(self.objId)
        self.dataId = dict(instrument="PFS")
        for name, storageClass in (("testCoadd", "PfsCoadd"), ("testCoaddDatamodel", "TestPfsCoadd")):
            datasetType = DatasetType(name, ("instrument",), storageClass, universe=self.butler.dimensions)
            self.butler.registry.registerDatasetType(datasetType)
            self.butler.put(self.coadd, name, self.dataId, run=self.run)

    def tearDown(self):
        closeButler(self)
        shutil.rmtree(self.root, ignore_errors=True)

    def get(self, *args, **kwargs):
        """Get from the butler"""
        return self.butler.get(*args, dataId=self.dataId, collections=self.run, **kwargs)

    def assertSpectrumEqual(self, left: PfsObject, right: PfsObject):
        """Assert that two spectra are equal"""
        self.assertEqual(left.target, right.target)
        np.testing.assert_array_equal(left.flux, right.flux)
        np.testing.assert_array_equal(left.covar, right.covar)
        self.assertEqual(left.observations.visit.tolist(), right.observations.visit.tolist())
        self.assertEqual(left.metadata, right.metadata)

    def testFull(self):
        """Read everything"""
        coadd = self.get("testCoadd")
        self.assertEqual([target.objId for target in coadd], self.objId)

    def testSubset(self):
        """Read a subset of the full dataset"""
        for key in ("objId", "obj_id"):
            coadd = self.get("testCoadd", parameters={key: [40, 20]})
            self.assertEqual([target.objId for target in coadd], [20, 40])
            for objId in (20, 40):
                self.assertSpectrumEqual(coadd[objId], self.coadd[objId])
            self.assertIsNone(coadd.lsf)

        coadd = self.get("testCoadd", parameters=dict(objId=30))
        self.assertEqual([target.objId for target in coadd], [30])

        with self.assertRaises(ValueError):
            self.get("testCoadd", parameters=dict(objId=[20, 12345]))
        with self.assertRaises(ValueError):
            self.get("testCoadd", parameters=dict(objId=20, obj_id=20))

    def testSingle(self):
        """Read a single spectrum"""
        for key in ("objId", "obj_id"):
            spectrum = self.get("testCoaddDatamodel.single", parameters={key: 30})
            self.assertIsInstance(spectrum, PfsObject)
            self.assertSpectrumEqual(spectrum, self.coadd[30])
            spectrum = self.get("testCoaddDatamodel.single", parameters={key: np.int64(30)})
            self.assertSpectrumEqual(spectrum, self.coadd[30])

        with self.assertRaises(ValueError):
            self.get("testCoaddDatamodel.single", parameters=dict(objId=12345))

    def testConvertFiberArray(self):
        """Convert a spectrum to a subclass, as for drp_stella's PfsObject"""
        spectrum = self.coadd[30]
        converted = convertFiberArray(spectrum, LocalPfsObject)
        self.assertIsInstance(converted, LocalPfsObject)
        self.assertSpectrumEqual(converted, spectrum)
        np.testing.assert_array_equal(converted.covar2, spectrum.covar2)
        self.assertIs(converted.fluxTable, spectrum.fluxTable)
        self.assertIs(converted.notes, spectrum.notes)
        self.assertEqual(converted.flags.flags, spectrum.flags.flags)

        # No conversion if already the desired type, or if not a subclass
        self.assertIs(convertFiberArray(spectrum, PfsObject), spectrum)
        self.assertIs(convertFiberArray(spectrum, PfsCoadd), spectrum)

    @unittest.skipIf(PfsObjectDrp is None, "drp_stella is not available")
    def testSingleDrpStella(self):
        """Read a single spectrum with the standard storage class

        This is drp_stella's PfsObject, so this test only runs when drp_stella
        is available; testSingle and testConvertFiberArray cover the same code
        without it.
        """
        spectrum = self.get("testCoadd.single", parameters=dict(objId=30))
        self.assertIsInstance(spectrum, PfsObjectDrp)
        self.assertSpectrumEqual(spectrum, self.coadd[30])


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    setup_module(sys.modules["__main__"])
    unittest.main()
