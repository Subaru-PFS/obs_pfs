"""Connection-contract tests for ``PfsIsrTask``.

The NIR calibrations (``h4Linearity``, ``badRefPixels``) must be *optional*
prerequisite inputs (``minimum=0``). That is what lets data be reduced when no
such calibration is available for the observation date / detector — e.g. older
n2 data taken with the previous detector, for which no h4Linearity solution
exists. In that case the quantum graph still builds, ISR warns, and reduction
proceeds without the correction rather than stopping.

The CCD ``linearizer`` is looked up per detector and is likewise optional at
the connection, since arm=n has none; ``adjustQuantum`` requires it for the
CCDs.
"""
import glob
import os
import sys
import types
import unittest

import numpy as np

import lsst.utils.tests
from lsst.ip.isr import Linearizer
from lsst.obs.pfs import PfsDevelopment, PfsSimulator, PrimeFocusSpectrograph
from lsst.obs.pfs.loadCamera import loadCamera
from lsst.utils import getPackageDir

from testUtils import HAS_DRP_STELLA, requireDrpPfsData, requireDrpStella

if HAS_DRP_STELLA:
    # isrTask imports pfs.drp.stella.crosstalk.
    from lsst.obs.pfs.isrTask import (PfsIsrConnections, PfsIsrTask, lookupDefects,
                                      relabelMediumResolutionLinearizer)


@requireDrpStella
class PfsIsrConnectionsTestCase(lsst.utils.tests.TestCase):
    def testLinearityIsOptional(self):
        """With the default config (h4.doLinearize=True) the ``h4Linearity``
        input is present but optional, so a missing calib does not block the
        quantum graph."""
        config = PfsIsrTask.ConfigClass()
        self.assertTrue(config.h4.doLinearize)
        connections = PfsIsrConnections(config=config)
        self.assertIn("linearity", connections.prerequisiteInputs)
        self.assertEqual(connections.linearity.minimum, 0)

    def testLinearityRemovedWhenDisabled(self):
        """The input is dropped entirely when linearization is disabled."""
        config = PfsIsrTask.ConfigClass()
        config.h4.doLinearize = False
        connections = PfsIsrConnections(config=config)
        self.assertNotIn("linearity", connections.prerequisiteInputs)

    def testBadRefPixelsIsOptional(self):
        """``badRefPixels`` is likewise optional under the default config."""
        config = PfsIsrTask.ConfigClass()
        self.assertTrue(config.h4.doIRPbadPixels)
        connections = PfsIsrConnections(config=config)
        self.assertIn("badRefPixels", connections.prerequisiteInputs)
        self.assertEqual(connections.badRefPixels.minimum, 0)

    def testCcdLinearizerIsLookedUpPerDetector(self):
        """With the default config (doLinearize=True) the CCD ``linearizer``
        is looked up per detector, and the connection itself is optional."""
        config = PfsIsrTask.ConfigClass()
        self.assertTrue(config.doLinearize)
        connections = PfsIsrConnections(config=config)
        self.assertIn("linearizer", connections.prerequisiteInputs)
        self.assertIn("detector", connections.linearizer.dimensions)
        self.assertEqual(connections.linearizer.minimum, 0)
        self.assertIs(connections.linearizer.lookupFunction, lookupDefects)

    def testCcdLinearizerRemovedWhenDisabled(self):
        """The input is dropped entirely when CCD linearization is disabled."""
        config = PfsIsrTask.ConfigClass()
        config.doLinearize = False
        connections = PfsIsrConnections(config=config)
        self.assertNotIn("linearizer", connections.prerequisiteInputs)

    def testCcdLinearizerRequiredForCcds(self):
        """A b, r or m quantum without a linearizer fails; arm=n needs none."""
        connections = PfsIsrConnections(config=PfsIsrTask.ConfigClass())

        def makeInputs(arm):
            raw = types.SimpleNamespace(dataId={"arm": arm})
            return {
                "ccdExposure": (connections.ccdExposure, [raw]),
                "bias": (connections.bias, []),
                "linearizer": (connections.linearizer, []),
            }

        for arm in "brm":
            with self.subTest(arm=arm), self.assertRaises(FileNotFoundError):
                connections.adjustQuantum(makeInputs(arm), {}, "isr", {"arm": arm})
        connections.adjustQuantum(makeInputs("n"), {}, "isr", {"arm": "n"})


@requireDrpStella
class InstrumentOverridesTestCase(lsst.utils.tests.TestCase):
    def testCcdLinearization(self):
        """The CCDs are linearized for PFS, but not for the simulator or LAM,
        whose data predate the curated linearizers."""
        for instrument, doLinearize in ((PrimeFocusSpectrograph(), True),
                                        (PfsSimulator(), False),
                                        (PfsDevelopment(), False)):
            with self.subTest(instrument=instrument.getName()):
                config = PfsIsrTask.ConfigClass()
                instrument.applyConfigOverrides(PfsIsrTask._DefaultName, config)
                self.assertEqual(config.doLinearize, doLinearize)


@requireDrpStella
class RelabelMediumResolutionLinearizerTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.camera = loadCamera("S")

    def makeLinearizer(self, name):
        linearizer = Linearizer()
        linearizer.updateMetadata(detector=self.camera[name])
        return linearizer

    def testMediumResolution(self):
        """The m1 linearizer takes the identity of r1, the detector an arm=m
        raw carries."""
        linearizer = self.makeLinearizer("m1")
        relabelMediumResolutionLinearizer(linearizer, self.camera["r1"])
        self.assertEqual(linearizer.getMetadata()["DET_NAME"], "r1")
        self.assertEqual(linearizer.getMetadata()["DETECTOR"], self.camera["r1"].getId())

    def testOtherDetectorsUnchanged(self):
        """Any other pairing is left for ``Linearizer.validate`` to reject."""
        for name, target in (("m2", "r1"), ("b1", "r1"), ("r2", "r1"), ("m1", "b1")):
            with self.subTest(linearizer=name, detector=target):
                linearizer = self.makeLinearizer(name)
                relabelMediumResolutionLinearizer(linearizer, self.camera[target])
                self.assertEqual(linearizer.getMetadata()["DET_NAME"], name)


@requireDrpStella
@requireDrpPfsData
class CuratedLinearizerTestCase(lsst.utils.tests.TestCase):
    def testCuratedLinearizers(self):
        """Every CCD has one curated linearizer that validates against the
        detector ISR sees, in electrons of the camera gains; m<n> has the
        curves of r<n>."""
        camera = loadCamera("S")
        root = os.path.join(getPackageDir("drp_pfs_data"), "curated", "pfs", "linearizer")
        names = sorted(f"{arm}{spectrograph}" for arm in "brm" for spectrograph in range(1, 5))
        self.assertEqual(sorted(os.listdir(root)), names)

        linearizers = {}
        for name in names:
            paths = glob.glob(os.path.join(root, name, "*.yaml"))
            self.assertEqual(len(paths), 1, name)
            linearizers[name] = Linearizer.readText(paths[0])

        for name, linearizer in linearizers.items():
            with self.subTest(detector=name):
                self.assertEqual(linearizer.getMetadata()["DETECTOR"], camera[name].getId())
                self.assertEqual(linearizer.linearityUnits, "electron")
                detector = camera["r" + name[1:]] if name.startswith("m") else camera[name]
                relabelMediumResolutionLinearizer(linearizer, detector)
                linearizer.validate(detector)
                for amp in detector:
                    ampName = amp.getName()
                    self.assertFloatsAlmostEqual(linearizer.inputGain[ampName], amp.getGain(), rtol=1e-7)
                    if name.startswith("m"):
                        np.testing.assert_array_equal(
                            linearizer.linearityCoeffs[ampName],
                            linearizers["r" + name[1:]].linearityCoeffs[ampName],
                        )


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    setup_module(sys.modules["__main__"])
    unittest.main(failfast=True)
