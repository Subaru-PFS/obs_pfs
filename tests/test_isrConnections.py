"""Connection-contract tests for ``PfsIsrTask``.

The NIR calibrations (``h4Linearity``, ``badRefPixels``) must be *optional*
prerequisite inputs (``minimum=0``). That is what lets data be reduced when no
such calibration is available for the observation date / detector — e.g. older
n2 data taken with the previous detector, for which no h4Linearity solution
exists. In that case the quantum graph still builds, ISR warns, and reduction
proceeds without the correction rather than stopping.
"""
import sys
import unittest

import lsst.utils.tests

from testUtils import HAS_DRP_STELLA, requireDrpStella

if HAS_DRP_STELLA:
    # isrTask imports pfs.drp.stella.crosstalk.
    from lsst.obs.pfs.isrTask import PfsIsrConnections, PfsIsrTask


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

    def testPersistenceIsOffByDefault(self):
        """Persistence correction is opt-in.

        The coefficients are fitted from partial illumination of the
        detector, so until coverage is real the correction must not be
        applied to pixels that never constrained it.
        """
        config = PfsIsrTask.ConfigClass()
        self.assertFalse(config.h4.doPersistence)
        connections = PfsIsrConnections(config=config)
        self.assertNotIn("persistenceModel", connections.prerequisiteInputs)
        self.assertNotIn("persistenceState", connections.inputs)

    def testPersistenceModelIsOptionalWhenEnabled(self):
        """Enabled, the model is present but optional, like the other calibs."""
        config = PfsIsrTask.ConfigClass()
        config.h4.doPersistence = True
        connections = PfsIsrConnections(config=config)
        self.assertIn("persistenceModel", connections.prerequisiteInputs)
        self.assertEqual(connections.persistenceModel.minimum, 0)

    def testPersistenceStateIsAnOrdinaryInput(self):
        """The per-visit state comes from a task in the same pipeline, not
        from a calib collection, so it is an Input rather than a
        PrerequisiteInput."""
        config = PfsIsrTask.ConfigClass()
        config.h4.doPersistence = True
        connections = PfsIsrConnections(config=config)
        self.assertIn("persistenceState", connections.inputs)
        self.assertEqual(
            set(connections.persistenceState.dimensions),
            {"instrument", "visit", "arm", "spectrograph"})


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    setup_module(sys.modules["__main__"])
    unittest.main(failfast=True)
