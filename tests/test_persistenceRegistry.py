"""Model plugins register themselves: a new plugin is one module, with no common-code edit.

Every module in ``lsst.obs.pfs.persistence.models`` is imported when the
package is, and each registers its forms with `registerModel` at import, so
dropping a plugin module into the package is all it takes to make its
``MODEL`` card readable.
"""
import os
import sys
import tempfile
import shutil
import unittest

import lsst.utils.tests

from lsst.obs.pfs.persistence.models import (MODEL_REGISTRY, PowerLaw, SumOfExponentials,
                                             importPlugins, registerModel)

PLUGIN = '''
from lsst.obs.pfs.persistence.models.base import ModelFormBase, linearIlluminate
from lsst.obs.pfs.persistence.models.registry import registerModel


@registerModel
class DroppedIn(ModelFormBase):
    modelName = "TEST_DROPPED_IN"
    version = 1
    parameterNames = ("alpha",)

    def illuminate(self, trapped, illumination, duration, params):
        return linearIlluminate(trapped, self.tau, params["alpha"], illumination, duration)
'''


class RegistryTestCase(lsst.utils.tests.TestCase):
    def testBuiltInFormsAreRegistered(self):
        self.assertIs(MODEL_REGISTRY["SUMEXP"], SumOfExponentials)
        self.assertIs(MODEL_REGISTRY["POWERLAW"], PowerLaw)

    def testDuplicateNameIsRejected(self):
        with self.assertRaises(ValueError):
            registerModel(SumOfExponentials)

    def testRegisterModelIsADecorator(self):
        self.assertIs(registerModel.__name__, "registerModel")

    def testAModuleDroppedIntoAPackageIsRegistered(self):
        root = tempfile.mkdtemp(prefix="persistencePlugins-")
        try:
            package = os.path.join(root, "droppedPlugins")
            os.mkdir(package)
            open(os.path.join(package, "__init__.py"), "w").close()
            with open(os.path.join(package, "dropped.py"), "w") as fd:
                fd.write(PLUGIN)
            with open(os.path.join(package, "_private.py"), "w") as fd:
                fd.write("raise RuntimeError('private modules are not plugins')\n")
            sys.path.insert(0, root)
            names = importPlugins("droppedPlugins", [package])
            self.assertEqual(names, ["droppedPlugins.dropped"])
            self.assertEqual(MODEL_REGISTRY["TEST_DROPPED_IN"].__name__, "DroppedIn")
        finally:
            MODEL_REGISTRY.pop("TEST_DROPPED_IN", None)
            sys.path.remove(root)
            for name in [n for n in sys.modules if n.startswith("droppedPlugins")]:
                del sys.modules[name]
            shutil.rmtree(root, ignore_errors=True)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
