"""Doses: the charge a read-out exposure collected, from its ``postISRCCD``.

NIR ISR never flat-fields, so the ``postISRCCD`` image is the collected
charge, e-. ISR records the reads it used and whether it fitted them UTR or
took a CDS difference (``H4READ0``, ``H4READ1``, ``H4UTRWT``), so the engine
can predict the release over exactly those reads and take it off the dose:
the same quantity the correction subtracts.
"""
import types
import unittest

import numpy as np

import lsst.afw.image as afwImage
import lsst.utils.tests

from lsst.obs.pfs.persistence.dose import DOSE_MASK_PLANES, IDLE_EFFICIENCY, Dose
from lsst.obs.pfs.persistence.engine import RampReads, rampImageKernel
from lsst.obs.pfs.persistence.grids import BlockGrid, Parameter
from lsst.obs.pfs.persistence.models import SumOfExponentials
from lsst.obs.pfs.persistence.state import PersistenceState
from lsst.obs.pfs.persistence.task import PersistenceTask
from lsst.obs.pfs.persistence.types import PersistenceModel

SHAPE = (20, 32)
TAU = np.array([3.16, 31.6, 316.0, 3160.0, 31600.0])
MJD = 61345.1
GAIN = 2.1


def _exposure(visit=152800, utr=True, r0=1, r1=132, frame=7.00758, irpN=4, masks=(), **drop):
    exposure = afwImage.ExposureF(SHAPE[1], SHAPE[0])
    exposure.image.array[:] = np.random.RandomState(visit).uniform(0.0, 5e4, size=SHAPE)
    afwImage.Mask.addMaskPlane("RATE_UNSTABLE")
    for plane, (y, x) in masks:
        exposure.mask.array[y, x] |= exposure.mask.getPlaneBitMask(plane)
    metadata = exposure.getMetadata()
    cards = {"W_VISIT": visit, "W_H4FRMT": frame, "W_H4IRPN": irpN, "H4READ0": r0, "H4READ1": r1,
             "H4UTRWT": utr}
    for key, value in cards.items():
        if key not in drop:
            metadata.set(key, value)
    return exposure


class DoseFromExposureTestCase(lsst.utils.tests.TestCase):
    def testChargeIsTheImage(self):
        exposure = _exposure()
        dose = Dose.fromExposure(exposure)
        self.assertEqual(dose.visit, 152800)
        self.assertEqual(dose.charge.dtype, np.float32)
        np.testing.assert_array_equal(dose.charge, exposure.image.array)
        self.assertEqual(dose.shape, SHAPE)

    def testMaskPlanes(self):
        masks = [("BAD", (1, 2)), ("SAT", (3, 4)), ("CR", (5, 6)), ("NO_DATA", (7, 8)),
                 ("RATE_UNSTABLE", (9, 10)), ("DETECTED", (11, 12))]
        dose = Dose.fromExposure(_exposure(masks=masks))
        expected = np.zeros(SHAPE, dtype=bool)
        for plane, (y, x) in masks:
            expected[y, x] = plane in DOSE_MASK_PLANES
        np.testing.assert_array_equal(dose.mask, expected)
        self.assertNotIn("RATE_UNSTABLE", DOSE_MASK_PLANES)    # release tilts the ramp: signal

    def testUtrUsesTheReadsAfterTheFirst(self):
        dose = Dose.fromExposure(_exposure(utr=True, r0=1, r1=132))
        self.assertEqual(dose.estimator, "utr")
        self.assertEqual(dose.reads, tuple(range(2, 133)))

    def testCdsUsesItsTwoReads(self):
        dose = Dose.fromExposure(_exposure(utr=False, r0=0, r1=13))
        self.assertEqual(dose.estimator, "cds")
        self.assertEqual(dose.reads, (0, 13))

    def testFrameIsTheTrueFrame(self):
        self.assertAlmostEqual(Dose.fromExposure(_exposure(visit=152445, frame=6.92393)).frame,
                               7.00762, places=9)
        self.assertEqual(Dose.fromExposure(_exposure(visit=152800, frame=7.00758)).frame, 7.00758)

    def testMissingReadCardsAreLoudErrors(self):
        for card in ("H4READ0", "H4READ1", "H4UTRWT", "W_H4FRMT"):
            with self.subTest(card=card):
                with self.assertRaises(RuntimeError):
                    Dose.fromExposure(_exposure(**{card: True}))

    def testRampAtReadZero(self):
        dose = Dose.fromExposure(_exposure())
        ramp = dose.ramp(MJD)
        self.assertEqual(ramp, RampReads(read0=MJD, frame=dose.frame, reads=dose.reads,
                                         estimator="utr", width=SHAPE[1]))

    def testScaled(self):
        dose = Dose.fromExposure(_exposure(masks=[("BAD", (1, 1))]))
        half = dose.scaled(0.5)
        self.assertEqual(half.charge.dtype, np.float32)
        np.testing.assert_array_equal(half.charge, np.asarray(0.5*dose.charge, dtype=np.float32))
        np.testing.assert_array_equal(half.mask, dose.mask)
        self.assertEqual((half.visit, half.reads, half.estimator, half.frame),
                         (dose.visit, dose.reads, dose.estimator, dose.frame))
        self.assertFalse(np.shares_memory(half.charge, dose.charge))


class IdleEfficiencyTestCase(lsst.utils.tests.TestCase):
    def testHiddenDosePolicy(self):
        self.assertEqual(IDLE_EFFICIENCY, {1: 0.87, 2: 0.65, 3: 0.53, 4: 0.73})


class ReleaseMatchesCorrectionTestCase(lsst.utils.tests.TestCase):
    """The release taken off a dose is the release ISR's correction subtracts."""

    def setUp(self):
        trapped = np.random.RandomState(3).uniform(0.0, 400.0, size=(len(TAU),) + SHAPE)
        self.state = PersistenceState(trapped=np.asarray(trapped, dtype=np.float32), tau=TAU, mjd=MJD,
                                      spectrograph=1, modelTag="m", doseTag="d")
        alpha = Parameter(np.full((len(TAU), 1, 1), 0.01), BlockGrid(*SHAPE))
        self.model = PersistenceModel(form=SumOfExponentials(TAU, alpha=alpha))
        self.task = PersistenceTask()

    def _raw(self, frame):
        amp = types.SimpleNamespace(getGain=lambda: GAIN)
        return types.SimpleNamespace(frameTime=frame, detector=[amp])

    def _engineRelease(self, dose):
        kernel = rampImageKernel(TAU, dose.ramp(self.state.mjd), self.state.mjd)
        return np.einsum("cyx,cx->yx", np.asarray(self.state.trapped, dtype=float), kernel)

    def testUtr(self):
        r0, r1 = 1, 30
        dose = Dose.fromExposure(_exposure(utr=True, r0=r0, r1=r1))
        cube = np.zeros(SHAPE + (r1 - r0,), dtype=np.float32)
        image = self.task.correct(self._raw(dose.frame), cube, self.state, self.model, r0)
        np.testing.assert_allclose(self._engineRelease(dose), image, rtol=2e-6, atol=1e-4)

    def testCds(self):
        r0, r1 = 0, 13
        dose = Dose.fromExposure(_exposure(utr=False, r0=r0, r1=r1))
        image = np.zeros(SHAPE, dtype=np.float32)
        release = self.task.correctImage(self._raw(dose.frame), image, self.state, self.model, r0, r1)
        np.testing.assert_allclose(self._engineRelease(dose), release, rtol=2e-6, atol=1e-4)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
