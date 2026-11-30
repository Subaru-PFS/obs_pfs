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

from lsst.obs.pfs.persistence.dose import DOSE_MASK_PLANES, IDLE_EFFICIENCY, MAX_FILL_GAP, Dose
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


def _traced(masks=()):
    """A dose smooth along the trace (image y, linear) and structured across it (x, quadratic)."""
    exposure = _exposure(masks=masks)
    y, x = np.indices(SHAPE)
    exposure.image.array[:] = 1000.0 + 100.0*y + 7.0*(x - 13.0)**2
    return Dose.fromExposure(exposure)


class FillTestCase(lsst.utils.tests.TestCase):
    """A pixel BAD in one ramp only gets the light its neighbours along the trace saw.

    The dose there is the light that fell on the pixel: a flag raised by the
    readout (ASIC glitch, telegraph noise) put no charge in it, and ISR
    replaced a cosmic ray's value. The camera's static BAD set (defects)
    and pixels with no usable value (SAT, NO_DATA) stay masked.
    """

    def setUp(self):
        self.none = np.zeros(SHAPE, dtype=bool)

    def testFillablePixels(self):
        masks = [("BAD", (1, 2)), ("CR", (3, 4)), ("BAD", (3, 4)), ("SAT", (5, 6)), ("BAD", (5, 6)),
                 ("NO_DATA", (7, 8)), ("BAD", (7, 8)), ("CR", (9, 10))]
        dose = _traced(masks)
        expected = np.zeros(SHAPE, dtype=bool)
        expected[1, 2] = expected[3, 4] = expected[9, 10] = True
        np.testing.assert_array_equal(dose.fillable, expected)
        self.assertIsNone(dose.filled)
        self.assertNotIn(MAX_FILL_GAP, (0, 1))

    def testIsolatedPixelIsTheMeanOfThoseAboveAndBelow(self):
        dose = _traced([("BAD", (5, 6))])
        filled = dose.withFill(self.none)
        self.assertEqual(filled.charge[5, 6], 0.5*(dose.charge[4, 6] + dose.charge[6, 6]))
        self.assertNotEqual(filled.charge[5, 6], 0.5*(dose.charge[5, 5] + dose.charge[5, 7]))
        self.assertFalse(filled.mask.any())
        expected = np.zeros(SHAPE, dtype=bool)
        expected[5, 6] = True
        np.testing.assert_array_equal(filled.filled, expected)
        others = ~expected
        np.testing.assert_array_equal(filled.charge[others], dose.charge[others])
        self.assertEqual(filled.charge.dtype, np.float32)

    def testRunsAlongTheTraceAreInterpolatedLinearly(self):
        dose = _traced([("BAD", (y, 3)) for y in range(8, 8 + MAX_FILL_GAP)])
        filled = dose.withFill(self.none)
        y = np.arange(8, 8 + MAX_FILL_GAP)
        np.testing.assert_allclose(filled.charge[y, 3], 1000.0 + 100.0*y + 7.0*(3 - 13.0)**2, rtol=1e-6)
        self.assertTrue(filled.filled[y, 3].all())
        self.assertFalse(filled.mask.any())

    def testLongerRunsStayMasked(self):
        run = [("BAD", (y, 3)) for y in range(8, 8 + MAX_FILL_GAP + 1)]
        filled = _traced(run).withFill(self.none)
        self.assertFalse(filled.filled.any())
        self.assertTrue(filled.mask[8:8 + MAX_FILL_GAP + 1, 3].all())

    def testStaticPixelsStayMasked(self):
        # (5, 6) is a defect; (6, 6), BAD in this ramp only, is filled from (4, 6) and (7, 6).
        dose = _traced([("BAD", (5, 6)), ("BAD", (6, 6))])
        static = np.zeros(SHAPE, dtype=bool)
        static[5, 6] = True
        filled = dose.withFill(static)
        self.assertTrue(filled.mask[5, 6])
        self.assertFalse(filled.filled[5, 6])
        self.assertTrue(filled.filled[6, 6])
        self.assertAlmostEqual(filled.charge[6, 6], 1000.0 + 600.0 + 7.0*49.0, places=3)
        self.assertEqual(filled.charge[5, 6], dose.charge[5, 6])

    def testSaturatedAndNoDataStayMasked(self):
        filled = _traced([("SAT", (5, 6)), ("BAD", (5, 6)), ("NO_DATA", (9, 2))]).withFill(self.none)
        self.assertTrue(filled.mask[5, 6] and filled.mask[9, 2])
        self.assertFalse(filled.filled.any())

    def testRunsAtTheEdgeStayMasked(self):
        filled = _traced([("BAD", (0, 2)), ("BAD", (SHAPE[0] - 1, 2))]).withFill(self.none)
        self.assertFalse(filled.filled.any())
        self.assertTrue(filled.mask[0, 2] and filled.mask[SHAPE[0] - 1, 2])

    def testOneOffFraction(self):
        dose = _traced([("BAD", (1, 1)), ("BAD", (2, 2)), ("CR", (3, 3)), ("SAT", (4, 4))])
        static = np.zeros(SHAPE, dtype=bool)
        static[1, 1] = True
        self.assertEqual(dose.oneOffFraction(static), 2/np.prod(SHAPE))

    def testScaledKeepsTheFill(self):
        filled = _traced([("BAD", (5, 6))]).withFill(self.none)
        half = filled.scaled(0.5)
        np.testing.assert_array_equal(half.filled, filled.filled)
        np.testing.assert_array_equal(half.mask, filled.mask)


class BoundTestCase(lsst.utils.tests.TestCase):
    """A saturated pixel's dose is a lower bound from its raw reads.

    ISR interpolates over a SAT pixel, so the image there is not its charge.
    Given the bound, the pixel is illuminated with it and marked as bounded;
    without one it stays masked.
    """

    def setUp(self):
        self.masks = [("SAT", (5, 6)), ("BAD", (5, 6)), ("SAT", (6, 6)), ("BAD", (6, 6)), ("BAD", (7, 6))]
        self.dose = Dose.fromExposure(_exposure(masks=self.masks))

    def testTheDoseKnowsItsSaturatedPixels(self):
        expected = np.zeros(SHAPE, dtype=bool)
        expected[5, 6] = expected[6, 6] = True
        np.testing.assert_array_equal(self.dose.saturated, expected)
        self.assertIsNone(self.dose.bounded)
        np.testing.assert_array_equal(Dose.fromExposure(_exposure()).saturated, np.zeros(SHAPE, dtype=bool))

    def testBoundedPixelsTakeTheBoundAndAreNoLongerMasked(self):
        ys, xs = np.array([5, 6]), np.array([6, 6])
        bounded = self.dose.withBound(ys, xs, np.array([9.0e4, 1.2e5]))
        self.assertEqual(bounded.charge.dtype, np.float32)
        self.assertEqual(bounded.charge[5, 6], np.float32(9.0e4))
        self.assertEqual(bounded.charge[6, 6], np.float32(1.2e5))
        expected = np.zeros(SHAPE, dtype=bool)
        expected[5, 6] = expected[6, 6] = True
        np.testing.assert_array_equal(bounded.bounded, expected)
        np.testing.assert_array_equal(bounded.mask, self.dose.mask & ~expected)
        other = ~expected
        np.testing.assert_array_equal(bounded.charge[other], self.dose.charge[other])
        # The dose it came from is unchanged.
        self.assertTrue(self.dose.mask[5, 6])
        self.assertIsNone(self.dose.bounded)

    def testOnlySaturatedPixelsCanBeBounded(self):
        with self.assertRaises(ValueError):
            self.dose.withBound(np.array([7]), np.array([6]), np.array([9.0e4]))

    def testAPixelWithoutABoundStaysMasked(self):
        bounded = self.dose.withBound(np.array([5]), np.array([6]), np.array([9.0e4]))
        self.assertFalse(bounded.mask[5, 6])
        self.assertTrue(bounded.mask[6, 6])
        self.assertFalse(bounded.bounded[6, 6])

    def testABadPixelBesideBoundedOnesIsFilledFromThem(self):
        bounded = self.dose.withBound(np.array([5, 6]), np.array([6, 6]), np.array([9.0e4, 1.2e5]))
        filled = bounded.withFill(np.zeros(SHAPE, dtype=bool))
        self.assertTrue(filled.filled[7, 6])
        self.assertAlmostEqual(float(filled.charge[7, 6]),
                               0.5*(1.2e5 + float(self.dose.charge[8, 6])), delta=1.0)
        self.assertFalse(filled.filled[5, 6])
        np.testing.assert_array_equal(filled.bounded, bounded.bounded)

    def testScalingKeepsTheBoundedPixels(self):
        bounded = self.dose.withBound(np.array([5]), np.array([6]), np.array([9.0e4]))
        scaled = bounded.scaled(0.5)
        np.testing.assert_array_equal(scaled.bounded, bounded.bounded)
        self.assertEqual(scaled.charge[5, 6], np.float32(4.5e4))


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
