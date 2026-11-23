"""When the light starts in a ramp, from its first reads.

Read j samples image column x at ``read0 + (j + x/W)*frame``, so the step from
read j to read j + 1 holds ``clip(j + 1 + x/W - on, 0, 1)`` of a full read's
light when the light starts ``on`` frames after read 0: the column a step
starts to brighten at gives ``on`` to a small fraction of a frame.
"""
import unittest

import numpy as np

import lsst.utils.tests

from lsst.obs.pfs.persistence.onset import Onset, columnSignals, fitOnset, lightFractions, measureOnset

HEIGHT, WIDTH = 256, 320
N_BIN = 8
N_READ = 9


def _ramp(on, off=np.inf, rate=40.0, noise=1.0, seed=3, nRead=N_READ):
    """Raw reads of a ramp lit from ``on`` to ``off`` (frames after read 0), and its lit image.

    A tenth of the pixels (every tenth row) are lit; every read and channel has
    its own offset, as raw reads do before the reference-pixel correction.
    """
    rng = np.random.RandomState(seed)
    lit = np.zeros((HEIGHT, WIDTH), dtype=bool)
    lit[::10] = True
    image = np.where(lit, rate, 0.0) + rng.normal(0.0, 0.01, (HEIGHT, WIDTH))
    time = np.arange(nRead)[:, None, None] + (np.arange(WIDTH)/WIDTH)[None, None, :]
    light = np.clip(time - on, 0.0, None) - np.clip(time - off, 0.0, None)
    reads = 1000.0 + light*np.where(lit, rate, 0.0)[None] + rng.normal(0.0, noise, (nRead, HEIGHT, WIDTH))
    for channel in range(0, HEIGHT, 128):
        reads[:, channel:channel + 128] += rng.normal(0.0, 30.0, (nRead, 1, 1))
    return np.asarray(reads, dtype=np.float32), image


class LightFractionsTestCase(lsst.utils.tests.TestCase):
    def testAStepHoldsTheLightSinceTheOnset(self):
        centres = np.array([0.25, 0.75])
        fractions = lightFractions(1.5, np.inf, 4, centres)
        self.assertEqual(fractions.shape, (4, 2))
        # Step j runs from j + c to j + 1 + c: the light started at 1.5.
        self.assertFloatsAlmostEqual(fractions[:, 0], np.array([0.0, 0.75, 1.0, 1.0]), atol=1e-12)
        self.assertFloatsAlmostEqual(fractions[:, 1], np.array([0.25, 1.0, 1.0, 1.0]), atol=1e-12)

    def testTheLightEnds(self):
        fractions = lightFractions(0.5, 2.0, 4, np.array([0.0]))
        self.assertFloatsAlmostEqual(fractions[:, 0], np.array([0.5, 1.0, 0.0, 0.0]), atol=1e-12)


class ColumnSignalsTestCase(lsst.utils.tests.TestCase):
    def testTheLitPixelsStepWithTheReadsOffsetsRemoved(self):
        reads, image = _ramp(1.3, noise=0.0)
        signal = columnSignals(np.diff(reads, axis=0), image, np.ones(image.shape, dtype=bool), nBin=N_BIN)
        self.assertEqual(signal.shape, (N_READ - 1, N_BIN))
        centres = (np.arange(N_BIN) + 0.5)/N_BIN
        expected = 40.0*lightFractions(1.3, np.inf, N_READ - 1, centres)
        # A bin's median pixel sits within half a bin of its centre.
        self.assertFloatsAlmostEqual(signal, expected, atol=40.0*0.5/N_BIN + 1e-3)
        self.assertFloatsAlmostEqual(signal[3:], expected[3:], atol=1e-3)

    def testPixelsThatAreNotCleanAreLeftOut(self):
        reads, image = _ramp(1.3, noise=0.0)
        clean = np.ones(image.shape, dtype=bool)
        hot = (slice(0, None, 10), slice(0, None, 3))
        reads[5:, hot[0], hot[1]] += 5000.0
        clean[hot] = False
        signal = columnSignals(np.diff(reads, axis=0), image, clean, nBin=N_BIN)
        self.assertLess(np.abs(signal).max(), 41.0)

    def testABinWithTooFewLitPixelsIsNaN(self):
        reads, image = _ramp(1.3)
        clean = np.ones(image.shape, dtype=bool)
        clean[:, :WIDTH//N_BIN] = False
        signal = columnSignals(np.diff(reads, axis=0), image, clean, nBin=N_BIN)
        self.assertTrue(np.all(np.isnan(signal[:, 0])))
        self.assertTrue(np.all(np.isfinite(signal[:, 1:])))


class FitOnsetTestCase(lsst.utils.tests.TestCase):
    def signal(self, on, off=np.inf, plateau=20.0, baseline=0.5, noise=0.0, nDelta=8, nBin=32, seed=5):
        centres = (np.arange(nBin) + 0.5)/nBin
        rng = np.random.RandomState(seed)
        scale = plateau*(1.0 + 0.3*np.sin(np.arange(nBin)))
        signal = baseline*np.cos(np.arange(nBin)) + scale*lightFractions(on, off, nDelta, centres)
        return signal + rng.normal(0.0, noise, signal.shape) if noise else signal

    def testRecoversTheOnsetWithEachBinsOwnBaselineAndPlateau(self):
        for on in (1.062, 2.031, 2.95):
            with self.subTest(on=on):
                onset = fitOnset(self.signal(on))
                self.assertIsInstance(onset, Onset)
                self.assertAlmostEqual(onset.on, on, delta=0.003)
                self.assertGreater(onset.off, 8.0)
                self.assertLess(onset.rms, 0.02)
                self.assertAlmostEqual(onset.plateau, 20.0, delta=6.0)

    def testAnOnsetWithinTheFirstReadIsGoodToABin(self):
        # No step precedes the light, so a bin's partly lit first step is one more plateau:
        # only which bins read 0 sampled before the light places it.
        onset = fitOnset(self.signal(0.37))
        self.assertAlmostEqual(onset.on, 0.37, delta=1.0/32)

    def testOneFrameApartIsUnmistakable(self):
        # The header rule's failure is a whole frame: noise at 5% of the plateau cannot fake one.
        for on in (1.07, 2.03):
            onset = fitOnset(self.signal(on, noise=1.0))
            self.assertAlmostEqual(onset.on, on, delta=0.03)
            self.assertLess(onset.rms/onset.plateau, 0.1)

    def testRecoversTheEndOfAShortExposure(self):
        onset = fitOnset(self.signal(1.4, off=4.25))
        self.assertAlmostEqual(onset.on, 1.4, delta=0.003)
        self.assertAlmostEqual(onset.off, 4.25, delta=0.003)

    def testAFallIsLightEndingNotANegativeOnset(self):
        # Light adds charge: steps that fall at 2.0 are light that ends there.
        onset = fitOnset(self.signal(2.0, plateau=-20.0))
        self.assertGreater(onset.plateau, 0.0)
        self.assertAlmostEqual(onset.off, 2.0, delta=0.003)
        self.assertLess(onset.on, 0.1)

    def testLevelStepsHaveNoPlateau(self):
        onset = fitOnset(np.full((8, 32), 3.0))
        self.assertEqual(onset.plateau, 0.0)
        self.assertEqual(onset.rms, 0.0)

    def testBinsWithoutSignalAreSkipped(self):
        signal = self.signal(1.5)
        signal[:, ::3] = np.nan
        self.assertAlmostEqual(fitOnset(signal).on, 1.5, delta=0.003)

    def testNoBinsIsAnError(self):
        with self.assertRaises(ValueError):
            fitOnset(np.full((8, 32), np.nan))

    def testNeedsThreeSteps(self):
        with self.assertRaises(ValueError):
            fitOnset(self.signal(0.5, nDelta=2))


class MeasureOnsetTestCase(lsst.utils.tests.TestCase):
    def testFromRawReads(self):
        for on in (1.08, 2.04):
            with self.subTest(on=on):
                reads, image = _ramp(on)
                onset = measureOnset(reads, image, np.ones(image.shape, dtype=bool), nBin=N_BIN)
                self.assertAlmostEqual(onset.on, on, delta=0.02)
                self.assertEqual(onset.nReads, N_READ)
                self.assertAlmostEqual(onset.plateau, 40.0, delta=2.0)

    def testNoLightIsNoOnset(self):
        reads, image = _ramp(1.0)
        self.assertIsNone(measureOnset(reads, image, np.zeros(image.shape, dtype=bool), nBin=N_BIN))


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
