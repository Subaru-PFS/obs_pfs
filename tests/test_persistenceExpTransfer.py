"""Exponential classes with a transfer at each illumination (EXPTRANSFER).

Trapped charge decays class by class between illuminations; an illumination
first decays what is trapped, then moves a dose-dependent fraction of each
class into the shape of its own capture spectrum (charge conserved), then
captures, with capture scaled by the charge already stored. Without the
redistribution and the capture factor the form is `SumOfExponentials`.

The parameters come from the research fits (`ExpTransfer.fromResearch`
converts a fit's result), and on the fixed inputs in
``data/persistence/expTransfer/expTransferReference.npz`` the form, run
through the engine, reproduces the research model the fits were made with.
"""
import json
import os
import unittest

import numpy as np
from astropy.io import fits

import lsst.utils.tests

from lsst.obs.pfs.persistence.engine import Exposure, advance, predict
from lsst.obs.pfs.persistence.grids import BlockGrid, LabelGrid, Parameter, expandParameters
from lsst.obs.pfs.persistence.io import loadFits, saveFits
from lsst.obs.pfs.persistence.models import (MODEL_REGISTRY, SHARED_TAU, PersistenceModelForm,
                                             SumOfExponentials)
from lsst.obs.pfs.persistence.models.expTransfer import ExpTransfer
from lsst.obs.pfs.persistence.state import SECONDS_PER_DAY, PersistenceState
from lsst.obs.pfs.persistence.task import PersistenceConfig, PersistenceTask
from lsst.obs.pfs.persistence.types import PersistenceModel

REFERENCE = os.path.join(os.path.dirname(__file__), "data", "persistence", "expTransfer",
                         "expTransferReference.npz")

TAU = SHARED_TAU
NCLASS = len(TAU)
SHAPE = (64, 16)
GLOBAL = BlockGrid(*SHAPE)
#: Lamp lengths of the capture spectra, s: the x-run sets.
SETS = np.array([3.0, 9.0, 30.0])
NSET = len(SETS)
#: Impulse capture per e-, one spectrum per set: a few per cent per class, most
#: in the slow classes, tilted differently in each set so the set chosen matters.
_BASE = np.array([0.010, 0.004, 0.003, 0.004, 0.005, 0.007, 0.009, 0.012, 0.015, 0.012, 0.004, 0.020])
CAPTURE = np.array([_BASE*(1.0 + 0.3*k*np.linspace(-1.0, 1.0, NCLASS)) for k in (-1, 0, 1)])
#: A smooth step: classes above ~1e3 s are redistributed, those below are not.
RHO = 1.0/(1.0 + np.exp(-4.0*(np.log10(TAU) - 3.0)))
DR = 3.0e3
#: Stored charge shifts new capture from fast classes to slow ones.
KAPPA = np.where(TAU < 100.0, -2.0, np.where(TAU < 1e4, 1.0, 2.5))
S0 = 200.0
START = 61345.0


def _global(value, grid=GLOBAL, shape=SHAPE):
    """``value`` (a scalar or a per-class array) as a parameter on ``grid``, the same in every unit."""
    value = np.asarray(value, dtype=float)
    units = grid.unitShape(shape)
    return Parameter(np.broadcast_to(value.reshape(value.shape + (1,)*len(units)),
                                     value.shape + tuple(units)).copy(), grid)


def _form(capture=CAPTURE, rho=RHO, Dr=DR, kappa=KAPPA, S0=S0, amplitude=1.0, setDurations=SETS,
          tau=TAU):
    """An EXPTRANSFER form with every parameter global unless given as a `Parameter`."""
    def parameter(value):
        return value if isinstance(value, Parameter) else _global(value)
    return ExpTransfer(tau, setDurations, capture=parameter(capture), rho=parameter(rho),
                       Dr=parameter(Dr), kappa=parameter(kappa), S0=parameter(S0),
                       amplitude=parameter(amplitude))


def _expand(form, rows=slice(None), shape=SHAPE):
    return expandParameters(form.parameters, shape, rows)


def _fill(duration):
    """Fraction of steadily captured charge still trapped at the end, per class."""
    x = duration/TAU
    return -np.expm1(-x)/x


def _state(trapped=None, mjd=START, tau=TAU, shape=SHAPE):
    if trapped is None:
        trapped = np.zeros((len(tau),) + tuple(shape), dtype=np.float32)
    return PersistenceState(trapped=trapped, tau=tau, mjd=mjd, spectrograph=1, modelTag="expTransfer",
                            doseTag="test")


def _night(shape=SHAPE, seed=3):
    """A flat, three science-like exposures and an arc, as engine events."""
    rng = np.random.RandomState(seed)
    exposures = [(0.0, 30.0, 4e4), (600.0, 900.0, 2e3), (1700.0, 900.0, 2e3), (2800.0, 900.0, 1.5e3),
                 (3900.0, 15.0, 2e4)]
    return [Exposure(visit=100 + i, start=START + start/SECONDS_PER_DAY, duration=duration,
                     charge=rng.uniform(0.0, scale, size=shape), source="measured")
            for i, (start, duration, scale) in enumerate(exposures)]


class RegistryTestCase(lsst.utils.tests.TestCase):
    def testRegisteredAsExpTransfer(self):
        self.assertIs(MODEL_REGISTRY["EXPTRANSFER"], ExpTransfer)

    def testSatisfiesTheProtocol(self):
        self.assertIsInstance(_form(), PersistenceModelForm)


class ConstructionTestCase(lsst.utils.tests.TestCase):
    def testCaptureNeedsOneSpectrumPerSet(self):
        with self.assertRaises(ValueError):
            _form(capture=CAPTURE[:2])

    def testCaptureNeedsOneValuePerClass(self):
        with self.assertRaises(ValueError):
            _form(capture=CAPTURE[:, :-1])

    def testRhoAndKappaNeedOneValuePerClass(self):
        for kwargs in (dict(rho=RHO[:-1]), dict(kappa=KAPPA[:-1])):
            with self.subTest(**{k: len(v) for k, v in kwargs.items()}), self.assertRaises(ValueError):
                _form(**kwargs)

    def testScalarParametersHaveNoLeadingAxes(self):
        for name in ("Dr", "S0", "amplitude"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                _form(**{name: Parameter(np.full((2, 1, 1), 1.0), GLOBAL)})

    def testSetDurationsArePositiveAndAscending(self):
        for durations in ([0.0, 9.0, 30.0], [9.0, 3.0, 30.0], [3.0, 3.0, 30.0], [3.0, 9.0, np.inf],
                          [[3.0, 9.0, 30.0]]):
            with self.subTest(durations=durations), self.assertRaises(ValueError):
                _form(setDurations=np.array(durations))

    def testNegativeCaptureRejected(self):
        capture = CAPTURE.copy()
        capture[1, 3] = -1e-3
        with self.assertRaises(ValueError):
            _form(capture=capture)

    def testEmptySpectrumRejected(self):
        # Redistributed charge takes the spectrum's shape, so an empty one has none.
        capture = CAPTURE.copy()
        capture[2] = 0.0
        with self.assertRaises(ValueError):
            _form(capture=capture)

    def testRhoOutsideTheUnitIntervalRejected(self):
        for value in (-0.1, 1.1):
            rho = RHO.copy()
            rho[5] = value
            with self.subTest(value=value), self.assertRaises(ValueError):
                _form(rho=rho)

    def testNonPositiveScalesRejected(self):
        for name in ("Dr", "S0"):
            for value in (0.0, -5.0):
                with self.subTest(name=name, value=value), self.assertRaises(ValueError):
                    _form(**{name: value})

    def testNegativeAmplitudeRejected(self):
        with self.assertRaises(ValueError):
            _form(amplitude=-0.5)

    def testInfiniteCaptureAndKappaRejected(self):
        capture = CAPTURE.copy()
        capture[0, 0] = np.inf
        kappa = KAPPA.copy()
        kappa[0] = np.inf
        for kwargs in (dict(capture=capture), dict(kappa=kappa)):
            with self.subTest(name=list(kwargs)[0]), self.assertRaises(ValueError):
                _form(**kwargs)

    def testInfiniteDrAndS0AreValues(self):
        # Dr = inf: no redistribution; S0 = inf: no capture factor.
        _form(Dr=np.inf, S0=np.inf)

    def testUndefinedValuesAreAllowed(self):
        # A LabelGrid's pixels in no group are NaN: the engine never illuminates them.
        labels = np.zeros(SHAPE, dtype=np.int32)
        labels[:8] = -1
        _form(amplitude=Parameter(np.array([np.nan]), LabelGrid(labels)))


class SetTestCase(lsst.utils.tests.TestCase):
    def testNearestSetInLogDuration(self):
        form = _form()
        # Boundaries at the geometric means: sqrt(3 x 9) = 5.2 s, sqrt(9 x 30) = 16.4 s.
        for duration, index in ((0.0, 0), (1.0, 0), (3.0, 0), (5.1, 0), (5.3, 1), (9.0, 1), (16.3, 1),
                                (16.5, 2), (30.0, 2), (900.0, 2)):
            with self.subTest(duration=duration):
                self.assertEqual(form.setIndex(duration), index)

    def testNegativeDurationRejected(self):
        with self.assertRaises(ValueError):
            _form().setIndex(-1.0)


class IlluminateTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        rng = np.random.RandomState(7)
        self.trapped = rng.uniform(0.0, 200.0, size=(NCLASS,) + SHAPE)
        self.charge = rng.uniform(0.0, 2e4, size=SHAPE)
        self.tau = TAU[:, None, None]

    def illuminate(self, form, duration, trapped=None, charge=None):
        trapped = self.trapped if trapped is None else trapped
        charge = self.charge if charge is None else charge
        return form.illuminate(trapped, charge, duration, _expand(form))

    def testDoesNotModifyItsInput(self):
        before = self.trapped.copy()
        self.illuminate(_form(), 30.0)
        np.testing.assert_array_equal(self.trapped, before)

    def testNegativeDurationRejected(self):
        with self.assertRaises(ValueError):
            self.illuminate(_form(), -1.0)

    def testNoLightIsTheEnginesDecay(self):
        # Masked pixels get the engine's decay, the others this; the two must agree exactly.
        for duration in (0.0, 3.0, 900.0):
            with self.subTest(duration=duration):
                got = self.illuminate(_form(), duration, charge=np.zeros(SHAPE))
                np.testing.assert_array_equal(got, self.trapped*np.exp(-duration/self.tau))

    def testEmptyStateCapturesTheSetsSpectrum(self):
        for duration, index in ((0.0, 0), (9.0, 1), (900.0, 2)):
            with self.subTest(duration=duration):
                got = self.illuminate(_form(amplitude=1.7), duration, trapped=np.zeros_like(self.trapped))
                expected = 1.7*self.charge*(CAPTURE[index]*_fill(max(duration, 1e-300)))[:, None, None]
                np.testing.assert_allclose(got, expected, rtol=1e-13)

    def testRedistributionConservesCharge(self):
        got = self.illuminate(_form(amplitude=0.0), 30.0)
        decayed = self.trapped*np.exp(-30.0/self.tau)
        np.testing.assert_allclose(got.sum(axis=0), decayed.sum(axis=0), rtol=1e-13)

    def testMovedFractionIsRhoTimesDoseOverDosePlusDr(self):
        duration = 30.0
        got = self.illuminate(_form(amplitude=0.0), duration, charge=np.full(SHAPE, DR))
        decayed = self.trapped*np.exp(-duration/self.tau)
        moving = 0.5*RHO[:, None, None]
        spectrum = CAPTURE[2]*_fill(duration)
        shape = (spectrum/spectrum.sum())[:, None, None]
        expected = decayed*(1.0 - moving) + (moving*decayed).sum(axis=0)*shape
        np.testing.assert_allclose(got, expected, rtol=1e-12)

    def testSaturatingDoseMovesTheSlowChargeIntoTheSpectrum(self):
        step = (TAU >= 1e3).astype(float)
        duration = 900.0
        got = self.illuminate(_form(rho=step, amplitude=0.0), duration, charge=np.full(SHAPE, 1e12))
        decayed = self.trapped*np.exp(-duration/self.tau)
        slow = step[:, None, None]
        moved = (slow*decayed).sum(axis=0)
        spectrum = CAPTURE[2]*_fill(duration)
        expected = decayed*(1.0 - slow) + moved*(spectrum/spectrum.sum())[:, None, None]
        np.testing.assert_allclose(got, expected, rtol=1e-7)

    def testCaptureFactorUsesTheChargeStoredAtLampOff(self):
        # Charge in the 3 s class only: almost all of it is gone by the end of a 30 s flash.
        duration = 30.0
        trapped = np.zeros_like(self.trapped)
        trapped[0] = 1000.0
        got = self.illuminate(_form(rho=np.zeros(NCLASS)), duration, trapped=trapped)
        decayed = trapped*np.exp(-duration/self.tau)
        stored = decayed.sum(axis=0)
        factor = np.exp(KAPPA[:, None, None]*stored/(stored + S0))
        expected = decayed + self.charge*(CAPTURE[2]*_fill(duration))[:, None, None]*factor
        np.testing.assert_allclose(got, expected, rtol=1e-12)

    def testCaptureFactorAtS0IsHalfOn(self):
        trapped = np.zeros_like(self.trapped)
        trapped[-1] = S0           # the pedestal: nothing decays in an impulse
        got = self.illuminate(_form(rho=np.zeros(NCLASS)), 0.0, trapped=trapped)
        expected = trapped + self.charge*(CAPTURE[0]*np.exp(0.5*KAPPA))[:, None, None]
        np.testing.assert_allclose(got, expected, rtol=1e-12)

    def testAmplitudeScalesCaptureNotRedistribution(self):
        results = [self.illuminate(_form(amplitude=a), 30.0) for a in (0.0, 1.0, 2.0)]
        np.testing.assert_allclose(results[2] - results[1], results[1] - results[0], rtol=1e-9)

    def testAnExposureIsOneEvent(self):
        # The moved fraction is set by the whole exposure's dose: two halves move more.
        # With no capture into the slow classes, charge only leaves them.
        slow = TAU >= 1e4
        form = _form(capture=np.where(slow, 0.0, CAPTURE), amplitude=0.0)
        once = self.illuminate(form, 0.0)
        twice = self.illuminate(form, 0.0, trapped=self.illuminate(form, 0.0, charge=self.charge/2),
                                charge=self.charge/2)
        self.assertTrue(np.all(twice[slow] < once[slow]))

    def testUndefinedParametersGiveAnUndefinedState(self):
        labels = np.zeros(SHAPE, dtype=np.int32)
        labels[:8] = -1
        got = self.illuminate(_form(amplitude=Parameter(np.array([1.0]), LabelGrid(labels))), 30.0)
        self.assertTrue(np.all(np.isnan(got[:, :8])))
        self.assertTrue(np.all(np.isfinite(got[:, 8:])))

    def testResetIsTheIdentity(self):
        form = _form()
        np.testing.assert_array_equal(form.reset(self.trapped, "ramp", _expand(form)), self.trapped)


class LinearLimitTestCase(lsst.utils.tests.TestCase):
    """Without redistribution and the capture factor the form is `SumOfExponentials`
    with alpha = amplitude x the spectrum of the duration's set."""

    def setUp(self):
        rng = np.random.RandomState(8)
        self.trapped = rng.uniform(0.0, 100.0, size=(NCLASS,) + SHAPE)
        self.charge = rng.uniform(0.0, 5e4, size=SHAPE)
        self.grid = BlockGrid(32, 1)
        units = self.grid.unitShape(SHAPE)
        self.capture = Parameter(rng.uniform(1e-3, 0.05, size=(NSET, NCLASS) + units), self.grid)
        self.amplitude = Parameter(rng.uniform(0.5, 2.0, size=units), self.grid)
        self.rho = Parameter(rng.uniform(0.0, 1.0, size=(NCLASS,) + units), self.grid)

    def testEqualsSumOfExponentials(self):
        forms = {"rho = 0": _form(capture=self.capture, rho=np.zeros(NCLASS), kappa=np.zeros(NCLASS),
                                  amplitude=self.amplitude),
                 "Dr = inf": _form(capture=self.capture, rho=self.rho, Dr=np.inf, kappa=np.zeros(NCLASS),
                                   amplitude=self.amplitude)}
        for label, form in forms.items():
            for duration in (0.0, 3.0, 9.0, 30.0, 900.0):
                with self.subTest(form=label, duration=duration):
                    alpha = self.capture.values[form.setIndex(duration)]*self.amplitude.values
                    sumExp = SumOfExponentials(TAU, alpha=Parameter(alpha, self.grid))
                    got = form.illuminate(self.trapped, self.charge, duration, _expand(form))
                    expected = sumExp.illuminate(self.trapped, self.charge, duration, _expand(sumExp))
                    np.testing.assert_allclose(got, expected, rtol=1e-12)


class GridAndBandTestCase(lsst.utils.tests.TestCase):
    """A coarse parameter equals the same values written per pixel; any band equals its rows."""

    def setUp(self):
        self.rng = np.random.RandomState(9)
        self.trapped = self.rng.uniform(0.0, 50.0, size=(NCLASS,) + SHAPE)
        self.charge = self.rng.uniform(0.0, 5e4, size=SHAPE)

    def randomForm(self, grid):
        units = grid.unitShape(SHAPE) if isinstance(grid, BlockGrid) else (grid.nLabel,)

        def uniform(low, high, lead=()):
            return Parameter(self.rng.uniform(low, high, size=lead + tuple(units)), grid)
        return ExpTransfer(TAU, SETS, capture=uniform(1e-3, 0.05, (NSET, NCLASS)),
                           rho=uniform(0.0, 1.0, (NCLASS,)),
                           Dr=Parameter(10.0**self.rng.uniform(3.0, 4.0, size=units), grid),
                           kappa=uniform(-3.0, 3.0, (NCLASS,)),
                           S0=Parameter(10.0**self.rng.uniform(1.0, 3.0, size=units), grid),
                           amplitude=uniform(0.5, 2.0))

    def perPixel(self, form):
        return ExpTransfer(TAU, SETS, **{name: Parameter(p.expand(SHAPE), BlockGrid(1, 1))
                                         for name, p in form.parameters.items()})

    def checkGridEqualsPerPixel(self, form):
        perPixel = self.perPixel(form)
        got = form.illuminate(self.trapped, self.charge, 60.0, _expand(form))
        expected = perPixel.illuminate(self.trapped, self.charge, 60.0, _expand(perPixel))
        np.testing.assert_array_equal(got, expected)

    def testBlockGrids(self):
        for by, bx in [(32, 1), (16, 16), (64, 1), SHAPE]:
            with self.subTest(by=by, bx=bx):
                self.checkGridEqualsPerPixel(self.randomForm(BlockGrid(by, bx)))

    def testLabelGrid(self):
        labels = self.rng.randint(0, 3, size=SHAPE).astype(np.int32)
        self.checkGridEqualsPerPixel(self.randomForm(LabelGrid(labels)))

    def testBandEqualsTheWholeFrame(self):
        form = self.randomForm(BlockGrid(32, 1))
        whole = form.illuminate(self.trapped, self.charge, 60.0, _expand(form))
        for rows in (slice(0, 16), slice(20, 53)):
            with self.subTest(start=rows.start, stop=rows.stop):
                band = form.illuminate(self.trapped[:, rows], self.charge[rows], 60.0, _expand(form, rows))
                np.testing.assert_array_equal(band, whole[:, rows])

    def testGatheredPixelsEqualTheirBand(self):
        # The engine gathers the pixels it can use into one row.
        form = self.randomForm(BlockGrid(1, 1))
        params = _expand(form)
        whole = form.illuminate(self.trapped, self.charge, 900.0, params)
        use = self.rng.uniform(size=SHAPE) < 0.3
        gathered = form.illuminate(self.trapped[:, use][:, None, :], self.charge[use][None, :], 900.0,
                                   {name: values[..., use][..., None, :] for name, values in params.items()})
        np.testing.assert_array_equal(gathered[:, 0, :], whole[:, use])

    def testMemoryLayoutDoesNotChangeTheResult(self):
        # The engine's boolean gather returns the class axis innermost (not C order).
        form = self.randomForm(BlockGrid(1, 1))
        params = _expand(form)
        expected = form.illuminate(self.trapped, self.charge, 30.0, params)
        classInner = {name: np.asfortranarray(values) for name, values in params.items()}
        got = form.illuminate(np.asfortranarray(self.trapped), self.charge, 30.0, classInner)
        np.testing.assert_array_equal(got, expected)

    def testEngineBandsDoNotChangeTheState(self):
        model = PersistenceModel(form=self.randomForm(BlockGrid(32, 1)))
        until = START + 6000.0/SECONDS_PER_DAY
        states = [advance(_state(), model, _night(), until, bandRows=bandRows) for bandRows in (7, 64)]
        np.testing.assert_array_equal(states[0].trapped, states[1].trapped)
        self.assertEqual(int(states[0].flags.max()), 0)

    def testMaskedPixelsDecayLikeUnlitOnes(self):
        # The engine decays masked pixels itself; unlit unmasked pixels go through the form.
        model = PersistenceModel(form=self.randomForm(BlockGrid(32, 1)))
        trapped = np.asarray(self.trapped, dtype=np.float32)
        mask = np.zeros(SHAPE, dtype=bool)
        mask[:, ::2] = True
        dark = Exposure(visit=1, start=START + 10.0/SECONDS_PER_DAY, duration=900.0,
                        charge=np.zeros(SHAPE), source="measured")
        masked = Exposure(visit=1, start=dark.start, duration=900.0, charge=np.zeros(SHAPE),
                          source="measured", mask=mask)
        until = START + 2000.0/SECONDS_PER_DAY
        got = advance(_state(trapped), model, [masked], until)
        expected = advance(_state(trapped), model, [dark], until)
        np.testing.assert_array_equal(got.trapped, expected.trapped)


class EntryPointTestCase(lsst.utils.tests.TestCase):
    def testTaskEqualsTheEngine(self):
        model = PersistenceModel(form=_form())
        until = START + 6000.0/SECONDS_PER_DAY
        config = PersistenceConfig()
        config.bandRows = 5
        task = PersistenceTask(config=config)
        got = task.advance(_state(), model, _night(), until)
        expected = advance(_state(), model, _night(), until)
        np.testing.assert_array_equal(got.trapped, expected.trapped)


class HduTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        rng = np.random.RandomState(10)
        grid = BlockGrid(32, 1)
        units = grid.unitShape(SHAPE)
        labels = rng.randint(-1, 4, size=SHAPE).astype(np.int32)
        self.form = ExpTransfer(
            TAU, SETS, capture=Parameter(rng.uniform(1e-3, 0.05, size=(NSET, NCLASS) + units), grid),
            rho=_global(RHO),
            Dr=Parameter(np.asarray(rng.uniform(1e3, 1e4, size=units), dtype=np.float32), grid),
            kappa=_global(KAPPA), S0=_global(S0),
            amplitude=Parameter(rng.uniform(0.5, 2.0, size=4), LabelGrid(labels)))

    def checkSame(self, got):
        self.assertIs(type(got), ExpTransfer)
        np.testing.assert_array_equal(got.tau, self.form.tau)
        np.testing.assert_array_equal(got.setDurations, self.form.setDurations)
        self.assertEqual(list(got.parameters), list(self.form.parameters))
        for name, parameter in self.form.parameters.items():
            with self.subTest(name=name):
                self.assertEqual(got.parameters[name].values.dtype, parameter.values.dtype)
                np.testing.assert_array_equal(got.parameters[name].values, parameter.values)
                self.assertEqual(got.parameters[name].grid, parameter.grid)

    def testFormHdusRoundTripBitForBit(self):
        hdus = fits.HDUList([fits.PrimaryHDU()] + self.form.toFitsHdus())
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            hdus.writeto(path)
            with fits.open(path) as hdul:
                self.checkSame(ExpTransfer.fromFitsHdus(hdul))

    def testModelFileRoundTrip(self):
        model = PersistenceModel(form=self.form, provenance={"fit": "x-run transfer Fs"})
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            saveFits(path, model)
            with fits.open(path) as hdul:
                self.assertEqual(hdul[0].header["MODEL"], "EXPTRANSFER")
                self.assertEqual(hdul[0].header["MODELVER"], ExpTransfer.version)
            got = loadFits(path)
        self.checkSame(got.form)
        self.assertEqual(got.provenance, {"fit": "x-run transfer Fs"})


class ResearchConversionTestCase(lsst.utils.tests.TestCase):
    """`ExpTransfer.fromResearch` turns a research fit's result into a form.

    A research spectrum is the charge stored at lamp-off per e- of a flash of
    its set's lamp length; the form's capture is per e- of an impulse.
    """

    def setUp(self):
        rng = np.random.RandomState(11)
        self.spectra = {name: rng.uniform(1e-3, 0.03, size=NCLASS)
                        for name in ("x10s_03", "x30s_01", "x03s_01")}
        self.scale = {"-16": 0.5, "0": 2.0, "16": 4.0}
        self.gm = 4.0**(1.0/3.0)
        self.result = dict(kind="Fs", c={k: v.tolist() for k, v in self.spectra.items()}, scale=self.scale,
                           rho=RHO.tolist(), Dr=2900.0, kappa=[-3.0, 2.3, 3.0], S0=10.0)

    def convert(self, result=None, **kwargs):
        return ExpTransfer.fromResearch(self.result if result is None else result, TAU, shape=SHAPE, **kwargs)

    def testSetsAreOrderedByLampLength(self):
        form = self.convert()
        np.testing.assert_array_equal(form.setDurations, [3.0, 9.0, 30.0])

    def testCaptureIsTheLampOffSpectrumOverItsOwnFill(self):
        capture = self.convert().parameters["capture"].values[..., 0, 0]
        for index, (name, length) in enumerate((("x03s_01", 3.0), ("x10s_03", 9.0), ("x30s_01", 30.0))):
            with self.subTest(set=name):
                np.testing.assert_allclose(capture[index], self.gm*self.spectra[name]/_fill(length),
                                           rtol=1e-14)

    def testFlashOfTheSetsLengthStoresTheResearchSpectrum(self):
        form = self.convert(result=dict(self.result, kappa=[0.0, 0.0, 0.0]))
        charge = np.full(SHAPE, 1e4)
        for name, length in (("x03s_01", 3.0), ("x10s_03", 9.0), ("x30s_01", 30.0)):
            with self.subTest(set=name):
                got = form.illuminate(np.zeros((NCLASS,) + SHAPE), charge, length, _expand(form))
                np.testing.assert_allclose(got[:, 0, 0], 1e4*self.gm*self.spectra[name], rtol=1e-13)

    def testGivenAmplitudeLeavesTheSpectraUnscaled(self):
        amplitude = _global(1.3)
        form = self.convert(amplitude=amplitude)
        self.assertIs(form.parameters["amplitude"], amplitude)
        np.testing.assert_allclose(form.parameters["capture"].values[0, :, 0, 0],
                                   self.spectra["x03s_01"]/_fill(3.0), rtol=1e-14)

    def testDefaultAmplitudeIsOne(self):
        np.testing.assert_array_equal(self.convert().parameters["amplitude"].values, 1.0)

    def testKappaGroupsMapToClasses(self):
        kappa = self.convert().parameters["kappa"].values[:, 0, 0]
        np.testing.assert_array_equal(kappa, np.where(TAU < 100.0, -3.0, np.where(TAU < 1e4, 2.3, 3.0)))

    def testRedistributionParametersKept(self):
        form = self.convert()
        np.testing.assert_array_equal(form.parameters["rho"].values[:, 0, 0], RHO)
        self.assertEqual(float(form.parameters["Dr"].values[0, 0]), 2900.0)
        self.assertEqual(float(form.parameters["S0"].values[0, 0]), 10.0)

    def testAdditiveFitHasNoRedistributionOrCaptureFactor(self):
        result = dict(kind="B", c=self.result["c"], scale=self.scale)
        form = self.convert(result=result)
        np.testing.assert_array_equal(form.parameters["rho"].values, 0.0)
        np.testing.assert_array_equal(form.parameters["kappa"].values, 0.0)

    def testLossModelRejected(self):
        with self.assertRaises(ValueError):
            self.convert(result=dict(self.result, kind="D"))

    def testUnknownSetRejected(self):
        with self.assertRaises(ValueError):
            self.convert(result=dict(self.result, c={"x99s_01": self.spectra["x03s_01"].tolist()}))

    def testTwoSetsOfOneLampLengthRejected(self):
        c = {"x10s_03": self.spectra["x10s_03"].tolist(), "10 s": self.spectra["x30s_01"].tolist()}
        with self.assertRaises(ValueError):
            self.convert(result=dict(self.result, c=c))

    def testSpectrumOffTheGridRejected(self):
        for result in (dict(self.result, c={"x03s_01": self.spectra["x03s_01"][:-1].tolist()}),
                       dict(self.result, rho=RHO[:-1].tolist())):
            with self.subTest(keys=sorted(result)), self.assertRaises(ValueError):
                self.convert(result=result)


class ReferenceTestCase(lsst.utils.tests.TestCase):
    """The form through the engine reproduces the research model on fixed inputs.

    ``expTransferReference.npz`` holds the research model's inputs (flash
    lamp-off times, lamp lengths and doses per position; sample windows; each
    fit's parameters and starting state) and its outputs (release per sample
    without the level, and the state after selected flashes), for the n1 x-run
    fits B, C, F and Fs. Each position is a pixel of a one-row image.
    """

    @classmethod
    def setUpClass(cls):
        with np.load(REFERENCE) as data:
            cls.data = {key: data[key] for key in data.files}
        cls.provenance = json.loads(str(cls.data["provenance"]))

    def case(self, kind):
        prefix = kind + "__"
        return {key[len(prefix):]: value for key, value in self.data.items() if key.startswith(prefix)}

    def form(self, kind):
        """The fit converted as a research result, with its per-position scales as amplitudes."""
        case = self.case(kind)
        nPix = len(self.data["positions"])
        result = dict(kind=kind,
                      c={str(name): spectrum for name, spectrum in zip(case["setNames"], case["c"])},
                      scale={str(p): float(s) for p, s in zip(self.data["positions"], case["scale"])})
        for key in ("rho", "Dr", "kappa", "S0"):
            if key in case:
                result[key] = case[key]
        amplitude = Parameter(case["scale"].reshape(1, nPix), BlockGrid(1, 1))
        return ExpTransfer.fromResearch(result, self.data["tau"], shape=(1, nPix), amplitude=amplitude)

    def sampleRelease(self, states, initial):
        """Release per sample, as the research model averages it, from the state after
        each sample's last flash (``states[k]``, ``(nClass, nPix)``) or the starting one."""
        tau = self.data["tau"]
        off, t0 = self.data["off"], float(self.data["t0"])
        out = np.empty(self.data["sampleT"].size)
        for i, (pixel, t, w, last) in enumerate(zip(self.data["samplePixel"], self.data["sampleT"],
                                                    self.data["sampleW"], self.data["sampleLast"])):
            trapped, ref = (states[last], off[last]) if last >= 0 else (initial, t0)
            lag = t - ref
            w = max(w, 1e-3)
            a, b = max(lag - 0.5*w, 0.0), lag + 0.5*w
            cumulative = predict(trapped[:, pixel], tau, np.array([a, b]))
            out[i] = (cumulative[1] - cumulative[0])/(b - a)
        return out

    def runEngine(self, kind):
        """The engine carries the state from flash to flash, storing it (float32) after each."""
        case = self.case(kind)
        model = PersistenceModel(form=self.form(kind))
        tau = self.data["tau"]
        off, duration, dose = self.data["off"], self.data["duration"], self.data["dose"]
        t0 = float(self.data["t0"])

        def mjd(t):
            return (t - t0)/SECONDS_PER_DAY

        state = _state(trapped=case["init"][:, None, :], mjd=0.0, tau=tau, shape=(1, dose.shape[1]))
        initial = np.asarray(state.trapped[:, 0, :], dtype=float)
        states = []
        for k in range(len(off)):
            event = Exposure(visit=k, start=mjd(off[k] - duration[k]), duration=float(duration[k]),
                             charge=dose[k][None, :], source="measured")
            state = advance(state, model, [event], until=mjd(off[k]))
            states.append(np.asarray(state.trapped[:, 0, :], dtype=float))
        self.assertEqual(int(state.flags.max()), 0)
        return case, np.array(states), initial

    def runForm(self, kind):
        """The form alone, in float64, through the research model's own loop."""
        case = self.case(kind)
        form = self.form(kind)
        tau = self.data["tau"][:, None, None]
        off, duration, dose = self.data["off"], self.data["duration"], self.data["dose"]
        params = expandParameters(form.parameters, (1, dose.shape[1]))
        trapped = case["init"][:, None, :].astype(float)
        initial = trapped[:, 0, :].copy()
        last = float(self.data["t0"])
        states = []
        for k in range(len(off)):
            trapped = trapped*np.exp(-(off[k] - duration[k] - last)/tau)
            trapped = form.illuminate(trapped, dose[k][None, :], float(duration[k]), params)
            last = float(off[k])
            states.append(trapped[:, 0, :])
        return case, np.array(states), initial

    def assertReproduces(self, got, expected, rtol, floor):
        """Within ``rtol`` of each value plus ``rtol`` times ``floor`` (its pixel's scale)."""
        excess = np.abs(got - expected) - rtol*(np.abs(expected) + floor)
        worst = np.unravel_index(np.argmax(excess), excess.shape)
        self.assertLessEqual(excess[worst], 0.0,
                             msg=f"at {worst}: got {got[worst]!r}, expected {expected[worst]!r}")

    def check(self, run, kind, rtol):
        case, states, initial = run(kind)
        # The fitted starting state holds values (e.g. 3e-46 e-) below float32's range.
        expectedInitial = case["expectedInitial"]
        self.assertReproduces(initial, expectedInitial, 1e-7, expectedInitial.sum(axis=0, keepdims=True))
        expectedStates = case["expectedStates"]
        got = states[self.data["stateFlashes"]]
        # Per class, relative to the pixel's total stored charge: empty classes have no scale of their own.
        self.assertReproduces(got, expectedStates, rtol, expectedStates.sum(axis=1, keepdims=True))
        release = self.sampleRelease(states, initial)
        expected = case["expectedRelease"]
        pixels = self.data["samplePixel"]
        scale = np.array([np.abs(expected[pixels == p]).max() for p in range(len(self.data["positions"]))])
        self.assertReproduces(release, expected, rtol, scale[pixels])

    def testCasesAreTheResearchFits(self):
        self.assertEqual(self.provenance["kinds"], ["B", "C", "F", "Fs"])
        np.testing.assert_allclose(self.data["tau"], SHARED_TAU, rtol=1e-15)
        self.assertEqual(sorted(set(self.data["flashSet"])), ["x03s_01", "x10s_03", "x30s_01"])
        self.assertNotIn("rho", self.case("B"))
        for kind in ("C", "F", "Fs"):
            self.assertIn("rho", self.case(kind))
        for kind in ("F", "Fs"):
            self.assertIn("kappa", self.case(kind))

    def testThroughTheEngine(self):
        for kind in ("B", "C", "F", "Fs"):
            with self.subTest(kind=kind):
                self.check(self.runEngine, kind, rtol=1e-6)

    def testFormAloneIsExact(self):
        # Without the engine's float32 state the only differences are rounding.
        for kind in ("B", "C", "F", "Fs"):
            with self.subTest(kind=kind):
                self.check(self.runForm, kind, rtol=1e-9)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
