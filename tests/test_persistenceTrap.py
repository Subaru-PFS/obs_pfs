"""The trap population (TRAP): saturating capture with redistribution.

Each pixel holds trap classes on a grid of emission times. A class captures a
fixed fraction of the collected charge while it is empty, less as it fills
toward its capacity, and with ``alpha < 1`` the capture the full classes
cannot take goes to the free ones. Without saturation the form is
`SumOfExponentials`.

The parameters come from the research fits (`TrapPopulation.fromResearchParameters`
converts a fit's parameter file), and on the fixed inputs in
``data/persistence/trap/trapReference.npz`` the form, run through the engine,
reproduces the research model the fits were made with.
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
from lsst.obs.pfs.persistence.models.trap import TrapPopulation
from lsst.obs.pfs.persistence.state import SECONDS_PER_DAY, PersistenceState
from lsst.obs.pfs.persistence.task import PersistenceConfig, PersistenceTask
from lsst.obs.pfs.persistence.types import PersistenceModel

REFERENCE = os.path.join(os.path.dirname(__file__), "data", "persistence", "trap", "trapReference.npz")

TAU = SHARED_TAU
NCLASS = len(TAU)
SHAPE = (64, 16)
GLOBAL = BlockGrid(*SHAPE)
#: A capture spectrum like the adopted fits': a few per cent per class, an empty
#: class, most of a low dose in the pedestal.
CAPTURE = np.array([0.014, 0.005, 0.004, 0.005, 0.006, 0.008, 0.010, 0.015, 0.021, 0.024, 0.0,
                    0.26])
START = 61345.0


def _scalar(value, grid=GLOBAL, shape=SHAPE):
    return Parameter(np.full(grid.unitShape(shape), float(value)), grid)


def _form(capture=CAPTURE, dsat=2e4, alpha=0.2, beta=-0.25, responseScale=1.0, tau=TAU, **kwargs):
    """A TRAP form with every parameter global unless given as a `Parameter`."""
    def parameter(value, perClass):
        if isinstance(value, Parameter):
            return value
        values = np.asarray(value, dtype=float)
        return Parameter(values.reshape(values.shape + (1, 1)), GLOBAL) if perClass else _scalar(value)
    return TrapPopulation(tau, capture=parameter(capture, True), dsat=parameter(dsat, False),
                          alpha=parameter(alpha, False), beta=parameter(beta, False),
                          responseScale=parameter(responseScale, False), **kwargs)


def _expand(form, rows=slice(None), shape=SHAPE):
    return expandParameters(form.parameters, shape, rows)


def _state(trapped=None, mjd=START, tau=TAU, shape=SHAPE):
    if trapped is None:
        trapped = np.zeros((len(tau),) + tuple(shape), dtype=np.float32)
    return PersistenceState(trapped=trapped, tau=tau, mjd=mjd, spectrograph=1, modelTag="trap",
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
    def testRegisteredAsTrap(self):
        self.assertIs(MODEL_REGISTRY["TRAP"], TrapPopulation)

    def testSatisfiesTheProtocol(self):
        self.assertIsInstance(_form(), PersistenceModelForm)


class ConstructionTestCase(lsst.utils.tests.TestCase):
    def testCaptureNeedsOneValuePerClass(self):
        with self.assertRaises(ValueError):
            _form(capture=CAPTURE[:-1])

    def testScalarParametersHaveNoLeadingAxes(self):
        with self.assertRaises(ValueError):
            _form(dsat=Parameter(np.full((2, 1, 1), 2e4), GLOBAL))

    def testNegativeCaptureRejected(self):
        capture = CAPTURE.copy()
        capture[3] = -1e-3
        with self.assertRaises(ValueError):
            _form(capture=capture)

    def testNonPositiveCapacityRejected(self):
        for dsat in (0.0, -5.0):
            with self.subTest(dsat=dsat), self.assertRaises(ValueError):
                _form(dsat=dsat)

    def testNegativeResponseScaleRejected(self):
        with self.assertRaises(ValueError):
            _form(responseScale=-0.5)

    def testUndefinedValuesAreAllowed(self):
        # A LabelGrid's pixels in no group are NaN: the engine never illuminates them.
        labels = np.zeros(SHAPE, dtype=np.int32)
        labels[:8] = -1
        _form(dsat=Parameter(np.array([np.nan]), LabelGrid(labels)))

    def testStepSettingsChecked(self):
        for kwargs in (dict(maxStep=0.0), dict(minSteps=0), dict(minSteps=10, maxSteps=5)):
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                _form(**kwargs)


class StepTestCase(lsst.utils.tests.TestCase):
    def testFixedStepsOfHalfASecondBetweenFourAndTwoHundred(self):
        form = _form()
        for duration, steps in ((0.0, 4), (0.3, 4), (2.0, 4), (3.0, 6), (9.0, 18), (30.0, 60),
                                (100.0, 200), (900.0, 200)):
            with self.subTest(duration=duration):
                self.assertEqual(form.nSteps(duration), steps)


class CapacityTestCase(lsst.utils.tests.TestCase):
    def capacity(self, **kwargs):
        form = _form(**kwargs)
        return form.capacity(_expand(form))[:, 0, 0]

    def testTotalIsDsatTimesTheCapturedFraction(self):
        for beta in (-1.0, -0.25, 0.0, 0.4):
            with self.subTest(beta=beta):
                total = self.capacity(dsat=3e4, beta=beta, responseScale=1.7).sum()
                self.assertFloatsAlmostEqual(total, 3e4*1.7*CAPTURE.sum(), rtol=1e-12)

    def testFlatTiltIsProportionalToCapture(self):
        np.testing.assert_allclose(self.capacity(dsat=3e4, beta=0.0), 3e4*CAPTURE, rtol=1e-12)

    def testNegativeTiltGivesSlowTrapsLessRoom(self):
        perCapture = self.capacity(beta=-0.5)/np.where(CAPTURE > 0, CAPTURE, np.nan)
        perCapture = perCapture[np.isfinite(perCapture)]
        self.assertTrue(np.all(np.diff(perCapture) < 0.0))

    def testEmptyClassHoldsNothing(self):
        self.assertEqual(self.capacity()[CAPTURE == 0.0].tolist(), [0.0])

    def testNoSaturationIsUnlimited(self):
        self.assertTrue(np.all(np.isinf(self.capacity(dsat=np.inf))))

    def testCapacityScalesWithTheResponse(self):
        np.testing.assert_allclose(self.capacity(responseScale=2.5), 2.5*self.capacity(), rtol=1e-12)


class IlluminateTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.rng = np.random.RandomState(7)
        self.form = _form()
        self.params = _expand(self.form)
        self.capacity = self.form.capacity(self.params)
        self.charge = self.rng.uniform(0.0, 5e4, size=SHAPE)
        self.trapped = self.rng.uniform(0.0, 0.5, size=(NCLASS,) + SHAPE)*self.capacity

    def testDoesNotModifyItsInput(self):
        before = self.trapped.copy()
        self.form.illuminate(self.trapped, self.charge, 30.0, self.params)
        np.testing.assert_array_equal(self.trapped, before)

    def testNegativeDurationRejected(self):
        with self.assertRaises(ValueError):
            self.form.illuminate(self.trapped, self.charge, -1.0, self.params)

    def testNoLightIsPureDecay(self):
        got = self.form.illuminate(self.trapped, np.zeros(SHAPE), 100.0, self.params)
        np.testing.assert_allclose(got, self.trapped*np.exp(-100.0/TAU)[:, None, None], rtol=1e-12)

    def testNoCaptureIsPureDecay(self):
        # No traps: no capture, and the charge already trapped decays as before.
        for label, kwargs in (("no response", dict(responseScale=0.0)),
                              ("no capture", dict(capture=np.zeros(NCLASS)))):
            with self.subTest(label):
                form = _form(**kwargs)
                got = form.illuminate(self.trapped, self.charge, 100.0, _expand(form))
                np.testing.assert_allclose(got, self.trapped*np.exp(-100.0/TAU)[:, None, None],
                                           rtol=1e-12)

    def testUndefinedParametersGiveAnUndefinedState(self):
        # The engine never illuminates such pixels; called directly, NaN carries through.
        params = dict(self.params)
        params["dsat"] = np.where(np.arange(SHAPE[1]) < 4, np.nan, params["dsat"])
        got = self.form.illuminate(self.trapped, self.charge, 30.0, params)
        self.assertTrue(np.all(np.isnan(got[..., :4])))
        self.assertTrue(np.all(np.isfinite(got[..., 4:])))

    def testNeverExceedsCapacity(self):
        got = self.form.illuminate(self.trapped, 1e3*self.charge, 30.0, self.params)
        self.assertTrue(np.all(got <= self.capacity))
        self.assertTrue(np.all(got >= 0.0))

    def testBrightImpulseFillsEveryClass(self):
        for alpha in (0.0, 0.2, 1.0):
            with self.subTest(alpha=alpha):
                form = _form(alpha=alpha)
                params = _expand(form)
                got = form.illuminate(np.zeros((NCLASS,) + SHAPE), np.full(SHAPE, 1e9), 0.0, params)
                np.testing.assert_array_equal(got, form.capacity(params))

    def testShortDurationApproachesTheImpulse(self):
        short = self.form.illuminate(self.trapped, self.charge, 1e-9, self.params)
        impulse = self.form.illuminate(self.trapped, self.charge, 0.0, self.params)
        np.testing.assert_allclose(short, impulse, rtol=1e-9)

    def testFaintLightIsLinear(self):
        # Far below capacity, capture is the low-dose fraction of the charge.
        empty = np.zeros((NCLASS,) + SHAPE)
        faint = 1e-12*self.charge
        got = self.form.illuminate(empty, faint, 0.0, self.params)
        np.testing.assert_allclose(got, CAPTURE[:, None, None]*faint, rtol=1e-9, atol=1e-300)

    def testRedistributionMovesCaptureIntoFreeTraps(self):
        # With the slow classes full, alpha < 1 sends their share to the fast ones.
        full = np.where(TAU[:, None, None] >= 1e3, self.capacity, 0.0)
        captured = {}
        for alpha in (0.0, 1.0):
            form = _form(alpha=alpha)
            got = form.illuminate(full, np.full(SHAPE, 1e3), 0.0, _expand(form))
            captured[alpha] = (got - full)[TAU < 1e3].sum(axis=0)
        self.assertTrue(np.all(captured[0.0] > captured[1.0]))

    def testResponseScaleIsAnAmplitude(self):
        # Capture and capacity scale together, so the state scales and the shape does not.
        base = self.form.illuminate(self.trapped, self.charge, 30.0, self.params)
        scaled = _form(responseScale=3.0)
        got = scaled.illuminate(3.0*self.trapped, self.charge, 30.0, _expand(scaled))
        np.testing.assert_allclose(got, 3.0*base, rtol=1e-12)

    def testResetIsTheIdentity(self):
        np.testing.assert_array_equal(self.form.reset(self.trapped, "ramp", self.params), self.trapped)


class LinearLimitTestCase(lsst.utils.tests.TestCase):
    """Without saturation the form is `SumOfExponentials` with alpha = responseScale x capture."""

    def setUp(self):
        rng = np.random.RandomState(8)
        self.trapped = rng.uniform(0.0, 100.0, size=(NCLASS,) + SHAPE)
        self.charge = rng.uniform(0.0, 5e4, size=SHAPE)
        grid = BlockGrid(32, 1)
        units = grid.unitShape(SHAPE)
        self.capture = Parameter(rng.uniform(0.0, 0.05, size=(NCLASS,) + units), grid)
        self.scale = Parameter(rng.uniform(0.5, 2.0, size=units), grid)
        self.sumExp = SumOfExponentials(TAU, alpha=Parameter(self.capture.values*self.scale.values, grid))

    def testEqualsSumOfExponentials(self):
        for alpha, beta in ((0.2, -0.3), (1.0, 0.0), (0.0, 0.5)):
            form = _form(capture=self.capture, dsat=np.inf, alpha=alpha, beta=beta,
                         responseScale=self.scale)
            for duration in (0.0, 3.0, 30.0, 900.0):
                with self.subTest(alpha=alpha, beta=beta, duration=duration):
                    got = form.illuminate(self.trapped, self.charge, duration, _expand(form))
                    expected = self.sumExp.illuminate(self.trapped, self.charge, duration,
                                                      _expand(self.sumExp))
                    np.testing.assert_allclose(got, expected, rtol=1e-12)


class GridAndBandTestCase(lsst.utils.tests.TestCase):
    """A coarse parameter equals the same values written per pixel; any band equals its rows."""

    def setUp(self):
        self.rng = np.random.RandomState(9)
        self.trapped = self.rng.uniform(0.0, 50.0, size=(NCLASS,) + SHAPE)
        self.charge = self.rng.uniform(0.0, 5e4, size=SHAPE)

    def randomForm(self, grid):
        units = grid.unitShape(SHAPE) if isinstance(grid, BlockGrid) else (grid.nLabel,)

        def scalar(low, high):
            return Parameter(self.rng.uniform(low, high, size=units), grid)
        capture = Parameter(self.rng.uniform(0.0, 0.05, size=(NCLASS,) + units), grid)
        return TrapPopulation(TAU, capture=capture,
                              dsat=Parameter(10.0**self.rng.uniform(3.5, 5.0, size=units), grid),
                              alpha=scalar(0.0, 1.0), beta=scalar(-1.0, 0.5), responseScale=scalar(0.5, 2.0))

    def perPixel(self, form):
        return TrapPopulation(TAU, **{name: Parameter(p.expand(SHAPE), BlockGrid(1, 1))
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
        self.form = TrapPopulation(
            TAU, capture=Parameter(rng.uniform(0.0, 0.05, size=(NCLASS,) + units), grid),
            dsat=Parameter(rng.uniform(1e4, 1e5, size=4), LabelGrid(labels)),
            alpha=_scalar(0.17), beta=_scalar(-0.28),
            responseScale=Parameter(np.asarray(rng.uniform(0.5, 2.0, size=units), dtype=np.float32), grid),
            maxStep=0.25, minSteps=8, maxSteps=400)

    def checkSame(self, got):
        self.assertIs(type(got), TrapPopulation)
        np.testing.assert_array_equal(got.tau, self.form.tau)
        self.assertEqual(list(got.parameters), list(self.form.parameters))
        for name, parameter in self.form.parameters.items():
            with self.subTest(name=name):
                self.assertEqual(got.parameters[name].values.dtype, parameter.values.dtype)
                np.testing.assert_array_equal(got.parameters[name].values, parameter.values)
                self.assertEqual(got.parameters[name].grid, parameter.grid)
        self.assertEqual((got.maxStep, got.minSteps, got.maxSteps), (0.25, 8, 400))

    def testFormHdusRoundTripBitForBit(self):
        hdus = fits.HDUList([fits.PrimaryHDU()] + self.form.toFitsHdus())
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            hdus.writeto(path)
            with fits.open(path) as hdul:
                self.checkSame(TrapPopulation.fromFitsHdus(hdul))

    def testModelFileRoundTrip(self):
        model = PersistenceModel(form=self.form, provenance={"fit": "x10s_03 span groups"})
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            saveFits(path, model)
            with fits.open(path) as hdul:
                self.assertEqual(hdul[0].header["MODEL"], "TRAP")
                self.assertEqual(hdul[0].header["MODELVER"], TrapPopulation.version)
            got = loadFits(path)
        self.checkSame(got.form)
        self.assertEqual(got.provenance, {"fit": "x10s_03 span groups"})


class ResearchConversionTestCase(lsst.utils.tests.TestCase):
    """`fromResearchParameters` reads a research fit's parameter file (applyTrap's format)."""

    def research(self, regions=None, best=(2.98e4, 0.17, -0.28)):
        # The research grid has an empty class at 1e6 s, between the spline and the pedestal.
        tau = np.concatenate([10.0**np.arange(0.5, 6.01, 0.5), [10.0**6.5]])
        c = np.insert(CAPTURE, 11, 0.0)
        regions = [c]*4 if regions is None else regions
        out = {f"c{r}": np.asarray(v) for r, v in enumerate(regions)}
        out.update(best=np.asarray(best, dtype=float), tau=tau, knots=np.arange(0.5, 6.0, 1.0),
                   theta=np.zeros(10), pedestal=np.array(316228.0))
        return out

    def testIdenticalRegionsBecomeOneGlobalValue(self):
        form = TrapPopulation.fromResearchParameters(self.research(), shape=SHAPE)
        np.testing.assert_array_equal(form.tau, SHARED_TAU)
        capture = form.parameters["capture"]
        self.assertEqual(capture.grid, BlockGrid(*SHAPE))
        np.testing.assert_array_equal(capture.values[:, 0, 0], CAPTURE)
        for name, value in (("dsat", 2.98e4), ("alpha", 0.17), ("beta", -0.28), ("responseScale", 1.0)):
            with self.subTest(name=name):
                np.testing.assert_array_equal(form.parameters[name].expand(SHAPE), value)

    def testDistinctRegionsAreImageXQuarters(self):
        # applyTrap's region of image column x is (x*nRegion)//W.
        rng = np.random.RandomState(11)
        regions = [np.insert(CAPTURE*rng.uniform(0.5, 1.5, size=NCLASS), 11, 0.0) for _ in range(4)]
        form = TrapPopulation.fromResearchParameters(self.research(regions), shape=SHAPE)
        capture = form.parameters["capture"].expand(SHAPE)
        x = np.arange(SHAPE[1])
        for r in range(4):
            with self.subTest(region=r):
                np.testing.assert_array_equal(capture[:, :, (x*4)//SHAPE[1] == r],
                                              np.broadcast_to(np.delete(regions[r], 11)[:, None, None],
                                                              (NCLASS, SHAPE[0], 4)))

    def testRegionsMustTileTheImage(self):
        regions = [np.insert(CAPTURE*f, 11, 0.0) for f in (1.0, 1.1, 1.2)]
        with self.assertRaises(ValueError):
            TrapPopulation.fromResearchParameters(self.research(regions), shape=SHAPE)

    def testCapturingClassOffTheGridIsRejected(self):
        c = np.insert(CAPTURE, 11, 1e-3)
        with self.assertRaises(ValueError):
            TrapPopulation.fromResearchParameters(self.research([c]*4), shape=SHAPE)

    def testResearchGridKept(self):
        research = self.research()
        form = TrapPopulation.fromResearchParameters(research, shape=SHAPE, tau=None)
        np.testing.assert_array_equal(form.tau, research["tau"])
        np.testing.assert_array_equal(form.parameters["capture"].values[:, 0, 0], research["c0"])

    def testLinearFitHasNoSaturation(self):
        form = TrapPopulation.fromResearchParameters(self.research(best=(np.inf, 1.0, 0.0)), shape=SHAPE)
        self.assertTrue(np.isinf(form.parameters["dsat"].values).all())


class ReferenceTestCase(lsst.utils.tests.TestCase):
    """The form through the engine reproduces the research model on fixed inputs.

    ``trapReference.npz`` holds, per case, the research model's inputs (flash
    windows and doses per span or position, query windows and instants, the
    parameters) and its outputs (``historyCharge`` per window, ``history`` per
    instant). Each span or position is a pixel of a one-row image.
    """

    @classmethod
    def setUpClass(cls):
        with np.load(REFERENCE) as data:
            cls.data = {key: data[key] for key in data.files}
        cls.provenance = json.loads(str(cls.data["provenance"]))

    def case(self, name):
        prefix = name + "__"
        return {key[len(prefix):]: value for key, value in self.data.items() if key.startswith(prefix)}

    def form(self, name):
        case = self.case(name)
        nPix = case["dose"].shape[1]
        if name == "perPixel":
            grid = BlockGrid(1, 1)
            return TrapPopulation(case["tau"], **{
                key: Parameter(case[key].reshape(case[key].shape[:-1] + (1, nPix)), grid)
                for key in ("capture", "dsat", "alpha", "beta", "responseScale")})
        research = {key[len("param__"):]: value for key, value in case.items() if key.startswith("param__")}
        return TrapPopulation.fromResearchParameters(research, shape=(1, nPix))

    @staticmethod
    def queries(case):
        """(time, kind, index) of every window start and instant, in time order."""
        return sorted([(float(w[0]), 0, k) for k, w in enumerate(case["windows"])]
                      + [(float(t), 1, k) for k, t in enumerate(case["instants"])])

    def runEngine(self, name):
        """The engine carries the state from flash to flash, as it stores it after each
        exposure, and every query is predicted from the latest stored state."""
        case = self.case(name)
        form = self.form(name)
        model = PersistenceModel(form=form)
        tau = form.tau
        origin = float(case["origin"])

        def mjd(t):
            return (origin + t)/SECONDS_PER_DAY

        starts, ends, dose = case["flashStart"], case["flashEnd"], case["dose"]
        queries = self.queries(case)
        stateTime = min(starts[0], queries[0][0]) - 1.0
        state = _state(mjd=mjd(stateTime), tau=tau, shape=(1, dose.shape[1]))
        charge = np.zeros(case["charge"].shape)
        rate = np.zeros(case["rate"].shape)
        flash = 0
        for time, kind, k in queries:
            while flash < len(starts) and starts[flash] < time:
                event = Exposure(visit=flash, start=mjd(starts[flash]),
                                 duration=float(ends[flash] - starts[flash]),
                                 charge=dose[flash][None, :], source="measured")
                state = advance(state, model, [event], until=mjd(ends[flash]))
                stateTime = float(ends[flash])
                flash += 1
            trapped = np.asarray(state.trapped[:, 0, :], dtype=float)
            if kind == 0:
                window = case["windows"][k]
                cumulative = predict(trapped, tau, np.array(window) - stateTime)
                charge[k] = cumulative[:, 1] - cumulative[:, 0]
            else:
                rate[k] = (trapped*np.exp(-(time - stateTime)/tau[:, None])/tau[:, None]).sum(axis=0)
        self.assertEqual(int(state.flags.max()), 0)
        return case, charge, rate

    def runForm(self, name):
        """The form alone, in float64, through the research model's own loop."""
        case = self.case(name)
        form = self.form(name)
        tau = form.tau[:, None, None]
        nPix = case["dose"].shape[1]
        params = expandParameters(form.parameters, (1, nPix))
        events = sorted([(float(s), -1, k) for k, s in enumerate(case["flashStart"])] + self.queries(case))
        trapped = np.zeros((len(form.tau), 1, nPix))
        charge = np.zeros(case["charge"].shape)
        rate = np.zeros(case["rate"].shape)
        last = None
        for time, kind, k in events:
            if last is not None:
                trapped = trapped*np.exp(-(time - last)/tau)
            if kind == -1:
                duration = float(case["flashEnd"][k] - case["flashStart"][k])
                trapped = form.illuminate(trapped, case["dose"][k][None, :], duration, params)
                last = float(case["flashEnd"][k])
                continue
            if kind == 0:
                window = case["windows"][k]
                charge[k] = (trapped*-np.expm1(-(window[1] - window[0])/tau)).sum(axis=0)[0]
            else:
                rate[k] = (trapped/tau).sum(axis=0)[0]
            last = time
        return case, charge, rate

    def assertReproduces(self, got, expected, rtol):
        """Within ``rtol`` of each value, or of the pixel's largest (classes under float32's range)."""
        floor = rtol*np.abs(expected).max(axis=0, keepdims=True)
        excess = np.abs(got - expected) - (rtol*np.abs(expected) + floor)
        worst = np.unravel_index(np.argmax(excess), excess.shape)
        self.assertLessEqual(excess[worst], 0.0,
                             msg=f"at {worst}: got {got[worst]!r}, expected {expected[worst]!r}")

    def testCasesAreTheResearchFits(self):
        self.assertEqual(sorted(self.provenance["cases"]), ["iis", "morning", "perPixel"])
        self.assertIn("fixed steps", self.provenance["integration"])
        # Unsaturated pixels go through the engine like any other.
        self.assertTrue(np.isinf(self.case("perPixel")["dsat"]).any())

    def testThroughTheEngine(self):
        for name in ("morning", "iis", "perPixel"):
            with self.subTest(case=name):
                case, charge, rate = self.runEngine(name)
                self.assertReproduces(charge, case["charge"], rtol=1e-6)
                self.assertReproduces(rate, case["rate"], rtol=1e-6)

    def testFormAloneIsExact(self):
        # Without the engine's float32 state the only differences are rounding.
        for name in ("morning", "iis", "perPixel"):
            with self.subTest(case=name):
                case, charge, rate = self.runForm(name)
                self.assertReproduces(charge, case["charge"], rtol=1e-8)
                self.assertReproduces(rate, case["rate"], rtol=1e-8)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
