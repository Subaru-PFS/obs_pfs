"""Delayed exponentials (DELAYEXP): the linear ladder of PIPE2D-1734, per pixel.

Each class captures a fixed fraction of the collected charge, scaled by a
per-pixel profile; class ``i``'s newly trapped charge starts to decay only
``fMid_i`` of the way through the exposure. With ``fMid = 0`` and a unit
profile the form is `SumOfExponentials`.

On the fixed inputs in ``data/persistence/delayExp/delayExpReference.npz``
(PIPE2D-1734's own ``H4Persistence1DBasicModel.step``, each (fibre, row) cell
fed as a pixel), the form run through the engine reproduces 1734's trapped
charge after every exposure.
"""
import os
import unittest

import numpy as np
from astropy.io import fits

import lsst.utils.tests

from lsst.obs.pfs.persistence.engine import Exposure, advance
from lsst.obs.pfs.persistence.grids import BlockGrid, LabelGrid, Parameter, expandParameters
from lsst.obs.pfs.persistence.io import loadFits, saveFits
from lsst.obs.pfs.persistence.models import (MODEL_REGISTRY, PersistenceModelForm,
                                             SumOfExponentials)
from lsst.obs.pfs.persistence.models.delayExp import DelayedExponentials
from lsst.obs.pfs.persistence.state import SECONDS_PER_DAY, PersistenceState
from lsst.obs.pfs.persistence.task import PersistenceConfig, PersistenceTask
from lsst.obs.pfs.persistence.types import PersistenceModel

REFERENCE = os.path.join(os.path.dirname(__file__), "data", "persistence", "delayExp",
                         "delayExpReference.npz")

#: PIPE2D-1734's classes, s, and its n1 fractions.
TAU = np.array([60.0, 300.0, 1500.0, 7500.0, 37500.0])
NCLASS = len(TAU)
FRACTION = np.array([0.0172, 0.0167, 0.0233, 0.0184, 0.0471])
SHAPE = (64, 16)
GLOBAL = BlockGrid(*SHAPE)
START = 61345.0


def _perClass(value, grid=GLOBAL):
    if isinstance(value, Parameter):
        return value
    values = np.asarray(value, dtype=float)
    return Parameter(values.reshape(values.shape + (1,)*grid.nUnitAxes), grid)


def _scalar(value, grid=GLOBAL):
    if isinstance(value, Parameter):
        return value
    return Parameter(np.full(grid.unitShape(SHAPE), float(value)), grid)


def _form(fraction=FRACTION, fMid=1.0, profile=1.0, tau=TAU):
    """A DELAYEXP form with every parameter global unless given as a `Parameter`."""
    if not isinstance(fMid, Parameter):
        fMid = np.broadcast_to(np.asarray(fMid, dtype=float), (len(tau),))
    return DelayedExponentials(tau, fraction=_perClass(fraction), fMid=_perClass(fMid),
                               profile=_scalar(profile))


def _expand(form, rows=slice(None), shape=SHAPE):
    return expandParameters(form.parameters, shape, rows)


def _state(trapped=None, mjd=START, tau=TAU, shape=SHAPE):
    if trapped is None:
        trapped = np.zeros((len(tau),) + tuple(shape), dtype=np.float32)
    return PersistenceState(trapped=trapped, tau=tau, mjd=mjd, spectrograph=1, modelTag="delayexp",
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
    def testRegisteredAsDelayExp(self):
        self.assertIs(MODEL_REGISTRY["DELAYEXP"], DelayedExponentials)

    def testSatisfiesTheProtocol(self):
        self.assertIsInstance(_form(), PersistenceModelForm)


class ConstructionTestCase(lsst.utils.tests.TestCase):
    def testPerClassParametersNeedOneValuePerClass(self):
        with self.assertRaises(ValueError):
            _form(fraction=FRACTION[:-1])
        with self.assertRaises(ValueError):
            _form(fMid=Parameter(np.ones((NCLASS - 1, 1, 1)), GLOBAL))

    def testProfileHasNoLeadingAxes(self):
        with self.assertRaises(ValueError):
            _form(profile=Parameter(np.ones((2, 1, 1)), GLOBAL))

    def testNegativeFractionRejected(self):
        fraction = FRACTION.copy()
        fraction[2] = -1e-3
        with self.assertRaises(ValueError):
            _form(fraction=fraction)

    def testFMidOutsideTheExposureRejected(self):
        for fMid in (-0.1, 1.1):
            with self.subTest(fMid=fMid), self.assertRaises(ValueError):
                _form(fMid=fMid)

    def testNegativeProfileRejected(self):
        with self.assertRaises(ValueError):
            _form(profile=-0.5)

    def testUndefinedValuesAreAllowed(self):
        # A LabelGrid's pixels in no group are NaN: the engine never illuminates them.
        labels = np.zeros(SHAPE, dtype=np.int32)
        labels[:8] = -1
        _form(profile=Parameter(np.array([0.7]), LabelGrid(labels)))


class IlluminateTestCase(lsst.utils.tests.TestCase):
    def setUp(self):
        self.rng = np.random.RandomState(7)
        self.charge = self.rng.uniform(0.0, 5e4, size=SHAPE)
        self.trapped = self.rng.uniform(0.0, 500.0, size=(NCLASS,) + SHAPE)
        self.decay = np.exp(-900.0/TAU)[:, None, None]

    def testDoesNotModifyItsInput(self):
        form = _form(fMid=0.5)
        before = self.trapped.copy()
        form.illuminate(self.trapped, self.charge, 30.0, _expand(form))
        np.testing.assert_array_equal(self.trapped, before)

    def testNegativeDurationRejected(self):
        form = _form()
        with self.assertRaises(ValueError):
            form.illuminate(self.trapped, self.charge, -1.0, _expand(form))

    def testNoLightIsPureDecay(self):
        for fMid in (0.0, 0.4, 1.0):
            with self.subTest(fMid=fMid):
                form = _form(fMid=fMid)
                got = form.illuminate(self.trapped, np.zeros(SHAPE), 900.0, _expand(form))
                np.testing.assert_allclose(got, self.trapped*self.decay, rtol=1e-12)

    def testImpulseAddsTheCapturedFraction(self):
        for fMid in (0.0, 0.4, 1.0):
            with self.subTest(fMid=fMid):
                form = _form(fMid=fMid, profile=0.6)
                got = form.illuminate(self.trapped, self.charge, 0.0, _expand(form))
                np.testing.assert_allclose(got, self.trapped + 0.6*FRACTION[:, None, None]*self.charge,
                                           rtol=1e-12)

    def testFullDelayKeepsAllTheNewCharge(self):
        # fMid = 1, PIPE2D-1734's calibration: new charge starts to decay only after the exposure.
        form = _form(fMid=1.0, profile=0.8)
        got = form.illuminate(self.trapped, self.charge, 900.0, _expand(form))
        expected = self.trapped*self.decay + 0.8*FRACTION[:, None, None]*self.charge
        np.testing.assert_allclose(got, expected, rtol=1e-12)

    def testPartialDelay(self):
        # New charge builds without decay for fMid T, then relaxes over (1 - fMid) T.
        fMid, duration = 0.3, 900.0
        form = _form(fMid=fMid)
        got = form.illuminate(self.trapped, self.charge, duration, _expand(form))
        y = (1.0 - fMid)*duration/TAU[:, None, None]
        rate = FRACTION[:, None, None]*self.charge/duration
        newCharge = rate*(fMid*duration*np.exp(-y) + TAU[:, None, None]*(1.0 - np.exp(-y)))
        np.testing.assert_allclose(got, self.trapped*self.decay + newCharge, rtol=1e-12)

    def testLongerDelayKeepsMoreCharge(self):
        empty = np.zeros((NCLASS,) + SHAPE)
        kept = [_form(fMid=fMid).illuminate(empty, self.charge, 900.0, _expand(_form(fMid=fMid)))
                for fMid in (0.0, 0.5, 1.0)]
        self.assertTrue(np.all(kept[0] < kept[1]))
        self.assertTrue(np.all(kept[1] < kept[2]))

    def testShortDurationApproachesTheImpulse(self):
        form = _form(fMid=0.25)
        params = _expand(form)
        short = form.illuminate(self.trapped, self.charge, 1e-9, params)
        impulse = form.illuminate(self.trapped, self.charge, 0.0, params)
        np.testing.assert_allclose(short, impulse, rtol=1e-9)

    def testZeroProfileCapturesNothing(self):
        form = _form(profile=0.0)
        got = form.illuminate(self.trapped, self.charge, 900.0, _expand(form))
        np.testing.assert_allclose(got, self.trapped*self.decay, rtol=1e-12)

    def testUndefinedParametersGiveAnUndefinedState(self):
        # The engine never illuminates such pixels; called directly, NaN carries through.
        form = _form()
        params = dict(_expand(form))
        params["profile"] = np.where(np.arange(SHAPE[1]) < 4, np.nan, params["profile"])
        got = form.illuminate(self.trapped, self.charge, 30.0, params)
        self.assertTrue(np.all(np.isnan(got[..., :4])))
        self.assertTrue(np.all(np.isfinite(got[..., 4:])))

    def testResetIsTheIdentity(self):
        form = _form()
        np.testing.assert_array_equal(form.reset(self.trapped, "ramp", _expand(form)), self.trapped)


class LinearLimitTestCase(lsst.utils.tests.TestCase):
    """With no delay the form is `SumOfExponentials` with alpha = fraction x profile."""

    def setUp(self):
        rng = np.random.RandomState(8)
        self.trapped = rng.uniform(0.0, 100.0, size=(NCLASS,) + SHAPE)
        self.charge = rng.uniform(0.0, 5e4, size=SHAPE)
        grid = BlockGrid(32, 1)
        units = grid.unitShape(SHAPE)
        self.fraction = Parameter(rng.uniform(0.0, 0.05, size=(NCLASS,) + units), grid)
        self.profile = Parameter(rng.uniform(0.0, 1.3, size=units), grid)
        self.form = DelayedExponentials(TAU, fraction=self.fraction,
                                        fMid=Parameter(np.zeros((NCLASS,) + units), grid),
                                        profile=self.profile)
        self.sumExp = SumOfExponentials(TAU, alpha=Parameter(self.fraction.values*self.profile.values,
                                                             grid))

    def testEqualsSumOfExponentials(self):
        for duration in (0.0, 3.0, 30.0, 900.0, 1e5):
            with self.subTest(duration=duration):
                got = self.form.illuminate(self.trapped, self.charge, duration, _expand(self.form))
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
        return DelayedExponentials(
            TAU, fraction=Parameter(self.rng.uniform(0.0, 0.05, size=(NCLASS,) + units), grid),
            fMid=Parameter(self.rng.uniform(0.0, 1.0, size=(NCLASS,) + units), grid),
            profile=Parameter(self.rng.uniform(0.0, 1.3, size=units), grid))

    def perPixel(self, form):
        return DelayedExponentials(TAU, **{name: Parameter(p.expand(SHAPE), BlockGrid(1, 1))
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
        model = PersistenceModel(form=_form(fMid=0.5, profile=0.9))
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
        labels = rng.randint(0, 4, size=SHAPE).astype(np.int32)
        self.form = DelayedExponentials(
            TAU, fraction=Parameter(rng.uniform(0.0, 0.05, size=(NCLASS,) + units), grid),
            fMid=_perClass(np.array([0.0, 0.25, 0.5, 0.75, 1.0])),
            profile=Parameter(np.asarray(rng.uniform(0.0, 1.3, size=4), dtype=np.float32),
                              LabelGrid(labels)))

    def checkSame(self, got):
        self.assertIs(type(got), DelayedExponentials)
        np.testing.assert_array_equal(got.tau, self.form.tau)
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
                self.checkSame(DelayedExponentials.fromFitsHdus(hdul))

    def testModelFileRoundTrip(self):
        model = PersistenceModel(form=self.form, provenance={"source": "PIPE2D-1734 delay1_00 n1"})
        with lsst.utils.tests.getTempFilePath(".fits") as path:
            saveFits(path, model)
            with fits.open(path) as hdul:
                self.assertEqual(hdul[0].header["MODEL"], "DELAYEXP")
                self.assertEqual(hdul[0].header["MODELVER"], DelayedExponentials.version)
            got = loadFits(path)
        self.checkSame(got.form)
        self.assertEqual(got.provenance, {"source": "PIPE2D-1734 delay1_00 n1"})


class ReferenceTestCase(lsst.utils.tests.TestCase):
    """Through the engine, the form reproduces PIPE2D-1734's ``step()`` exposure by exposure."""

    @classmethod
    def setUpClass(cls):
        with np.load(REFERENCE) as data:
            cls.ref = {key: data[key] for key in data.files}

    def form(self, case):
        nCell = len(self.ref["profile"])
        grid = BlockGrid(1, 1)
        return DelayedExponentials(
            self.ref[f"{case}_tau"],
            fraction=Parameter(np.broadcast_to(self.ref[f"{case}_fraction"][:, None, None],
                                               (NCLASS, 1, nCell)).copy(), grid),
            fMid=Parameter(np.broadcast_to(self.ref[f"{case}_fMid"][:, None, None],
                                           (NCLASS, 1, nCell)).copy(), grid),
            profile=Parameter(self.ref["profile"][None, :], grid))

    def runEngine(self, case):
        """The state at each exposure's light-off, ``(nExp, nCell, nClass)``."""
        form = self.form(case)
        model = PersistenceModel(form=form)
        nCell = len(self.ref["profile"])
        state = _state(tau=form.tau, shape=(1, nCell))
        start, ends = START, []
        for i, (rate, tExp, dtGap) in enumerate(zip(self.ref["fluxRate"], self.ref["tExp"],
                                                    self.ref["dtGap"])):
            end = start + tExp/SECONDS_PER_DAY
            event = Exposure(visit=i, start=start, duration=float(tExp), charge=(rate*tExp)[None, :],
                             source="measured")
            state = advance(state, model, [event], until=end)
            ends.append(np.asarray(state.trapped[:, 0, :], dtype=float).T.copy())
            start = end + dtGap/SECONDS_PER_DAY
        self.assertEqual(int(state.flags.max()), 0)
        return np.array(ends)

    def testCasesCoverTheShippedAndTheGeneralForm(self):
        np.testing.assert_array_equal(self.ref["calib_fMid"], np.ones(NCLASS))
        self.assertEqual(len(np.unique(self.ref["mixed_fMid"])), NCLASS)
        np.testing.assert_array_equal(self.ref["calib_tau"], TAU)

    def testEngineReproducesStep(self):
        for case in ("calib", "mixed"):
            with self.subTest(case=case):
                got = self.runEngine(case)
                expected = self.ref[f"{case}_qEnd"]
                # The engine stores the state as float32 between exposures.
                np.testing.assert_allclose(got, expected, rtol=1e-6, atol=1e-9*np.max(np.abs(expected)))

    def testFormAloneReproducesStep(self):
        # One exposure at a time from 1734's own carried state.
        for case in ("calib", "mixed"):
            form = self.form(case)
            params = expandParameters(form.parameters, (1, len(self.ref["profile"])))
            previous = np.zeros_like(self.ref[f"{case}_qEnd"][0])
            for i, (rate, tExp) in enumerate(zip(self.ref["fluxRate"], self.ref["tExp"])):
                with self.subTest(case=case, exposure=i):
                    got = form.illuminate(previous.T[:, None, :], (rate*tExp)[None, :], float(tExp),
                                          params)[:, 0, :].T
                    np.testing.assert_allclose(got, self.ref[f"{case}_qEnd"][i], rtol=1e-6, atol=1e-9)
                previous = self.ref[f"{case}_qNext"][i]


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
