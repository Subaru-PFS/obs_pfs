#include <limits>

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "ndarray/pybind11.h"

#include "lsst/cpputils/python.h"

#include "lsst/obs/pfs/cti.h"


namespace py = pybind11;
using namespace pybind11::literals;

namespace lsst {
namespace obs {
namespace pfs {

namespace {


template <typename T, typename Transfers>
void declareMethods(py::class_<TrapModel> & cls) {
    double const nan = std::numeric_limits<double>::quiet_NaN();
    cls.def(
        "simulate",
        py::overload_cast<ndarray::Array<T, 2, 1> const&, Transfers const&, bool, double>(
            &TrapModel::simulate<T>, py::const_
        ),
        "image"_a, "transfers"_a, "reverse"_a=false, "maxTransfers"_a=nan
    );
    cls.def(
        "correct",
        py::overload_cast<ndarray::Array<T, 2, 1> const&, Transfers const&, bool, int, double>(
            &TrapModel::correct<T>, py::const_
        ),
        "image"_a, "transfers"_a, "reverse"_a=false, "iterations"_a=3, "maxTransfers"_a=nan
    );
}


PYBIND11_MODULE(cti, mod) {
    py::class_<TrapModel> cls(mod, "TrapModel");
    cls.def(
        py::init<
            ndarray::Array<double, 1, 1> const&,
            ndarray::Array<double, 1, 1> const&,
            ndarray::Array<double, 1, 1> const&,
            double,
            double,
            int
        >(),
        "density"_a,
        "tau"_a,
        "beta"_a,
        "threshold"_a=0.0,
        "chargeScale"_a=1000.0,
        "numExpress"_a=5
    );
    cls.def_property_readonly("numSpecies", &TrapModel::getNumSpecies);
    cls.def_property_readonly("density", &TrapModel::getDensity);
    cls.def_property_readonly("tau", &TrapModel::getTau);
    cls.def_property_readonly("beta", &TrapModel::getBeta);
    cls.def_property_readonly("threshold", &TrapModel::getThreshold);
    cls.def_property_readonly("chargeScale", &TrapModel::getChargeScale);
    cls.def_property_readonly("numExpress", &TrapModel::getNumExpress);
    // double first, so that float64 arrays aren't converted to float32
    declareMethods<double, ndarray::Array<double, 1, 1>>(cls);
    declareMethods<double, ndarray::Array<double, 2, 1>>(cls);
    declareMethods<float, ndarray::Array<double, 1, 1>>(cls);
    declareMethods<float, ndarray::Array<double, 2, 1>>(cls);
    cls.def(py::pickle(
        [](TrapModel const& self) {
            return py::make_tuple(
                self.getDensity(),
                self.getTau(),
                self.getBeta(),
                self.getThreshold(),
                self.getChargeScale(),
                self.getNumExpress()
            );
        },
        [](py::tuple const& state) {
            return TrapModel(
                state[0].cast<ndarray::Array<double, 1, 1>>(),
                state[1].cast<ndarray::Array<double, 1, 1>>(),
                state[2].cast<ndarray::Array<double, 1, 1>>(),
                state[3].cast<double>(),
                state[4].cast<double>(),
                state[5].cast<int>()
            );
        }
    ));
}


}  // anonymous namespace

}}}  // namespace lsst::obs::pfs
