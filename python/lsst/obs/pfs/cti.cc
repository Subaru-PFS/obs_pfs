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


template <typename T>
void declareMethods(py::class_<TrapModel> & cls) {
    cls.def(
        "simulate",
        &TrapModel::simulate<T>,
        "image"_a, "transfers"_a, "reverse"_a=false
    );
    cls.def(
        "correct",
        &TrapModel::correct<T>,
        "image"_a, "transfers"_a, "reverse"_a=false, "iterations"_a=3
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
    declareMethods<double>(cls);
    declareMethods<float>(cls);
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
