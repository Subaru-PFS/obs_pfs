#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "ndarray.h"

#include "lsst/pex/exceptions.h"

#include "lsst/obs/pfs/cti.h"


namespace lsst {
namespace obs {
namespace pfs {


TrapModel::TrapModel(
    Array const& density,
    Array const& tau,
    Array const& beta,
    double threshold,
    double chargeScale,
    int numExpress
) : _density(ndarray::copy(density)),
    _tau(ndarray::copy(tau)),
    _beta(ndarray::copy(beta)),
    _threshold(threshold),
    _chargeScale(chargeScale),
    _numExpress(numExpress)
{
    if (tau.size() != density.size() || beta.size() != density.size()) {
        throw LSST_EXCEPT(
            lsst::pex::exceptions::LengthError,
            "density, tau and beta must have the same length (the number of trap species)"
        );
    }
    if (numExpress < 1) {
        throw LSST_EXCEPT(lsst::pex::exceptions::InvalidParameterError, "numExpress must be positive");
    }
    if (chargeScale <= 0) {
        throw LSST_EXCEPT(lsst::pex::exceptions::InvalidParameterError, "chargeScale must be positive");
    }
    for (std::size_t ii = 0; ii < tau.size(); ++ii) {
        if (!(tau[ii] > 0)) {
            throw LSST_EXCEPT(lsst::pex::exceptions::InvalidParameterError, "tau must be positive");
        }
    }
}


void TrapModel::_simulate(
    ndarray::Array<double, 2, 2> const& image,
    ndarray::Array<double, 2, 2> const& transfers,
    double maxTransfers
) const {
    std::size_t const numRows = image.getShape()[0];
    std::size_t const numColumns = image.getShape()[1];
    std::size_t const numSpecies = getNumSpecies();
    if (numRows == 0 || numColumns == 0) {
        return;
    }
    if (!std::isfinite(maxTransfers)) {
        maxTransfers = -std::numeric_limits<double>::infinity();
        for (std::size_t yy = 0; yy < numRows; ++yy) {
            maxTransfers = std::max(maxTransfers, *std::max_element(transfers[yy].begin(), transfers[yy].end()));
        }
    }
    if (maxTransfers <= 0 || std::none_of(_density.begin(), _density.end(), [](double dd) { return dd > 0; })) {
        return;
    }
    double const block = maxTransfers/_numExpress;
    std::vector<double> release(numSpecies);
    for (std::size_t ss = 0; ss < numSpecies; ++ss) {
        release[ss] = 1.0 - std::exp(-1.0/_tau[ss]);
    }

    // Number of traps reachable by a packet
    auto const reachable = [this](double packet, std::size_t species) {
        double const excess = packet - _threshold;
        return excess > 0 ? _density[species]*std::pow(excess/_chargeScale, _beta[species]) : 0.0;
    };

    std::vector<double> occupancy(numSpecies*numColumns);  // [species][column]
    for (int express = 0; express < _numExpress; ++express) {
        // Traps start filled to the level of the first row read
        for (std::size_t ss = 0; ss < numSpecies; ++ss) {
            for (std::size_t xx = 0; xx < numColumns; ++xx) {
                occupancy[ss*numColumns + xx] = reachable(image[0][xx], ss);
            }
        }
        double const start = express*block;
        for (std::size_t yy = 0; yy < numRows; ++yy) {
            auto row = image[yy];
            auto rowTransfers = transfers[yy];
            for (std::size_t xx = 0; xx < numColumns; ++xx) {
                double const mult = std::clamp(rowTransfers[xx] - start, 0.0, block);
                if (mult <= 0) {
                    continue;  // no transfers in this block: nothing changes
                }
                double packet = row[xx];
                for (std::size_t ss = 0; ss < numSpecies; ++ss) {
                    double & occ = occupancy[ss*numColumns + xx];
                    double const released = occ*release[ss];
                    occ -= released;
                    packet += released*mult;
                    double capture = std::max(reachable(packet, ss) - occ, 0.0);
                    capture = std::min(capture, std::max(packet, 0.0)/mult);
                    packet -= capture*mult;
                    occ += capture;
                }
                row[xx] = packet;
            }
        }
    }
}


namespace {

// Copy an image into a double-precision array with rows in readout order
template <typename T>
ndarray::Array<double, 2, 2> toReadoutOrder(ndarray::Array<T, 2, 1> const& image, bool reverse) {
    std::size_t const numRows = image.getShape()[0];
    ndarray::Array<double, 2, 2> result = ndarray::allocate(image.getShape());
    for (std::size_t yy = 0; yy < numRows; ++yy) {
        std::copy(image[yy].begin(), image[yy].end(), result[reverse ? numRows - 1 - yy : yy].begin());
    }
    return result;
}


// Copy a double-precision array with rows in readout order back into an image
template <typename T>
void fromReadoutOrder(
    ndarray::Array<double, 2, 2> const& ordered,
    ndarray::Array<T, 2, 1> const& image,
    bool reverse
) {
    std::size_t const numRows = image.getShape()[0];
    for (std::size_t yy = 0; yy < numRows; ++yy) {
        auto const& source = ordered[reverse ? numRows - 1 - yy : yy];
        std::transform(source.begin(), source.end(), image[yy].begin(), [](double value) {
            return static_cast<T>(value);
        });
    }
}


// Transfers for each pixel, with rows in readout order, from the transfers of each row
template <typename T>
ndarray::Array<double, 2, 2> broadcastTransfers(
    ndarray::Array<T, 2, 1> const& image,
    ndarray::Array<double, 1, 1> const& transfers,
    bool reverse
) {
    std::size_t const numRows = image.getShape()[0];
    if (transfers.size() != numRows) {
        throw LSST_EXCEPT(
            lsst::pex::exceptions::LengthError,
            "transfers must have one element for each row of the image"
        );
    }
    ndarray::Array<double, 2, 2> result = ndarray::allocate(image.getShape());
    for (std::size_t yy = 0; yy < numRows; ++yy) {
        result[reverse ? numRows - 1 - yy : yy].deep() = transfers[yy];
    }
    return result;
}


// Transfers for each pixel, with rows in readout order
template <typename T>
ndarray::Array<double, 2, 2> orderTransfers(
    ndarray::Array<T, 2, 1> const& image,
    ndarray::Array<double, 2, 1> const& transfers,
    bool reverse
) {
    if (transfers.getShape() != image.getShape()) {
        throw LSST_EXCEPT(
            lsst::pex::exceptions::LengthError,
            "transfers must have the same shape as the image"
        );
    }
    return toReadoutOrder(transfers, reverse);
}

}  // anonymous namespace


template <typename T>
void TrapModel::simulate(
    ndarray::Array<T, 2, 1> const& image,
    ndarray::Array<double, 1, 1> const& transfers,
    bool reverse,
    double maxTransfers
) const {
    ndarray::Array<double, 2, 2> const ordTransfers = broadcastTransfers(image, transfers, reverse);
    ndarray::Array<double, 2, 2> ordered = toReadoutOrder(image, reverse);
    _simulate(ordered, ordTransfers, maxTransfers);
    fromReadoutOrder(ordered, image, reverse);
}


template <typename T>
void TrapModel::simulate(
    ndarray::Array<T, 2, 1> const& image,
    ndarray::Array<double, 2, 1> const& transfers,
    bool reverse,
    double maxTransfers
) const {
    ndarray::Array<double, 2, 2> const ordTransfers = orderTransfers(image, transfers, reverse);
    ndarray::Array<double, 2, 2> ordered = toReadoutOrder(image, reverse);
    _simulate(ordered, ordTransfers, maxTransfers);
    fromReadoutOrder(ordered, image, reverse);
}


template <typename T>
void TrapModel::_correct(
    ndarray::Array<T, 2, 1> const& image,
    ndarray::Array<double, 2, 2> const& transfers,
    bool reverse,
    int iterations,
    double maxTransfers
) const {
    ndarray::Array<double, 2, 2> const observed = toReadoutOrder(image, reverse);
    ndarray::Array<double, 2, 2> estimate = ndarray::copy(observed);
    ndarray::Array<double, 2, 2> readout = ndarray::allocate(observed.getShape());
    for (int ii = 0; ii < iterations; ++ii) {
        readout.deep() = estimate;
        _simulate(readout, transfers, maxTransfers);
        estimate.deep() += observed - readout;
    }
    fromReadoutOrder(estimate, image, reverse);
}


template <typename T>
void TrapModel::correct(
    ndarray::Array<T, 2, 1> const& image,
    ndarray::Array<double, 1, 1> const& transfers,
    bool reverse,
    int iterations,
    double maxTransfers
) const {
    _correct(image, broadcastTransfers(image, transfers, reverse), reverse, iterations, maxTransfers);
}


template <typename T>
void TrapModel::correct(
    ndarray::Array<T, 2, 1> const& image,
    ndarray::Array<double, 2, 1> const& transfers,
    bool reverse,
    int iterations,
    double maxTransfers
) const {
    _correct(image, orderTransfers(image, transfers, reverse), reverse, iterations, maxTransfers);
}


// Explicit instantiation
#define INSTANTIATE(TYPE) \
template void TrapModel::simulate( \
    ndarray::Array<TYPE, 2, 1> const&, ndarray::Array<double, 1, 1> const&, bool, double \
) const; \
template void TrapModel::simulate( \
    ndarray::Array<TYPE, 2, 1> const&, ndarray::Array<double, 2, 1> const&, bool, double \
) const; \
template void TrapModel::correct( \
    ndarray::Array<TYPE, 2, 1> const&, ndarray::Array<double, 1, 1> const&, bool, int, double \
) const; \
template void TrapModel::correct( \
    ndarray::Array<TYPE, 2, 1> const&, ndarray::Array<double, 2, 1> const&, bool, int, double \
) const;

INSTANTIATE(float);
INSTANTIATE(double);


}}}  // namespace lsst::obs::pfs
