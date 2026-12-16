#ifndef LSST_OBS_PFS_CTI_H
#define LSST_OBS_PFS_CTI_H

#include "ndarray_fwd.h"

namespace lsst {
namespace obs {
namespace pfs {


/// Volume-driven charge trap model, for one amplifier and transfer direction
///
/// A packet of n electrons can reach
///     density * ((n - threshold)/chargeScale)**beta
/// traps of each species per transfer (none below the threshold); capture is
/// instant, and occupied traps release with probability 1 - exp(-1/tau) per
/// transfer. The transfers between a pixel and the amplifier are grouped
/// into numExpress blocks ("express", as in arCTIc).
class TrapModel {
  public:
    using Array = ndarray::Array<double, 1, 1>;

    /// Ctor
    ///
    /// @param density : traps per transfer of each species reachable by a
    ///     packet of chargeScale electrons (above the threshold).
    /// @param tau : release time of each species, in transfers.
    /// @param beta : power-law index of the reachable traps with packet size,
    ///     for each species.
    /// @param threshold : packet size (electrons) below which no traps are
    ///     reachable.
    /// @param chargeScale : packet size (electrons) at which density applies.
    /// @param numExpress : number of blocks the transfers are grouped into.
    TrapModel(
        Array const& density,
        Array const& tau,
        Array const& beta,
        double threshold=0.0,
        double chargeScale=1000.0,
        int numExpress=5
    );

    TrapModel(TrapModel const&) = default;
    TrapModel(TrapModel &&) = default;
    TrapModel & operator=(TrapModel const&) = default;
    TrapModel & operator=(TrapModel &&) = default;
    ~TrapModel() = default;

    std::size_t getNumSpecies() const { return _density.size(); }
    Array const& getDensity() const { return _density; }
    Array const& getTau() const { return _tau; }
    Array const& getBeta() const { return _beta; }
    double getThreshold() const { return _threshold; }
    double getChargeScale() const { return _chargeScale; }
    int getNumExpress() const { return _numExpress; }

    /// Read out an image through the traps, in place
    ///
    /// The transfers are along the first (row) index, so the traps of each
    /// column are independent.
    ///
    /// @param image : pixel values (electrons), indexed [row][column].
    /// @param transfers : number of transfers of each row.
    /// @param reverse : rows are read out in reverse order (last row first)?
    template <typename T>
    void simulate(
        ndarray::Array<T, 2, 1> const& image,
        ndarray::Array<double, 1, 1> const& transfers,
        bool reverse=false
    ) const;

    /// Correct an image for the traps, in place
    ///
    /// The inverse of ``simulate``, by iteration: the estimate is incremented
    /// by the difference between the observed image and the estimate read
    /// out through the traps.
    ///
    /// Arguments as for ``simulate``, plus:
    /// @param iterations : number of iterations.
    template <typename T>
    void correct(
        ndarray::Array<T, 2, 1> const& image,
        ndarray::Array<double, 1, 1> const& transfers,
        bool reverse=false,
        int iterations=3
    ) const;

  private:
    // Read out a double-precision image (with rows in readout order) in place
    void _simulate(
        ndarray::Array<double, 2, 2> const& image,
        ndarray::Array<double, 1, 1> const& transfers
    ) const;

    Array _density;
    Array _tau;
    Array _beta;
    double _threshold;
    double _chargeScale;
    int _numExpress;
};


}}}  // namespace lsst::obs::pfs

#endif  // include guard
