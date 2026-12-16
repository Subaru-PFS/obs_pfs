#ifndef LSST_OBS_PFS_CTI_H
#define LSST_OBS_PFS_CTI_H

#include <limits>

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
    /// @param maxTransfers : number of transfers that is divided into the
    ///     express blocks; if not finite, the maximum of ``transfers``.
    template <typename T>
    void simulate(
        ndarray::Array<T, 2, 1> const& image,
        ndarray::Array<double, 1, 1> const& transfers,
        bool reverse=false,
        double maxTransfers=std::numeric_limits<double>::quiet_NaN()
    ) const;

    /// Read out an image through the traps, in place, with transfers per pixel
    ///
    /// This allows several independent images (e.g., stamps from different
    /// parts of the detector) to be processed side by side.
    ///
    /// @param image : pixel values (electrons), indexed [row][column].
    /// @param transfers : number of transfers of each pixel, indexed
    ///     [row][column].
    /// @param reverse : rows are read out in reverse order (last row first)?
    /// @param maxTransfers : number of transfers that is divided into the
    ///     express blocks; if not finite, the maximum of ``transfers``.
    template <typename T>
    void simulate(
        ndarray::Array<T, 2, 1> const& image,
        ndarray::Array<double, 2, 1> const& transfers,
        bool reverse=false,
        double maxTransfers=std::numeric_limits<double>::quiet_NaN()
    ) const;

    /// Correct an image for the traps, in place
    ///
    /// The inverse of ``simulate``, by iteration: the estimate is incremented
    /// by the difference between the observed image and the estimate read
    /// out through the traps. Near the threshold, different images can be
    /// read out to the same image, so the inverse is not unique.
    ///
    /// Arguments as for ``simulate``, plus:
    /// @param iterations : number of iterations.
    template <typename T>
    void correct(
        ndarray::Array<T, 2, 1> const& image,
        ndarray::Array<double, 1, 1> const& transfers,
        bool reverse=false,
        int iterations=3,
        double maxTransfers=std::numeric_limits<double>::quiet_NaN()
    ) const;

    /// Correct an image for the traps, in place, with transfers per pixel
    ///
    /// Arguments as for the corresponding ``simulate``, plus:
    /// @param iterations : number of iterations.
    template <typename T>
    void correct(
        ndarray::Array<T, 2, 1> const& image,
        ndarray::Array<double, 2, 1> const& transfers,
        bool reverse=false,
        int iterations=3,
        double maxTransfers=std::numeric_limits<double>::quiet_NaN()
    ) const;

  private:
    // Read out a double-precision image (with rows in readout order) in place
    //
    // transfers has the same shape as the image (rows in readout order).
    void _simulate(
        ndarray::Array<double, 2, 2> const& image,
        ndarray::Array<double, 2, 2> const& transfers,
        double maxTransfers
    ) const;

    // Correct an image, given transfers in the same shape (rows in readout order)
    template <typename T>
    void _correct(
        ndarray::Array<T, 2, 1> const& image,
        ndarray::Array<double, 2, 2> const& transfers,
        bool reverse,
        int iterations,
        double maxTransfers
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
