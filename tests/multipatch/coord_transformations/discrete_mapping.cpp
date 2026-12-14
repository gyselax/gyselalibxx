// SPDX-License-Identifier: MIT
#include <ddc/ddc.hpp>
#include <ddc/kernels/splines.hpp>

#include <gtest/gtest.h>

#include "constant_extrapolation_rules_onion.hpp"
#include "discrete_mapping.hpp"
#include "for_each_patch.hpp"
#include "multipatch_field.hpp"
#include "multipatch_field_mem.hpp"
#include "multipatch_math_tools.hpp"
#include "multipatch_spline_interpolation.hpp"
#include "spline_testing_tools.hpp"
#include "vector_field.hpp"
#include "vector_field_mem.hpp"

namespace {

using VectorDimsXY = VectorIndexSet<X, Y>;

using MultipatchSplineRThetaInterpolation = MultipatchSplineInterpolator2D<
        PatchLocator<DeviceExecSpace>,
        ConstantExtrapolationRuleOnion<PatchLocator<DeviceExecSpace>>,
        SplineBoundaryClosure::Greville_Greville,
        SplineBoundaryClosure::Periodic>;

using MultipatchDiscreteMapping = DiscreteMapping<
        Coord<R, Theta>,
        Coord<X, Y>,
        MultipatchSplineRThetaInterpolation::EvaluatorType>;

using CoordView = Kokkos::View<Coord<R, Theta>*, Kokkos::DefaultExecutionSpace::memory_space>;

/**
 * @brief Fill the values of the analytical mapping at the grid points of all the patches,
 * both as coordinates (for comparison) and as a vector field (to build the splines).
 *
 * This is a free function as a KOKKOS_LAMBDA cannot be defined in the constructor of the
 * test class when compiling with CUDA.
 */
void fill_mapping_values(
        MultipatchField<Coord<X, Y>, MultipatchIdxRange> coords,
        MultipatchDVectorField<MultipatchIdxRange, VectorDimsXY> values)
{
    LogicalToPhysicalMapping const mapping;

    parallel_for_each_patch(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(coords),
            KOKKOS_LAMBDA(IdxRuntimePatch<MultipatchIdxRange> const i) {
                visit_patch(i, [&]<class Patch>(typename Patch::Idx12 const idx) {
                    using Dim1 = typename Patch::Dim1;
                    using Dim2 = typename Patch::Dim2;
                    Coord<X, Y> const xy = mapping(Coord<Dim1, Dim2>(ddc::coordinate(idx)));
                    coords.template get<Patch>()(idx) = xy;
                    ddcHelper::assign_vector_field_element(
                            values.template get<Patch>(),
                            idx,
                            Vector<double, X, Y>(xy));
                });
            });
}

/**
 * @brief Get the maximum error between the Jacobian matrices of the discrete and the
 * analytical mapping at the given coordinates.
 */
double max_jacobian_error(MultipatchDiscreteMapping const& mapping, CoordView const& coords)
{
    LogicalToPhysicalMapping const analytical_mapping;
    double max_error = 0;
    Kokkos::parallel_reduce(
            coords.extent(0),
            KOKKOS_LAMBDA(int i, double& err) {
                DTensor<VectorDimsXY, VectorIndexSet<R_cov, Theta_cov>> const diff
                        = mapping.jacobian_matrix(coords(i))
                          - analytical_mapping.jacobian_matrix(coords(i));
                err = Kokkos::max(err, Kokkos::abs(ddcHelper::get<X, R_cov>(diff)));
                err = Kokkos::max(err, Kokkos::abs(ddcHelper::get<X, Theta_cov>(diff)));
                err = Kokkos::max(err, Kokkos::abs(ddcHelper::get<Y, R_cov>(diff)));
                err = Kokkos::max(err, Kokkos::abs(ddcHelper::get<Y, Theta_cov>(diff)));
            },
            Kokkos::Max<double>(max_error));
    return max_error;
}

class DiscreteMappingMultipatchTest : public MultipatchSplineOnionShapeTest
{
protected:
    LogicalToPhysicalMapping const to_physical_mapping;
    PhysicalToLogicalMapping const to_logical_mapping;

    MultipatchSplineRThetaInterpolation const interpolation;

    MultipatchIdxRangeBS const all_spline_idx_ranges;

    /// Values of the analytical mapping at the grid points.
    MultipatchFieldMem<Coord<X, Y>, MultipatchIdxRange> exact_coords_alloc;

    /// Spline coefficients of the X and Y components of the analytical mapping.
    MultipatchDVectorFieldMem<MultipatchIdxRangeBS, VectorDimsXY> mapping_coeffs_alloc;

public:
    DiscreteMappingMultipatchTest()
        : to_physical_mapping()
        , to_logical_mapping()
        , interpolation(
                  all_idx_ranges,
                  PatchLocator<
                          DeviceExecSpace>(all_idx_ranges, to_physical_mapping, to_logical_mapping),
                  ConstantExtrapolationRuleOnion<PatchLocator<DeviceExecSpace>>(r1_min, r2_max))
        , all_spline_idx_ranges(spline_idx_range_rtheta1, spline_idx_range_rtheta2)
        , exact_coords_alloc(all_idx_ranges)
        , mapping_coeffs_alloc(all_spline_idx_ranges)
    {
        MultipatchDVectorFieldMem<MultipatchIdxRange, VectorDimsXY> values_alloc(all_idx_ranges);
        fill_mapping_values(get_field(exact_coords_alloc), get_field(values_alloc));

        auto const& builder = interpolation.get_builder();
        builder(ddcHelper::get<X>(get_field(mapping_coeffs_alloc)),
                ddcHelper::get<X>(get_const_field(values_alloc)));
        builder(ddcHelper::get<Y>(get_field(mapping_coeffs_alloc)),
                ddcHelper::get<Y>(get_const_field(values_alloc)));
    }
};

} // namespace


TEST_F(DiscreteMappingMultipatchTest, CoordsOnGrid)
{
    MultipatchDiscreteMapping
            mapping(get_const_field(mapping_coeffs_alloc), interpolation.get_evaluator());

    MultipatchFieldMem<Coord<X, Y>, MultipatchIdxRange> coords_alloc(all_idx_ranges);
    mapping(Kokkos::DefaultExecutionSpace(), get_field(coords_alloc));

    // The tolerance is that of the interpolation error rather than machine precision: points
    // on the interface (r = 1) may be evaluated with the spline of the neighbouring patch,
    // whose interpolation points are different.
    EXPECT_LE(
            error_norm_inf(
                    Kokkos::DefaultExecutionSpace(),
                    get_const_field(coords_alloc),
                    get_const_field(exact_coords_alloc)),
            1e-3);
}


TEST_F(DiscreteMappingMultipatchTest, Jacobian)
{
    MultipatchDiscreteMapping const
            mapping(get_const_field(mapping_coeffs_alloc), interpolation.get_evaluator());

    // Points strictly inside the domain (derivatives cannot be evaluated outside).
    Kokkos::View<Coord<R, Theta>*, Kokkos::HostSpace> coords_host("coords_host", 4);
    coords_host(0) = Coord<R, Theta>(0.3, 1.0); // Patch1
    coords_host(1) = Coord<R, Theta>(0.8, 2.1); // Patch1
    coords_host(2) = Coord<R, Theta>(1.3, 4.0); // Patch2
    coords_host(3) = Coord<R, Theta>(1.95, 5.9); // Patch2
    CoordView const coords = Kokkos::
            create_mirror_view_and_copy(Kokkos::DefaultExecutionSpace::memory_space(), coords_host);

    EXPECT_LE(max_jacobian_error(mapping, coords), 5e-2);
}
