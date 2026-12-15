// SPDX-License-Identifier: MIT
#include <ddc/ddc.hpp>
#include <ddc/kernels/splines.hpp>

#include <gtest/gtest.h>

#include "constant_extrapolation_rules_onion.hpp"
#include "multipatch_field.hpp"
#include "multipatch_field_mem.hpp"
#include "multipatch_spline_interpolation.hpp"
#include "spline_testing_tools.hpp"
#include "vector_field.hpp"
#include "vector_field_evaluation.hpp"

namespace {

using VectorDimsRTheta = VectorIndexSet<R, Theta>;

using MultipatchSplineRThetaInterpolation = MultipatchSplineInterpolator2D<
        PatchLocator<DeviceExecSpace>,
        ConstantExtrapolationRuleOnion<PatchLocator<DeviceExecSpace>>,
        SplineBoundaryClosure::Greville_Greville,
        SplineBoundaryClosure::Periodic>;

using MultipatchSplineRThetaEvaluator = MultipatchSplineRThetaInterpolation::EvaluatorType;

/**
 * @brief Fill vector spline coefficients from scalar spline coefficients: the R component
 * is a copy of the scalar coefficients and the Theta component is twice the scalar
 * coefficients.
 */
template <class Patch>
void fill_vector_coeffs(
        DVectorField<typename Patch::IdxRangeBS12, VectorDimsRTheta> vector_coeffs,
        DConstField<typename Patch::IdxRangeBS12> coeffs)
{
    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(coeffs),
            KOKKOS_LAMBDA(Idx<typename Patch::BSplines1, typename Patch::BSplines2> const idx) {
                ddcHelper::get<R>(vector_coeffs)(idx) = coeffs(idx);
                ddcHelper::get<Theta>(vector_coeffs)(idx) = 2. * coeffs(idx);
            });
}

/**
 * @brief Set the evaluation points to the grid points shifted by a small offset (so that
 * some points of Patch1 lie on Patch2 and some points of Patch2 lie outside of the domain).
 */
template <class Patch>
void set_eval_points(Field<Coord<R, Theta>, typename Patch::IdxRange12> eval_points)
{
    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(eval_points),
            KOKKOS_LAMBDA(typename Patch::Idx12 const idx) {
                eval_points(idx) = ddc::coordinate(idx) + Coord<R, Theta>(0.01, 0.1);
            });
}

/**
 * @brief Check that the R component of the evaluated vector field matches the scalar
 * evaluation and that the Theta component matches twice the scalar evaluation.
 */
template <class Patch>
void check_components(
        DVectorConstField<typename Patch::IdxRange12, VectorDimsRTheta> eval,
        DConstField<typename Patch::IdxRange12> expected)
{
    auto const eval_r_host = ddc::create_mirror_and_copy(ddcHelper::get<R>(eval));
    auto const eval_theta_host = ddc::create_mirror_and_copy(ddcHelper::get<Theta>(eval));
    auto const expected_host = ddc::create_mirror_and_copy(expected);
    ddc::host_for_each(get_idx_range(expected), [&](typename Patch::Idx12 const idx) {
        EXPECT_NEAR(eval_r_host(idx), expected_host(idx), 1e-13);
        EXPECT_NEAR(eval_theta_host(idx), 2. * expected_host(idx), 1e-13);
    });
}

/**
 * @brief Check ndEval::evaluate at single coordinates on device against the scalar
 * evaluation of the collection.
 */
void check_single_coords(
        MultipatchSplineRThetaEvaluator const& evaluator,
        Kokkos::View<Coord<R, Theta>*, Kokkos::DefaultExecutionSpace::memory_space> const& coords,
        MultipatchDVectorConstField<MultipatchIdxRangeBS, VectorDimsRTheta> const& vector_coeffs,
        MultipatchDConstField<MultipatchIdxRangeBS> const& coeffs)
{
    double max_error = 0;
    Kokkos::parallel_reduce(
            coords.extent(0),
            KOKKOS_LAMBDA(int i, double& err) {
                Vector<double, R, Theta> const eval
                        = ndEval::evaluate(evaluator, coords(i), vector_coeffs);
                double const expected = evaluator(coords(i), coeffs);
                err = Kokkos::max(err, Kokkos::abs(ddcHelper::get<R>(eval) - expected));
                err = Kokkos::max(err, Kokkos::abs(ddcHelper::get<Theta>(eval) - 2. * expected));
            },
            Kokkos::Max<double>(max_error));
    EXPECT_LE(max_error, 1e-13);
}

class VectorFieldEvaluationMultipatchTest : public MultipatchSplineOnionShapeTest
{
protected:
    LogicalToPhysicalMapping const to_physical_mapping;
    PhysicalToLogicalMapping const to_logical_mapping;

    MultipatchSplineRThetaInterpolation const interpolation;

    MultipatchIdxRangeBS const all_spline_idx_ranges;

    /// Vector coefficients: R component = splines, Theta component = 2 * splines.
    MultipatchDVectorFieldMem<MultipatchIdxRangeBS, VectorDimsRTheta> vector_coeffs_alloc;

public:
    VectorFieldEvaluationMultipatchTest()
        : to_physical_mapping()
        , to_logical_mapping()
        , interpolation(
                  all_idx_ranges,
                  PatchLocator<
                          DeviceExecSpace>(all_idx_ranges, to_physical_mapping, to_logical_mapping),
                  ConstantExtrapolationRuleOnion<PatchLocator<DeviceExecSpace>>(r1_min, r2_max))
        , all_spline_idx_ranges(spline_idx_range_rtheta1, spline_idx_range_rtheta2)
        , vector_coeffs_alloc(all_spline_idx_ranges)
    {
        fill_vector_coeffs<Patch1>(vector_coeffs_alloc.get<Patch1>(), splines.get<Patch1>());
        fill_vector_coeffs<Patch2>(vector_coeffs_alloc.get<Patch2>(), splines.get<Patch2>());
    }
};

} // namespace


TEST_F(VectorFieldEvaluationMultipatchTest, EvaluateOnCoordField)
{
    MultipatchFieldMem<Coord<R, Theta>, MultipatchIdxRange> eval_points_alloc(all_idx_ranges);
    set_eval_points<Patch1>(eval_points_alloc.get<Patch1>());
    set_eval_points<Patch2>(eval_points_alloc.get<Patch2>());
    MultipatchConstField<Coord<R, Theta>, MultipatchIdxRange> const eval_points
            = get_const_field(eval_points_alloc);

    MultipatchSplineRThetaEvaluator const& evaluator = interpolation.get_evaluator();

    // Evaluate the vector field.
    MultipatchDVectorFieldMem<MultipatchIdxRange, VectorDimsRTheta> eval_alloc(all_idx_ranges);
    ndEval::evaluate(
            evaluator,
            get_field(eval_alloc),
            eval_points,
            get_const_field(vector_coeffs_alloc));

    // Evaluate the scalar field.
    MultipatchDFieldMem<MultipatchIdxRange> expected_alloc(all_idx_ranges);
    evaluator(get_field(expected_alloc), eval_points, splines);

    check_components<Patch1>(
            get_const_field(eval_alloc.get<Patch1>()),
            get_const_field(expected_alloc.get<Patch1>()));
    check_components<Patch2>(
            get_const_field(eval_alloc.get<Patch2>()),
            get_const_field(expected_alloc.get<Patch2>()));
}


TEST_F(VectorFieldEvaluationMultipatchTest, EvaluateOnSingleCoord)
{
    Kokkos::View<Coord<R, Theta>*, Kokkos::HostSpace> coords_host("coords_host", 5);
    coords_host(0) = Coord<R, Theta>(0.5, 0.0); // Patch1
    coords_host(1) = Coord<R, Theta>(1.1, M_PI); // Patch2
    coords_host(2) = Coord<R, Theta>(0.5, 1.5 * M_PI); // Patch1
    coords_host(3) = Coord<R, Theta>(1.9, 4 * M_PI); // Patch2
    coords_host(4) = Coord<R, Theta>(2.3, -M_PI); // Outside the domain
    Kokkos::View<Coord<R, Theta>*, Kokkos::DefaultExecutionSpace::memory_space> coords = Kokkos::
            create_mirror_view_and_copy(Kokkos::DefaultExecutionSpace::memory_space(), coords_host);

    check_single_coords(
            interpolation.get_evaluator(),
            coords,
            get_const_field(vector_coeffs_alloc),
            splines);
}
