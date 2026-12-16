// SPDX-License-Identifier: MIT
#include <ddc/ddc.hpp>

#include <gtest/gtest.h>

#include "cartesian_to_circular.hpp"
#include "czarny_to_cartesian.hpp"
#include "ddc_alias_inline_functions.hpp"
#include "ddc_helper.hpp"
#include "discrete_mapping.hpp"
#include "geometry_coord_transformations_tests.hpp"
#include "mesh_builder.hpp"
#include "newton_inverse_mapping.hpp"

namespace {

struct GridRTarget : UniformGridBase<R>
{
};
struct GridThetaTarget : UniformGridBase<Theta>
{
};

using IdxRangeRThetaTarget = IdxRange<GridRTarget, GridThetaTarget>;
using IdxRThetaTarget = Idx<GridRTarget, GridThetaTarget>;

/**
 * Approximate inverse of the Czarny mapping: a circular inversion around the O-point.
 * Near the O-point the Czarny mapping behaves like x = x_0 - r cos(theta), y = y_0 + c r sin(theta),
 * so the geometric angle is pi - theta.
 */
class CircularGuessForCzarny
{
    CartesianToCircular<X, Y, R, Theta> m_to_circular;

public:
    explicit CircularGuessForCzarny(CoordXY const& o_point) : m_to_circular(o_point) {}

    KOKKOS_FUNCTION CoordRTheta operator()(CoordXY const& coord) const
    {
        CoordRTheta const circular_coord = m_to_circular(coord);
        return CoordRTheta(ddc::get<R>(circular_coord), M_PI - ddc::get<Theta>(circular_coord));
    }
};

/// Clamp r into [r_min, r_max] and wrap theta into [theta_min, theta_max).
class RestrictToPolarDomain
{
    double m_r_min;
    double m_r_max;
    double m_theta_min;
    double m_theta_max;

public:
    RestrictToPolarDomain(double r_min, double r_max, double theta_min, double theta_max)
        : m_r_min(r_min)
        , m_r_max(r_max)
        , m_theta_min(theta_min)
        , m_theta_max(theta_max)
    {
    }

    KOKKOS_FUNCTION CoordRTheta operator()(CoordRTheta const& coord, CoordXY) const
    {
        double const r = Kokkos::min(Kokkos::max(double(ddc::get<R>(coord)), m_r_min), m_r_max);
        double const period = m_theta_max - m_theta_min;
        double theta = Kokkos::fmod(ddc::get<Theta>(coord) - m_theta_min, period);
        if (theta < 0) {
            theta += period;
        }
        return CoordRTheta(r, theta + m_theta_min);
    }
};

} // namespace

void test_NewtonInverseMapping__DiscreteCzarny()
{
    std::size_t const Nr = 16;
    std::size_t const Nt = 32;
    CzarnyToCartesian<R, Theta, X, Y> const analytical_mapping(0.3, 1.4);

    // Build the discrete mapping
    CoordR const r_min(0.0);
    CoordR const r_max(1.0);
    CoordTheta const theta_min(0.0);
    CoordTheta const theta_max(2.0 * M_PI);

    std::vector<CoordR> r_break_points = build_uniform_break_points(r_min, r_max, IdxStepR(Nr));
    std::vector<CoordTheta> theta_break_points
            = build_uniform_break_points(theta_min, theta_max, IdxStepTheta(Nt));

    ddc::init_discrete_space<BSplinesR>(r_break_points);
    ddc::init_discrete_space<BSplinesTheta>(theta_break_points);

    ddc::init_discrete_space<GridR>(InterpPointsR::get_sampling<GridR>());
    ddc::init_discrete_space<GridTheta>(InterpPointsTheta::get_sampling<GridTheta>());

    IdxRangeR interpolation_idx_range_r(InterpPointsR::get_domain<GridR>());
    IdxRangeTheta interpolation_idx_range_theta(InterpPointsTheta::get_domain<GridTheta>());
    IdxRangeRTheta grid(interpolation_idx_range_r, interpolation_idx_range_theta);

    SplineInterpolatorRTheta<Kokkos::DefaultExecutionSpace> interpolator(grid);
    DVectorFieldMem<IdxRangeRTheta, VectorIndexSet<X, Y>> analytical_vals_alloc(grid);
    DVectorField<IdxRangeRTheta, VectorIndexSet<X, Y>> analytical_vals
            = get_field(analytical_vals_alloc);

    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            grid,
            KOKKOS_LAMBDA(IdxRTheta idx) {
                CoordXY coord = analytical_mapping(ddc::coordinate(idx));
                ddcHelper::get<X>(analytical_vals)(idx) = ddc::get<X>(coord);
                ddcHelper::get<Y>(analytical_vals)(idx) = ddc::get<Y>(coord);
            });

    DVectorFieldMem<IdxRangeBSRTheta, VectorIndexSet<X, Y>> coeffs_alloc(
            get_spline_idx_range(interpolator.get_builder()));
    DVectorField<IdxRangeBSRTheta, VectorIndexSet<X, Y>> coeffs = get_field(coeffs_alloc);
    interpolator.get_builder()(
            ddcHelper::get<X>(coeffs),
            get_const_field(ddcHelper::get<X>(analytical_vals)));
    interpolator.get_builder()(
            ddcHelper::get<Y>(coeffs),
            get_const_field(ddcHelper::get<Y>(analytical_vals)));

    typename SplineInterpolatorRTheta<Kokkos::DefaultExecutionSpace>::EvaluatorType evaluator = interpolator.get_evaluator();

    DiscreteMapping<
            CoordRTheta,
            CoordXY,
            typename SplineInterpolatorRTheta<Kokkos::DefaultExecutionSpace>::EvaluatorType>
            mapping(coeffs, evaluator);

    // Build target points which do not lie on the interpolation grid
    IdxStep<GridRTarget> const nr_target(10);
    IdxStep<GridThetaTarget> const nt_target(20);
    ddc::init_discrete_space<GridRTarget>(
            GridRTarget::init<GridRTarget>(CoordR(0.13), CoordR(0.97), nr_target));
    ddc::init_discrete_space<GridThetaTarget>(
            GridThetaTarget::init<
                    GridThetaTarget>(CoordTheta(0.05), CoordTheta(2.0 * M_PI - 0.07), nt_target));
    IdxRangeRThetaTarget target_idx_range(
            IdxRange<GridRTarget>(Idx<GridRTarget>(0), nr_target),
            IdxRange<GridThetaTarget>(Idx<GridThetaTarget>(0), nt_target));

    FieldMem<CoordRTheta, IdxRangeRThetaTarget>
            expected_coords_alloc("expected_coords", target_idx_range);
    FieldMem<CoordXY, IdxRangeRThetaTarget>
            physical_coords_alloc("physical_coords", target_idx_range);
    FieldMem<CoordRTheta, IdxRangeRThetaTarget>
            logical_coords_alloc("logical_coords", target_idx_range);
    Field<CoordRTheta, IdxRangeRThetaTarget> expected_coords = get_field(expected_coords_alloc);
    Field<CoordXY, IdxRangeRThetaTarget> physical_coords = get_field(physical_coords_alloc);
    Field<CoordRTheta, IdxRangeRThetaTarget> logical_coords = get_field(logical_coords_alloc);

    ddc::parallel_for_each(
            "fill_target_coords",
            Kokkos::DefaultExecutionSpace(),
            target_idx_range,
            KOKKOS_LAMBDA(IdxRThetaTarget const idx) {
                expected_coords(idx) = CoordRTheta(ddc::coordinate(idx));
                physical_coords(idx) = mapping(expected_coords(idx));
            });

    double const tolerance = 1e-12;
    newton_inverse_mapping(
            Kokkos::DefaultExecutionSpace(),
            Kokkos::View<CoordRTheta*>(logical_coords.data_handle(), target_idx_range.size()),
            mapping,
            Kokkos::View<const CoordXY*>(physical_coords.data_handle(), target_idx_range.size()),
            CircularGuessForCzarny(analytical_mapping(CoordRTheta(0.0, 0.0))),
            RestrictToPolarDomain(r_min, r_max, theta_min, theta_max),
            tolerance);

    auto expected_coords_host = ddc::create_mirror_view_and_copy(expected_coords);
    auto physical_coords_host = ddc::create_mirror_view_and_copy(physical_coords);
    auto logical_coords_host = ddc::create_mirror_view_and_copy(logical_coords);

    ddc::host_for_each(target_idx_range, [&](IdxRThetaTarget const j) {
        CoordRTheta const expected = expected_coords_host(j);
        CoordRTheta const calculated = logical_coords_host(j);
        CoordXY const mapped = mapping(calculated);
        EXPECT_NEAR(ddc::get<X>(mapped), ddc::get<X>(physical_coords_host(j)), tolerance);
        EXPECT_NEAR(ddc::get<Y>(mapped), ddc::get<Y>(physical_coords_host(j)), tolerance);
        EXPECT_NEAR(ddc::get<R>(calculated), ddc::get<R>(expected), 1e-10);
        double const theta_diff = std::
                remainder(ddc::get<Theta>(calculated) - ddc::get<Theta>(expected), 2.0 * M_PI);
        EXPECT_NEAR(theta_diff, 0.0, 1e-10);
    });
}

TEST(NewtonInverseMapping, DiscreteCzarny)
{
    test_NewtonInverseMapping__DiscreteCzarny();
}
