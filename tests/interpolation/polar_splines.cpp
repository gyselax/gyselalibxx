#include <cmath>
#include <random>

#include <ddc/ddc.hpp>
#include <ddc/kernels/splines.hpp>

#include <gtest/gtest.h>

#include "circular_to_cartesian.hpp"
#include "czarny_to_cartesian.hpp"
#include "discrete_poloidal_cs_spline_mapping.hpp"
#include "discrete_poloidal_cs_spline_mapping_builder.hpp"
#include "polar_bsplines.hpp"
#include "polar_spline_evaluator.hpp"
#include "spline_interpolation.hpp"
#include "view.hpp"

namespace {

struct R_cov;
struct Theta_cov;
struct R
{
    static constexpr bool PERIODIC = false;
    using Dual = R_cov;
};
struct Theta
{
    static constexpr bool PERIODIC = true;
    using Dual = Theta_cov;
};
struct R_cov
{
    using Dual = R;
};
struct Theta_cov
{
    using Dual = Theta;
};
struct X
{
    using Dual = X;
};
struct Y
{
    using Dual = Y;
};

static constexpr std::size_t spline_r_degree = DEGREE_R;
static constexpr std::size_t spline_theta_degree = DEGREE_P;
static constexpr int continuity = CONTINUITY;

struct BSplinesR : ddc::NonUniformBSplines<R, spline_r_degree, R::PERIODIC>
{
};
#if defined(BSPLINES_TYPE_UNIFORM)
struct BSplinesTheta : ddc::UniformBSplines<Theta, spline_theta_degree, Theta::PERIODIC>
{
};
#elif defined(BSPLINES_TYPE_NON_UNIFORM)
struct BSplinesTheta : ddc::NonUniformBSplines<Theta, spline_theta_degree, Theta::PERIODIC>
{
};
#endif

using GrevillePointsR = ddc::GrevilleInterpolationPoints<
        BSplinesR,
        ddc::SplineBuilderClosure::GREVILLE,
        ddc::SplineBuilderClosure::GREVILLE>;
using GrevillePointsTheta = ddc::GrevilleInterpolationPoints<
        BSplinesTheta,
        ddc::SplineBuilderClosure::PERIODIC,
        ddc::SplineBuilderClosure::PERIODIC>;

struct GridR : GrevillePointsR::interpolation_discrete_dimension_type
{
};
struct GridTheta : GrevillePointsTheta::interpolation_discrete_dimension_type
{
};
struct BSplines : PolarBSplines<BSplinesR, BSplinesTheta, continuity>
{
};

#if defined(CIRCULAR_MAPPING)
using CircToCart = CircularToCartesian<R, Theta, X, Y>;
#elif defined(CZARNY_MAPPING)
using CircToCart = CzarnyToCartesian<R, Theta, X, Y>;
#endif

TEST(PolarSplineTest, ConstantEval)
{
    using PolarCoord = Coord<R, Theta>;
    using CoordR = Coord<R>;
    using CoordTheta = Coord<Theta>;
    using SplineMem = host_t<DFieldMem<IdxRange<BSplines>>>;
    using Evaluator = PolarSplineEvaluator<
            Kokkos::DefaultHostExecutionSpace,
            Kokkos::HostSpace,
            BSplines,
            ddc::NullExtrapolationRule>;
    using InterpolatorRTheta = SplineInterpolator<
            Kokkos::DefaultHostExecutionSpace,
            IdxRange<BSplinesR, BSplinesTheta>,
            IdxRange<GridR, GridTheta>,
            ExtrapolationRule::Null_Null, // radial extrapolation
            ExtrapolationRule::Periodic, // poloidal extrapolation
            SplineBoundaryClosure::Greville_Greville, // radial closure condition
            SplineBoundaryClosure::Periodic>;

    CoordR constexpr r0(0.);
    CoordR constexpr rN(1.);
    CoordTheta constexpr theta0(0.);
    CoordTheta constexpr thetaN(2. * M_PI);
    std::size_t constexpr ncells = 20;

    // 1. Create BSplines
    {
        IdxStep<GridR> constexpr npoints_r(ncells + 1);
        std::vector<CoordR> breaks_r(npoints_r);
        const double dr = (rN - r0) / ncells;
        for (int i(0); i < npoints_r; ++i) {
            breaks_r[i] = CoordR(r0 + i * dr);
        }
        ddc::init_discrete_space<BSplinesR>(breaks_r);
#if defined(BSPLINES_TYPE_UNIFORM)
        ddc::init_discrete_space<BSplinesTheta>(theta0, thetaN, ncells);
#elif defined(BSPLINES_TYPE_NON_UNIFORM)
        IdxStep<GridTheta> constexpr npoints_theta(ncells + 1);
        std::vector<CoordTheta> breaks_theta(npoints_theta);
        const double dp = (thetaN - theta0) / ncells;
        for (int i(0); i < npoints_r; ++i) {
            breaks_theta[i] = CoordTheta(theta0 + i * dp);
        }
        ddc::init_discrete_space<BSplinesTheta>(breaks_theta);
#endif
    }

    ddc::init_discrete_space<GridR>(GrevillePointsR::get_sampling<GridR>());
    ddc::init_discrete_space<GridTheta>(GrevillePointsTheta::get_sampling<GridTheta>());
    IdxRange<GridR> interpolation_idx_range_r(GrevillePointsR::get_domain<GridR>());
    IdxRange<GridTheta> interpolation_idx_range_theta(GrevillePointsTheta::get_domain<GridTheta>());
    IdxRange<GridR, GridTheta>
            interpolation_idx_range(interpolation_idx_range_r, interpolation_idx_range_theta);

    InterpolatorRTheta interpolator(interpolation_idx_range);

#if defined(CIRCULAR_MAPPING)
    CircToCart const coord_changer;
#elif defined(CZARNY_MAPPING)
    CircToCart const coord_changer(0.3, 1.4);
#endif
    DiscretePoloidalCSSplineMappingBuilder<X, Y, InterpolatorRTheta>
            mapping_builder(Kokkos::DefaultHostExecutionSpace(), coord_changer, interpolator);
    DiscretePoloidalCSSplineMapping mapping = mapping_builder();
    ddc::init_discrete_space<BSplines>(mapping);

    SplineMem coef(ddc::discrete_space<BSplines>().full_domain());
    ddc::parallel_fill(get_field(coef), 1.0);

    ddc::NullExtrapolationRule extrapolation_rule;
    const Evaluator spline_evaluator(extrapolation_rule);

    std::size_t const n_test_points = 100;
    double const dr = (rN - r0) / n_test_points;
    double const dp = (thetaN - theta0) / n_test_points;

    for (std::size_t i(0); i < n_test_points; ++i) {
        for (std::size_t j(0); j < n_test_points; ++j) {
            PolarCoord const test_point(r0 + i * dr, theta0 + j * dp);
            const double val = spline_evaluator(test_point, get_const_field(coef));
            const double deriv_1
                    = spline_evaluator
                              .deriv(Idx<ddc::Deriv<R>>(1), test_point, get_const_field(coef));
            const double deriv_2
                    = spline_evaluator
                              .deriv(Idx<ddc::Deriv<Theta>>(1), test_point, get_const_field(coef));

            EXPECT_LE(fabs(val - 1.0), 1.0e-14);
            EXPECT_LE(fabs(deriv_1), 1.0e-13);
            EXPECT_LE(fabs(deriv_2), 1.0e-13);
        }
    }
}

void test_polar_spline_eval_gpu()
{
    using CoordR = Coord<R>;
    using CoordTheta = Coord<Theta>;
    using SplineMem = DFieldMem<IdxRange<BSplines>>;
    using Evaluator = PolarSplineEvaluator<
            Kokkos::DefaultExecutionSpace,
            Kokkos::DefaultExecutionSpace::memory_space,
            BSplines,
            ddc::NullExtrapolationRule>;
    using InterpolatorRTheta = SplineInterpolator<
            Kokkos::DefaultExecutionSpace,
            IdxRange<BSplinesR, BSplinesTheta>,
            IdxRange<GridR, GridTheta>,
            ExtrapolationRule::Null_Null, // radial extrapolation
            ExtrapolationRule::Periodic, // poloidal extrapolation
            SplineBoundaryClosure::Greville_Greville, // radial closure condition
            SplineBoundaryClosure::Periodic>;

    CoordR constexpr r0(0.);
    CoordR constexpr rN(1.);
    CoordTheta constexpr theta0(0.);
    CoordTheta constexpr thetaN(2. * M_PI);
    std::size_t constexpr ncells = 20;

    // 1. Create BSplines
    {
        IdxStep<GridR> constexpr npoints_r(ncells + 1);
        std::vector<CoordR> breaks_r(npoints_r);
        const double dr = (rN - r0) / ncells;
        for (int i(0); i < npoints_r; ++i) {
            breaks_r[i] = CoordR(r0 + i * dr);
        }
        ddc::init_discrete_space<BSplinesR>(breaks_r);
#if defined(BSPLINES_TYPE_UNIFORM)
        ddc::init_discrete_space<BSplinesTheta>(theta0, thetaN, ncells);
#elif defined(BSPLINES_TYPE_NON_UNIFORM)
        IdxStep<GridTheta> constexpr npoints_theta(ncells + 1);
        std::vector<CoordTheta> breaks_theta(npoints_theta);
        const double dp = (thetaN - theta0) / ncells;
        for (int i(0); i < npoints_r; ++i) {
            breaks_theta[i] = CoordTheta(theta0 + i * dp);
        }
        ddc::init_discrete_space<BSplinesTheta>(breaks_theta);
#endif
    }

    ddc::init_discrete_space<GridR>(GrevillePointsR::get_sampling<GridR>());
    ddc::init_discrete_space<GridTheta>(GrevillePointsTheta::get_sampling<GridTheta>());
    IdxRange<GridR> interpolation_idx_range_r(GrevillePointsR::get_domain<GridR>());
    IdxRange<GridTheta> interpolation_idx_range_theta(GrevillePointsTheta::get_domain<GridTheta>());
    IdxRange<GridR, GridTheta>
            interpolation_idx_range(interpolation_idx_range_r, interpolation_idx_range_theta);

    InterpolatorRTheta interpolator(interpolation_idx_range);

#if defined(CIRCULAR_MAPPING)
    CircToCart const coord_changer;
#elif defined(CZARNY_MAPPING)
    CircToCart const coord_changer(0.3, 1.4);
#endif
    DiscretePoloidalCSSplineMappingBuilder<X, Y, InterpolatorRTheta>
            mapping_builder(Kokkos::DefaultExecutionSpace(), coord_changer, interpolator);
    DiscretePoloidalCSSplineMapping mapping = mapping_builder();
    ddc::init_discrete_space<BSplines>(mapping);

    SplineMem coef(ddc::discrete_space<BSplines>().full_domain());
    ddc::parallel_fill(get_field(coef), 1.0);

    ddc::NullExtrapolationRule extrapolation_rule;
    Evaluator const spline_evaluator(extrapolation_rule);

    DFieldMem<IdxRange<GridR, GridTheta>> vals(interpolation_idx_range);
    DFieldMem<IdxRange<GridR, GridTheta>> derivs_1(interpolation_idx_range);
    DFieldMem<IdxRange<GridR, GridTheta>> derivs_2(interpolation_idx_range);

    spline_evaluator(get_field(vals), get_const_field(coef));
    spline_evaluator.deriv(Idx<ddc::Deriv<R>>(1), get_field(derivs_1), get_const_field(coef));
    spline_evaluator.deriv(Idx<ddc::Deriv<Theta>>(1), get_field(derivs_2), get_const_field(coef));

    auto vals_host = ddc::create_mirror_view_and_copy(get_field(vals));
    auto derivs_1_host = ddc::create_mirror_view_and_copy(get_field(derivs_1));
    auto derivs_2_host = ddc::create_mirror_view_and_copy(get_field(derivs_2));

    ddc::host_for_each(interpolation_idx_range, [&](Idx<GridR, GridTheta> idx) {
        EXPECT_NEAR(vals_host(idx), 1.0, 1.0e-14);
        EXPECT_NEAR(derivs_1_host(idx), 0.0, 1.0e-13);
        EXPECT_NEAR(derivs_2_host(idx), 0.0, 1.0e-13);
    });
}

TEST(PolarSplineTest, ConstantEvalGPU)
{
    test_polar_spline_eval_gpu();
}

struct GridBatch : ddc::DiscreteDimension
{
};

void test_batched_polar_spline_eval()
{
    using CoordR = Coord<R>;
    using CoordTheta = Coord<Theta>;
    using IdxRangeBatch = IdxRange<GridBatch>;
    using IdxRangeBatchedBS = IdxRange<GridBatch, BSplines>;
    using IdxRangeBatchedRTheta = IdxRange<GridBatch, GridR, GridTheta>;
    using Evaluator = PolarSplineEvaluator<
            Kokkos::DefaultExecutionSpace,
            Kokkos::DefaultExecutionSpace::memory_space,
            BSplines,
            ddc::NullExtrapolationRule>;
    using InterpolatorRTheta = SplineInterpolator<
            Kokkos::DefaultExecutionSpace,
            IdxRange<BSplinesR, BSplinesTheta>,
            IdxRange<GridR, GridTheta>,
            ExtrapolationRule::Null_Null, // radial extrapolation
            ExtrapolationRule::Periodic, // poloidal extrapolation
            SplineBoundaryClosure::Greville_Greville, // radial closure condition
            SplineBoundaryClosure::Periodic>;

    CoordR constexpr r0(0.);
    CoordR constexpr rN(1.);
    CoordTheta constexpr theta0(0.);
    CoordTheta constexpr thetaN(2. * M_PI);
    std::size_t constexpr ncells = 20;

    // 1. Create BSplines
    {
        IdxStep<GridR> constexpr npoints_r(ncells + 1);
        std::vector<CoordR> breaks_r(npoints_r);
        const double dr = (rN - r0) / ncells;
        for (int i(0); i < npoints_r; ++i) {
            breaks_r[i] = CoordR(r0 + i * dr);
        }
        ddc::init_discrete_space<BSplinesR>(breaks_r);
#if defined(BSPLINES_TYPE_UNIFORM)
        ddc::init_discrete_space<BSplinesTheta>(theta0, thetaN, ncells);
#elif defined(BSPLINES_TYPE_NON_UNIFORM)
        IdxStep<GridTheta> constexpr npoints_theta(ncells + 1);
        std::vector<CoordTheta> breaks_theta(npoints_theta);
        const double dp = (thetaN - theta0) / ncells;
        for (int i(0); i < npoints_r; ++i) {
            breaks_theta[i] = CoordTheta(theta0 + i * dp);
        }
        ddc::init_discrete_space<BSplinesTheta>(breaks_theta);
#endif
    }

    ddc::init_discrete_space<GridR>(GrevillePointsR::get_sampling<GridR>());
    ddc::init_discrete_space<GridTheta>(GrevillePointsTheta::get_sampling<GridTheta>());
    IdxRange<GridR> interpolation_idx_range_r(GrevillePointsR::get_domain<GridR>());
    IdxRange<GridTheta> interpolation_idx_range_theta(GrevillePointsTheta::get_domain<GridTheta>());
    IdxRange<GridR, GridTheta>
            interpolation_idx_range(interpolation_idx_range_r, interpolation_idx_range_theta);

    InterpolatorRTheta interpolator(interpolation_idx_range);

#if defined(CIRCULAR_MAPPING)
    CircToCart const coord_changer;
#elif defined(CZARNY_MAPPING)
    CircToCart const coord_changer(0.3, 1.4);
#endif
    DiscretePoloidalCSSplineMappingBuilder<X, Y, InterpolatorRTheta>
            mapping_builder(Kokkos::DefaultExecutionSpace(), coord_changer, interpolator);
    DiscretePoloidalCSSplineMapping mapping = mapping_builder();
    ddc::init_discrete_space<BSplines>(mapping);

    IdxRangeBatch batch_idx_range(Idx<GridBatch>(0), IdxStep<GridBatch>(3));
    IdxRangeBatchedBS
            batched_coef_idx_range(batch_idx_range, ddc::discrete_space<BSplines>().full_domain());
    IdxRangeBatchedRTheta batched_idx_range(batch_idx_range, interpolation_idx_range);

    // Fill each batch with different random coefficients
    host_t<DFieldMem<IdxRangeBatchedBS>> coef_host(batched_coef_idx_range);
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    ddc::host_for_each(batched_coef_idx_range, [&](Idx<GridBatch, BSplines> idx) {
        coef_host(idx) = dist(gen);
    });
    auto coef = ddc::
            create_mirror_view_and_copy(Kokkos::DefaultExecutionSpace(), get_field(coef_host));

    ddc::NullExtrapolationRule extrapolation_rule;
    Evaluator const spline_evaluator(extrapolation_rule);

    DFieldMem<IdxRangeBatchedRTheta> vals(batched_idx_range);
    DFieldMem<IdxRangeBatchedRTheta> derivs_r(batched_idx_range);
    spline_evaluator(get_field(vals), get_const_field(coef));
    spline_evaluator.deriv(Idx<ddc::Deriv<R>>(1), get_field(derivs_r), get_const_field(coef));

    // Evaluate each batch separately with the unbatched operators
    DFieldMem<IdxRangeBatchedRTheta> vals_ref(batched_idx_range);
    DFieldMem<IdxRangeBatchedRTheta> derivs_r_ref(batched_idx_range);
    for (Idx<GridBatch> ib : batch_idx_range) {
        spline_evaluator(get_field(vals_ref)[ib], get_const_field(coef)[ib]);
        spline_evaluator
                .deriv(Idx<ddc::Deriv<R>>(1),
                       get_field(derivs_r_ref)[ib],
                       get_const_field(coef)[ib]);
    }

    auto vals_host = ddc::create_mirror_view_and_copy(get_field(vals));
    auto derivs_r_host = ddc::create_mirror_view_and_copy(get_field(derivs_r));
    auto vals_ref_host = ddc::create_mirror_view_and_copy(get_field(vals_ref));
    auto derivs_r_ref_host = ddc::create_mirror_view_and_copy(get_field(derivs_r_ref));

    ddc::host_for_each(batched_idx_range, [&](Idx<GridBatch, GridR, GridTheta> idx) {
        EXPECT_NEAR(vals_host(idx), vals_ref_host(idx), 1e-14);
        EXPECT_NEAR(derivs_r_host(idx), derivs_r_ref_host(idx), 1e-14);
    });
}

TEST(PolarSplineTest, BatchedEval)
{
    test_batched_polar_spline_eval();
}

void test_polar_integrals()
{
    using CoordR = Coord<R>;
    using CoordTheta = Coord<Theta>;
    using SplineMem = DFieldMem<IdxRange<BSplines>>;
    using Spline = DField<IdxRange<BSplines>>;
    using InterpolatorRTheta = SplineInterpolator<
            Kokkos::DefaultExecutionSpace,
            IdxRange<BSplinesR, BSplinesTheta>,
            IdxRange<GridR, GridTheta>,
            ExtrapolationRule::Null_Null, // radial extrapolation
            ExtrapolationRule::Periodic, // poloidal extrapolation
            SplineBoundaryClosure::Greville_Greville, // radial closure condition
            SplineBoundaryClosure::Periodic>;

    CoordR constexpr r0(0.);
    CoordR constexpr rN(1.);
    CoordTheta constexpr theta0(0.);
    CoordTheta constexpr thetaN(2. * M_PI);
    std::size_t constexpr ncells = 20;

    // 1. Create BSplines
    {
        IdxStep<GridR> constexpr npoints_r(ncells + 1);
        std::vector<CoordR> breaks_r(npoints_r);
        const double dr = (rN - r0) / ncells;
        for (int i(0); i < npoints_r; ++i) {
            breaks_r[i] = CoordR(r0 + i * dr);
        }
        ddc::init_discrete_space<BSplinesR>(breaks_r);
#if defined(BSPLINES_TYPE_UNIFORM)
        ddc::init_discrete_space<BSplinesTheta>(theta0, thetaN, ncells);
#elif defined(BSPLINES_TYPE_NON_UNIFORM)
        IdxStep<GridTheta> constexpr npoints_theta(ncells + 1);
        std::vector<CoordTheta> breaks_theta(npoints_theta);
        const double dp = (thetaN - theta0) / ncells;
        for (int i(0); i < npoints_r; ++i) {
            breaks_theta[i] = CoordTheta(theta0 + i * dp);
        }
        ddc::init_discrete_space<BSplinesTheta>(breaks_theta);
#endif
    }

    ddc::init_discrete_space<GridR>(GrevillePointsR::get_sampling<GridR>());
    ddc::init_discrete_space<GridTheta>(GrevillePointsTheta::get_sampling<GridTheta>());
    IdxRange<GridR> interpolation_idx_range_r(GrevillePointsR::get_domain<GridR>());
    IdxRange<GridTheta> interpolation_idx_range_theta(GrevillePointsTheta::get_domain<GridTheta>());
    IdxRange<GridR, GridTheta>
            interpolation_idx_range(interpolation_idx_range_r, interpolation_idx_range_theta);

    InterpolatorRTheta interpolator(interpolation_idx_range);

#if defined(CIRCULAR_MAPPING)
    CircToCart const coord_changer;
#elif defined(CZARNY_MAPPING)
    CircToCart const coord_changer(0.3, 1.4);
#endif
    DiscretePoloidalCSSplineMappingBuilder<X, Y, InterpolatorRTheta>
            mapping_builder(Kokkos::DefaultExecutionSpace(), coord_changer, interpolator);
    DiscretePoloidalCSSplineMapping mapping = mapping_builder();
    ddc::init_discrete_space<BSplines>(mapping);

    SplineMem bspline_integrals_alloc(ddc::discrete_space<BSplines>().full_domain());
    Spline bspline_integrals(bspline_integrals_alloc);
    PolarSplines::integrals(Kokkos::DefaultExecutionSpace(), bspline_integrals);
    double area = ddc::parallel_transform_reduce(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(bspline_integrals),
            0.0,
            ddc::reducer::sum<double>(),
            KOKKOS_LAMBDA(Idx<BSplines> idx) { return bspline_integrals(idx); });

    EXPECT_NEAR(area, 2 * M_PI, 1e-10);
}

TEST(PolarSplineTest, Integrals)
{
    test_polar_integrals();
}

} // namespace

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    ::Kokkos::ScopeGuard kokkos_scope(argc, argv);
    ::ddc::ScopeGuard ddc_scope(argc, argv);
    return RUN_ALL_TESTS();
}
