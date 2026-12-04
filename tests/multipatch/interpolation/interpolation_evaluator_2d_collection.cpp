// SPDX-License-Identifier: MIT
#include <array>

#include <ddc/ddc.hpp>
#include <ddc/kernels/splines.hpp>

#include <gtest/gtest.h>

#include "2patches_2d_onion_shape_non_uniform.hpp"
#include "constant_extrapolation_rules_onion.hpp"
#include "i_interpolation_builder.hpp"
#include "i_interpolation_evaluator.hpp"
#include "interpolation_builder_2d_collection.hpp"
#include "interpolation_evaluator_2d_collection.hpp"
#include "l_norm_tools.hpp"
#include "lagrange_basis_non_uniform.hpp"
#include "lagrange_evaluator.hpp"
#include "mesh_builder.hpp"
#include "multipatch_field.hpp"
#include "multipatch_field_mem.hpp"
#include "multipatch_lagrange_interpolation.hpp"
#include "multipatch_spline_interpolation.hpp"
#include "multipatch_type.hpp"
#include "nd_identity_interpolation_builder.hpp"
#include "nd_lagrange_evaluator.hpp"
#include "null_extrapolation_rules.hpp"
#include "onion_patch_locator.hpp"
#include "physical_geometry.hpp"
#include "spline_testing_tools.hpp"
#include "types.hpp"

template <class Patch>
struct LagBasisR : NonUniformLagrangeBasis<typename Patch::Dim1, 3>
{
};
template <class Patch>
struct LagBasisTheta : NonUniformLagrangeBasis<typename Patch::Dim2, 3>
{
};

/**
 * @brief A plain discrete dimension used to define a batch of interpolation coefficients
 * in the batched tests below.
 */
struct GridBatch : ddc::DiscreteDimension
{
};

template <class Patch>
using IdxRangeBatchedOnPatch = IdxRange<GridBatch, typename Patch::Grid1, typename Patch::Grid2>;

using MultipatchIdxRangeBatched = MultipatchType<IdxRangeBatchedOnPatch, Patch1, Patch2>;

/// @brief The type of the index range of batched spline coefficients on a patch.
template <class Patch>
using IdxRangeBatchedSplineCoeffOnPatch
        = IdxRange<GridBatch, typename Patch::BSplines1, typename Patch::BSplines2>;

using MultipatchIdxRangeBatchedBS
        = MultipatchType<IdxRangeBatchedSplineCoeffOnPatch, Patch1, Patch2>;

/// @brief The type of a batched field of spline coefficients on a patch.
template <class Patch>
using BatchedSplineCoeffOnPatch = DField<IdxRangeBatchedSplineCoeffOnPatch<Patch>>;

/// @brief The type of a batched field of constant spline coefficients on a patch.
template <class Patch>
using BatchedConstSplineCoeffOnPatch = DConstField<IdxRangeBatchedSplineCoeffOnPatch<Patch>>;

/// @brief The type of the index range on which a batched field with derivatives is defined on
/// a patch: the batch dimension, the derivative dimension associated with each dimension of
/// the mesh and the 2D mesh.
template <class Patch>
using IdxRangeBatchedDerivOnPatch = IdxRange<
        GridBatch,
        ddc::Deriv<typename Patch::Dim1>,
        typename Patch::Grid1,
        ddc::Deriv<typename Patch::Dim2>,
        typename Patch::Grid2>;

using MultipatchIdxRangeBatchedDeriv = MultipatchType<IdxRangeBatchedDerivOnPatch, Patch1, Patch2>;

/// @brief The type of a batched field with derivatives on a patch.
template <class Patch>
using BatchedDerivFieldOnPatch = DerivField<double, IdxRangeBatchedDerivOnPatch<Patch>>;


namespace {
template <typename ExecSpace>
using MultipatchSplineRThetaInterpolation = MultipatchSplineInterpolator2D<
        PatchLocator<ExecSpace>,
        ConstantExtrapolationRuleOnion<PatchLocator<ExecSpace>>,
        SplineBoundaryClosure::Greville_Greville,
        SplineBoundaryClosure::Periodic>;

template <typename ExecSpace>
using MultipatchSplineRThetaEvaluator =
        typename MultipatchSplineRThetaInterpolation<ExecSpace>::EvaluatorType;

/// @brief A collection of the spline builders of each patch.
using SplineRThetaBuilderCollection = InterpolationBuilder2DCollection<
        ddc::TypeSeq<Patch1, Patch2>,
        ddc::TypeSeq<
                SplineRThetaBuilder_host<1, DeviceExecSpace>,
                SplineRThetaBuilder_host<2, DeviceExecSpace>>>;

class InterpolationEvaluator2DCollectionTest : public MultipatchSplineOnionShapeTest
{
protected:
    // Index ranges
    Patch1::IdxRange1 const idx_range_r1;
    Patch1::IdxRange2 const idx_range_theta1;

    Patch2::IdxRange1 const idx_range_r2;
    Patch2::IdxRange2 const idx_range_theta2;

    Patch1::IdxRange1 const idx_range_eval_r1;
    Patch1::IdxRange12 const idx_range_eval_rtheta1;

    Patch2::IdxRange1 const idx_range_eval_r2;
    Patch2::IdxRange12 const idx_range_eval_rtheta2;

    // Single extrapolation rules
    ddc::ConstantExtrapolationRule<R> const bc_r_min_1;
    ddc::ConstantExtrapolationRule<R> const bc_r_max_1;
    ddc::ConstantExtrapolationRule<R> const bc_r_min_2;
    ddc::ConstantExtrapolationRule<R> const bc_r_max_2;
    ddc::PeriodicExtrapolationRule<Theta> const bc_theta;

    // Reference evaluators on single patch. They use constant extrapolation so they match
    // the ConstantExtrapolationRuleOnion outside of the global domain.
    SplineRThetaEvaluator<1, DeviceExecSpace> const evaluator_1;
    SplineRThetaEvaluator<2, DeviceExecSpace> const evaluator_2;

    SplineRThetaEvaluator<1, HostExecSpace> const evaluator_1_host;
    SplineRThetaEvaluator<2, HostExecSpace> const evaluator_2_host;

    // Spline representations
    DField<IdxRange<BSplinesR<1>, BSplinesTheta<1>>> const function_1_coef;
    DField<IdxRange<BSplinesR<2>, BSplinesTheta<2>>> const function_2_coef;

    LogicalToPhysicalMapping const to_physical_mapping;
    PhysicalToLogicalMapping const to_logical_mapping;

    // Interpolations on every patch on device and host
    MultipatchSplineRThetaInterpolation<DeviceExecSpace> const interpolation;
    MultipatchSplineRThetaInterpolation<HostExecSpace> const interpolation_host;

    // Evaluators on every patch
    MultipatchSplineRThetaEvaluator<DeviceExecSpace> const& evaluators;
    MultipatchSplineRThetaEvaluator<HostExecSpace> const& evaluators_host;

public:
    InterpolationEvaluator2DCollectionTest()
        // Idx ranges
        : idx_range_r1(SplineInterpPointsR<1>::get_domain<GridR<1>>())
        , idx_range_theta1(SplineInterpPointsTheta<1>::get_domain<GridTheta<1>>())
        , idx_range_r2(SplineInterpPointsR<2>::get_domain<GridR<2>>())
        , idx_range_theta2(SplineInterpPointsTheta<2>::get_domain<GridTheta<2>>())
        , idx_range_eval_r1(idx_range_r1.remove_last(Patch1::IdxStep1(1)))
        , idx_range_eval_rtheta1(
                  idx_range_eval_r1,
                  idx_range_theta1.remove_last(Patch1::IdxStep2(1)))
        , idx_range_eval_r2(idx_range_r2.remove_last(Patch2::IdxStep1(1)))
        , idx_range_eval_rtheta2(
                  idx_range_eval_r2,
                  idx_range_theta2.remove_last(Patch2::IdxStep2(1)))
        , bc_r_min_1(ddc::coordinate(idx_range_r1.front()))
        , bc_r_max_1(ddc::coordinate(idx_range_r1.back()))
        , bc_r_min_2(ddc::coordinate(idx_range_r2.front()))
        , bc_r_max_2(ddc::coordinate(idx_range_r2.back()))
        , bc_theta()
        // Local spline evaluators on device and host
        , evaluator_1(bc_r_min_1, bc_r_max_1, bc_theta, bc_theta)
        , evaluator_2(bc_r_min_2, bc_r_max_2, bc_theta, bc_theta)
        , evaluator_1_host(bc_r_min_1, bc_r_max_1, bc_theta, bc_theta)
        , evaluator_2_host(bc_r_min_2, bc_r_max_2, bc_theta, bc_theta)
        // Local splines on device and host
        , function_1_coef(get_field(function_1_coef_alloc))
        , function_2_coef(get_field(function_2_coef_alloc))
        , to_physical_mapping()
        , to_logical_mapping()
        , interpolation(
                  all_idx_ranges,
                  PatchLocator<
                          DeviceExecSpace>(all_idx_ranges, to_physical_mapping, to_logical_mapping),
                  ConstantExtrapolationRuleOnion<PatchLocator<DeviceExecSpace>>(r1_min, r2_max))
        , interpolation_host(
                  all_idx_ranges,
                  PatchLocator<
                          HostExecSpace>(all_idx_ranges, to_physical_mapping, to_logical_mapping),
                  ConstantExtrapolationRuleOnion<PatchLocator<HostExecSpace>>(r1_min, r2_max))
        , evaluators(interpolation.get_evaluator())
        , evaluators_host(interpolation_host.get_evaluator())
    {
    }
};

template <class GridR, class GridTheta>
void set_eval_points_2D(
        Field<Coord<typename GridR::continuous_dimension_type,
                    typename GridTheta::continuous_dimension_type>,
              IdxRange<GridR, GridTheta>> eval_points)
{
    using CoordRTheta
            = Coord<typename GridR::continuous_dimension_type,
                    typename GridTheta::continuous_dimension_type>;
    using CoordR = Coord<typename GridR::continuous_dimension_type>;
    using CoordTheta = Coord<typename GridTheta::continuous_dimension_type>;

    IdxRange<GridR, GridTheta> const idx_range_eval = get_idx_range(eval_points);
    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            idx_range_eval,
            KOKKOS_LAMBDA(Idx<GridR, GridTheta> const idx) {
                CoordRTheta const coord = ddc::coordinate(idx);
                CoordR const delta_r = distance_at_right(Idx<GridR>(idx));
                CoordTheta const delta_theta = distance_at_right(Idx<GridTheta>(idx));
                eval_points(idx) = coord + CoordRTheta(delta_r / 2., delta_theta / 2.);
            });
}

/// Initialise f(r, theta) = r^power sin(theta) on the interpolation grid of a patch.
template <class Patch>
void initialise_function(DField<typename Patch::IdxRange12> values, int const power)
{
    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(values),
            KOKKOS_LAMBDA(typename Patch::Idx12 const idx) {
                double const r = ddc::coordinate(typename Patch::Idx1(idx));
                double const theta = ddc::coordinate(typename Patch::Idx2(idx));
                values(idx) = Kokkos::pow(r, power) * Kokkos::sin(theta);
            });
}

// Checking functions ----------------------------------------------------------------------------
// One function per method of InterpolationEvaluator2DCollection tested.
// Test operator() ...............................................................................
void test_operator_assignment(
        MultipatchSplineRThetaEvaluator<DeviceExecSpace> const& evaluators,
        SplineRThetaEvaluator<1, DeviceExecSpace> const& single_evaluator_1,
        SplineRThetaEvaluator<2, DeviceExecSpace> const& single_evaluator_2,
        Kokkos::View<Coord<R, Theta>*, Kokkos::DefaultExecutionSpace::memory_space> const&
                eval_coords,
        MultipatchDConstField<MultipatchIdxRangeBS> const& splines,
        DConstField<Patch1::IdxRangeBS12> const& spline_patch_1,
        DConstField<Patch2::IdxRangeBS12> const& spline_patch_2)
{
    double max_error = 0;
    Kokkos::parallel_reduce(
            eval_coords.extent(0),
            KOKKOS_LAMBDA(int i, double& err) {
                double const eval_function = evaluators(eval_coords(i), splines);
                double expected_function;
                if (Coord<R>(eval_coords(i)) < ddc::discrete_space<BSplinesR<1>>().rmax()) {
                    expected_function = single_evaluator_1(eval_coords(i), spline_patch_1);
                } else {
                    expected_function = single_evaluator_2(eval_coords(i), spline_patch_2);
                }
                err = Kokkos::max(Kokkos::abs(eval_function - expected_function), err);
                err = 0;
            },
            Kokkos::Max<double>(max_error));
    EXPECT_LE(max_error, 1e-12);
}

// Test deriv() on device and on host ............................................................
template <class... DerivDims, class Evaluator, class IdxRangeBS, class MemorySpace>
KOKKOS_FUNCTION double call_correct_operator(
        Idx<DerivDims...> const& deriv_order,
        Evaluator const& evaluator,
        Coord<R, Theta> const& eval_coord,
        DConstField<IdxRangeBS, MemorySpace> const& spline)
{
    static_assert(
            (ddc::in_tags_v<DerivDims, ddc::TypeSeq<ddc::Deriv<R>, ddc::Deriv<Theta>>> && ...),
            "Please provide a deriv_order indexed on the derivative dimensions of the patches "
            "(same dimensions for all the patches).");
    using IdxDeriv = Idx<DerivDims...>;
    const Idx<ddc::Deriv<R>> dr_order0(0);
    const Idx<ddc::Deriv<Theta>> dtheta_order0(0);
    if constexpr (std::is_same_v<IdxDeriv, Idx<ddc::Deriv<R>, ddc::Deriv<Theta>>>) {
        Idx<ddc::Deriv<R>> dr_order(deriv_order);
        Idx<ddc::Deriv<Theta>> dtheta_order(deriv_order);
        if ((dr_order == dr_order0) && (dtheta_order == dtheta_order0)) {
            return evaluator(eval_coord, spline);
        } else if (dr_order == dr_order0) {
            return evaluator.deriv(dtheta_order, eval_coord, spline);
        } else if (dtheta_order == dtheta_order0) {
            return evaluator.deriv(dr_order, eval_coord, spline);
        } else {
            return evaluator.deriv(deriv_order, eval_coord, spline);
        }
    } else if constexpr (std::is_same_v<IdxDeriv, Idx<ddc::Deriv<R>>>) {
        if (deriv_order == dr_order0) {
            return evaluator(eval_coord, spline);
        } else {
            return evaluator.deriv(deriv_order, eval_coord, spline);
        }
    } else {
        static_assert(std::is_same_v<IdxDeriv, Idx<ddc::Deriv<Theta>>>);
        if (deriv_order == dtheta_order0) {
            return evaluator(eval_coord, spline);
        } else {
            return evaluator.deriv(deriv_order, eval_coord, spline);
        }
    }
}

template <class IdxDeriv, class ExecSpace>
void test_deriv_at_order(
        IdxDeriv const& deriv_order,
        MultipatchSplineRThetaEvaluator<ExecSpace> const& evaluators,
        SplineRThetaEvaluator<1, ExecSpace> const& single_evaluator_1,
        SplineRThetaEvaluator<2, ExecSpace> const& single_evaluator_2,
        Kokkos::View<Coord<R, Theta>*, typename ExecSpace::memory_space> const& eval_coords,
        MultipatchDConstField<MultipatchIdxRangeBS, typename ExecSpace::memory_space> const&
                splines,
        DConstField<Patch1::IdxRangeBS12, typename ExecSpace::memory_space> spline_patch_1,
        DConstField<Patch2::IdxRangeBS12, typename ExecSpace::memory_space> spline_patch_2,
        double const TOL)
{
    double max_error = 0;
    Kokkos::parallel_reduce(
            Kokkos::RangePolicy<ExecSpace>(0, eval_coords.extent(0)),
            KOKKOS_LAMBDA(int i, double& err) {
                double const eval_function = evaluators.deriv(deriv_order, eval_coords(i), splines);
                double expected_function;
                if (Coord<R>(eval_coords(i)) < ddc::discrete_space<BSplinesR<1>>().rmax()) {
                    expected_function = call_correct_operator(
                            deriv_order,
                            single_evaluator_1,
                            eval_coords(i),
                            spline_patch_1);
                } else {
                    expected_function = call_correct_operator(
                            deriv_order,
                            single_evaluator_2,
                            eval_coords(i),
                            spline_patch_2);
                }
                err = Kokkos::max(Kokkos::abs(eval_function - expected_function), err);
            },
            Kokkos::Max<double>(max_error));
    EXPECT_LE(max_error, TOL);
};

template <class ExecSpace>
void test_deriv(
        MultipatchSplineRThetaEvaluator<ExecSpace> const& evaluators,
        SplineRThetaEvaluator<1, ExecSpace> const& single_evaluator_1,
        SplineRThetaEvaluator<2, ExecSpace> const& single_evaluator_2,
        Kokkos::View<Coord<R, Theta>*, typename ExecSpace::memory_space> const& eval_coords,
        MultipatchDConstField<MultipatchIdxRangeBS, typename ExecSpace::memory_space> const&
                splines,
        DConstField<Patch1::IdxRangeBS12, typename ExecSpace::memory_space> const& spline_patch_1,
        DConstField<Patch2::IdxRangeBS12, typename ExecSpace::memory_space> const& spline_patch_2)
{
    // Test deriv on dimension R.
    for (int i_dr(0); i_dr <= 3; i_dr++) {
        Idx<ddc::Deriv<R>> deriv_order(i_dr);
        test_deriv_at_order(
                deriv_order,
                evaluators,
                single_evaluator_1,
                single_evaluator_2,
                eval_coords,
                splines,
                spline_patch_1,
                spline_patch_2,
                1e-11);
    }
    // Test deriv on dimension Theta.
    for (int i_dtheta(0); i_dtheta <= 3; i_dtheta++) {
        Idx<ddc::Deriv<Theta>> deriv_order(i_dtheta);
        test_deriv_at_order(
                deriv_order,
                evaluators,
                single_evaluator_1,
                single_evaluator_2,
                eval_coords,
                splines,
                spline_patch_1,
                spline_patch_2,
                1e-11);
    }
    // Test deriv on dimensions (R, Theta).
    for (int i_dr(0); i_dr <= 3; i_dr++) {
        for (int i_dtheta(0); i_dtheta <= 3; i_dtheta++) {
            Idx<ddc::Deriv<R>, ddc::Deriv<Theta>> deriv_order(i_dr, i_dtheta);
            test_deriv_at_order(
                    deriv_order,
                    evaluators,
                    single_evaluator_1,
                    single_evaluator_2,
                    eval_coords,
                    splines,
                    spline_patch_1,
                    spline_patch_2,
                    5e-10);
        }
    }
};

template <class IdxRangeType>
void check_near(
        DConstField<IdxRangeType, Kokkos::HostSpace> expected_host,
        DConstField<IdxRangeType, Kokkos::HostSpace> eval_host,
        double const TOL)
{
    using IdxType = typename IdxRangeType::discrete_element_type;
    ddc::host_for_each(get_idx_range(expected_host), [&](IdxType const idx) {
        EXPECT_NEAR(expected_host(idx), eval_host(idx), TOL);
    });
};

template <typename PatchP, typename GridDeriv>
void check_deriv_match(
        Idx<ddc::Deriv<typename GridDeriv::continuous_dimension_type>> deriv_order,
        typename PatchP::IdxRange12 const& idx_range_eval_rtheta,
        DerivFieldOnPatch<PatchP> eval_function_and_derivs,
        SplineRThetaEvaluator<
                ddc::type_seq_rank_v<PatchP, ddc::TypeSeq<Patch1, Patch2>> + 1,
                DeviceExecSpace> const& evaluator,
        DConstField<typename PatchP::IdxRangeBS12> spline)
{
    using GridEdge = std::conditional_t<
            std::is_same_v<GridDeriv, typename PatchP::Grid1>,
            typename PatchP::Grid2,
            typename PatchP::Grid1>;

    IdxRange<GridDeriv> idx_range_eval_1d(idx_range_eval_rtheta);
    IdxRange<GridEdge> idx_range_eval_edge(idx_range_eval_rtheta);

    for (Idx<GridDeriv> idx_1d :
         std::vector<Idx<GridDeriv>> {idx_range_eval_1d.front(), idx_range_eval_1d.back()}) {
        IdxRange<GridDeriv> const idx_range_1d(idx_1d, IdxStep<GridDeriv>(1));
        typename PatchP::IdxRange12 idx_range_deriv(idx_range_1d, idx_range_eval_edge);

        // Evaluation points on the edge.
        FieldMem<typename PatchP::Coord12, typename PatchP::IdxRange12> eval_points_deriv_alloc(
                idx_range_deriv);
        Field<typename PatchP::Coord12, typename PatchP::IdxRange12> eval_points_deriv(
                eval_points_deriv_alloc);

        set_eval_points_2D<typename PatchP::Grid1, typename PatchP::Grid2>(eval_points_deriv);

        // Expected functions.
        DFieldMem<typename PatchP::IdxRange12> expected_deriv_alloc(idx_range_deriv);
        DField<typename PatchP::IdxRange12> expected_deriv(expected_deriv_alloc);

        if (deriv_order == Idx<ddc::Deriv<typename GridDeriv::continuous_dimension_type>>(0)) {
            evaluator(expected_deriv, get_const_field(eval_points_deriv), spline);
        } else {
            evaluator
                    .deriv(deriv_order, expected_deriv, get_const_field(eval_points_deriv), spline);
        }

        // Compare the evaluated derivatives with the expected derivatives.
        // --- define DField for ddc::create_mirror_and_copy().
        DFieldMem<typename PatchP::IdxRange12> eval_deriv_alloc(idx_range_deriv);
        DField<typename PatchP::IdxRange12> eval_deriv(eval_deriv_alloc);

        ddc::parallel_for_each(
                Kokkos::DefaultExecutionSpace(),
                get_idx_range(eval_deriv),
                KOKKOS_LAMBDA(typename PatchP::Idx12 const idx) {
                    eval_deriv(idx) = eval_function_and_derivs(deriv_order, idx);
                });

        // --- put the functions on host
        auto const expected_deriv_host = ddc::create_mirror_and_copy(expected_deriv);
        auto const eval_deriv_host = ddc::create_mirror_and_copy(eval_deriv);

        // --- check errors.
        check_near(get_field(expected_deriv_host), get_field(eval_deriv_host), 1e-11);
    }
};

template <typename PatchP>
void check_cross_deriv_match(
        Idx<ddc::Deriv<typename PatchP::Dim1>, ddc::Deriv<typename PatchP::Dim2>> deriv_order,
        typename PatchP::IdxRange12 const& idx_range_eval_rtheta,
        DerivFieldOnPatch<PatchP> eval_function_and_derivs,
        SplineRThetaEvaluator<
                ddc::type_seq_rank_v<PatchP, ddc::TypeSeq<Patch1, Patch2>> + 1,
                DeviceExecSpace> const& evaluator,
        DConstField<typename PatchP::IdxRangeBS12> spline)
{
    typename PatchP::IdxRange1 idx_range_eval_1(idx_range_eval_rtheta);
    typename PatchP::IdxRange2 idx_range_eval_2(idx_range_eval_rtheta);

    for (typename PatchP::Idx1 idx_1 :
         std::vector<typename PatchP::Idx1> {idx_range_eval_1.front(), idx_range_eval_1.back()}) {
        for (typename PatchP::Idx2 idx_2 : std::vector<
                     typename PatchP::Idx2> {idx_range_eval_2.front(), idx_range_eval_2.back()}) {
            typename PatchP::IdxRange1 const idx_range_1(idx_1, typename PatchP::IdxStep1(1));
            typename PatchP::IdxRange2 const idx_range_2(idx_2, typename PatchP::IdxStep2(1));
            typename PatchP::IdxRange12 idx_range_deriv(idx_range_1, idx_range_2);

            // Evaluation points on the edge.
            FieldMem<typename PatchP::Coord12, typename PatchP::IdxRange12>
                    eval_points_cross_deriv_alloc(idx_range_deriv);
            Field<typename PatchP::Coord12, typename PatchP::IdxRange12> eval_points_cross_deriv(
                    eval_points_cross_deriv_alloc);

            set_eval_points_2D<typename PatchP::Grid1, typename PatchP::Grid2>(
                    eval_points_cross_deriv);

            // Expected functions.
            DFieldMem<typename PatchP::IdxRange12> expected_cross_deriv_alloc(idx_range_deriv);
            DField<typename PatchP::IdxRange12> expected_cross_deriv(expected_cross_deriv_alloc);

            evaluator
                    .deriv(deriv_order,
                           expected_cross_deriv,
                           get_const_field(eval_points_cross_deriv),
                           spline);

            // Compare the evaluated derivatives with the expected derivatives.
            // --- define DField for ddc::create_mirror_and_copy().
            DFieldMem<typename PatchP::IdxRange12> eval_cross_deriv_alloc(idx_range_deriv);
            DField<typename PatchP::IdxRange12> eval_cross_deriv(eval_cross_deriv_alloc);

            ddc::parallel_for_each(
                    Kokkos::DefaultExecutionSpace(),
                    get_idx_range(eval_cross_deriv),
                    KOKKOS_LAMBDA(typename PatchP::Idx12 const idx) {
                        eval_cross_deriv(idx) = eval_function_and_derivs(deriv_order, idx);
                    });

            // --- put the functions on host
            auto const expected_cross_deriv_host
                    = ddc::create_mirror_and_copy(expected_cross_deriv);
            auto const eval_cross_deriv_host = ddc::create_mirror_and_copy(eval_cross_deriv);

            // --- check errors.
            check_near(
                    get_field(expected_cross_deriv_host),
                    get_field(eval_cross_deriv_host),
                    1e-10);
        }
    }
};

// Batched evaluation helpers ------------------------------------------------------------------

/**
 * @brief Fill a field defined on a batched 2D mesh with
 * @f$ (b+1) r^{\mathrm{Power}} \sin(\theta) @f$ @f$ (b @f$ being the batch index@f$) @f$.
 *
 * This corresponds to the functions interpolated on the patches in the tests below
 * (@f$ r^{\mathrm{Power}}\sin(\theta) @f$, with Power=1 on Patch1 and Power=2 on Patch2),
 * each batch slice being scaled by its batch index + 1.
 *
 * @tparam Grid1 The grid of the first dimension of the mesh.
 * @tparam Grid2 The grid of the second dimension of the mesh.
 * @param[inout] batched_values The field of values to fill.
 * @param[in] power The power of r in the interpolated function.
 */
template <class Grid1, class Grid2>
void set_batched_function_values(
        DField<IdxRange<GridBatch, Grid1, Grid2>> batched_values,
        int power)
{
    IdxRange<GridBatch, Grid1, Grid2> const idx_range = get_idx_range(batched_values);
    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            idx_range,
            KOKKOS_LAMBDA(Idx<GridBatch, Grid1, Grid2> const idx) {
                double const r = ddc::coordinate(Idx<Grid1>(idx));
                double const theta = ddc::coordinate(Idx<Grid2>(idx));
                double const batch_factor
                        = (Idx<GridBatch>(idx) - get_idx_range<GridBatch>(batched_values).front())
                          + 1;
                batched_values(idx) = batch_factor * Kokkos::pow(r, power) * Kokkos::sin(theta);
            });
}

/**
 * @brief Fill a batched field of spline coefficients so that each batch slice is the given
 * spline coefficients scaled by its batch index + 1 (the spline representation is linear in
 * the coefficients).
 *
 * @tparam Patch The patch on which the spline coefficients are defined.
 * @param[inout] batched_coeffs The batched field of spline coefficients to fill.
 * @param[in] coeffs The spline coefficients scaled into each batch slice.
 */
template <class Patch>
void fill_batched_spline_coeffs(
        BatchedSplineCoeffOnPatch<Patch> batched_coeffs,
        DConstField<typename Patch::IdxRangeBS12> coeffs)
{
    using IdxBatchedCoeffs = Idx<GridBatch, typename Patch::BSplines1, typename Patch::BSplines2>;
    using IdxCoeffs = Idx<typename Patch::BSplines1, typename Patch::BSplines2>;
    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(batched_coeffs),
            KOKKOS_LAMBDA(IdxBatchedCoeffs const idx) {
                double const batch_factor
                        = (Idx<GridBatch>(idx) - get_idx_range<GridBatch>(batched_coeffs).front())
                          + 1;
                batched_coeffs(idx) = batch_factor * coeffs(IdxCoeffs(idx));
            });
}

// Non-spline (Lagrange) evaluators ------------------------------------------------------------
template <class Patch>
using LagrangeEvaluatorR = LagrangeEvaluator<
        DeviceExecSpace,
        typename DeviceExecSpace::memory_space,
        double,
        LagBasisR<Patch>,
        typename Patch::Grid1,
        ddc::NullExtrapolationRule,
        ddc::NullExtrapolationRule>;

template <class Patch>
using LagrangeEvaluatorTheta = LagrangeEvaluator<
        DeviceExecSpace,
        typename DeviceExecSpace::memory_space,
        double,
        LagBasisTheta<Patch>,
        typename Patch::Grid2,
        ddc::PeriodicExtrapolationRule<typename Patch::Dim2>,
        ddc::PeriodicExtrapolationRule<typename Patch::Dim2>>;

template <class Patch>
using LagrangeEvaluatorRTheta
        = NDLagrangeEvaluator<LagrangeEvaluatorR<Patch>, LagrangeEvaluatorTheta<Patch>>;

template <class Patch>
using LagrangeBuilderRTheta = NDIdentityInterpolationBuilder<
        DeviceExecSpace,
        typename DeviceExecSpace::memory_space,
        double,
        typename Patch::IdxRange12,
        IdxRange<LagBasisR<Patch>, LagBasisTheta<Patch>>>;

/// @brief A collection of the Lagrange builders of each patch.
using LagrangeBuilderCollection = InterpolationBuilder2DCollection<
        ddc::TypeSeq<Patch1, Patch2>,
        ddc::TypeSeq<LagrangeBuilderRTheta<Patch1>, LagrangeBuilderRTheta<Patch2>>>;

template <class Patch>
using IdxRangeLagrangeCoeff =
        typename InterpolationEvaluatorTraits<LagrangeEvaluatorRTheta<Patch>>::coeff_idx_range_type;

using MultipatchIdxRangeL = MultipatchType<IdxRangeLagrangeCoeff, Patch1, Patch2>;

/// @brief The type of the index range of batched Lagrange coefficients on a patch. The
/// coefficient grids (the knots of the Lagrange bases) depend on the uniformity of the
/// bases, so the batched coefficient index range is obtained from the traits of the evaluator.
template <class Patch>
using IdxRangeBatchedLagCoeffOnPatch =
        typename InterpolationEvaluatorTraits<LagrangeEvaluatorRTheta<Patch>>::
                template batched_coeff_idx_range_type<IdxRangeBatchedOnPatch<Patch>>;

using MultipatchIdxRangeBatchedL = MultipatchType<IdxRangeBatchedLagCoeffOnPatch, Patch1, Patch2>;

using MultipatchLagrangeInterpolation = MultipatchLagrangeInterpolator2D<
        PatchLocator<DeviceExecSpace>,
        NullExtrapolationRule,
        LagBasisR,
        LagBasisTheta>;

using LagrangeEvaluatorCollection = MultipatchLagrangeInterpolation::EvaluatorType;

/**
 * Initialise the (non-uniform) grids of a patch with uniformly spaced points and the
 * Lagrange bases defined on these grids. The second dimension is periodic on [0, 2pi].
 * @return The index range of the interpolation points (without the last periodic point).
 */
template <class Patch>
typename Patch::IdxRange12 init_lagrange_patch(
        typename Patch::Coord1 r_min,
        typename Patch::Coord1 r_max,
        std::size_t r_ncells,
        std::size_t theta_ncells)
{
    using Grid1 = typename Patch::Grid1;
    using Grid2 = typename Patch::Grid2;
    typename Patch::Coord2 const theta_min(0.0);
    typename Patch::Coord2 const theta_max(2 * M_PI);
    ddc::init_discrete_space<Grid1>(
            build_uniform_break_points(r_min, r_max, IdxStep<Grid1>(r_ncells)));
    ddc::init_discrete_space<Grid2>(
            build_uniform_break_points(theta_min, theta_max, IdxStep<Grid2>(theta_ncells)));
    IdxRange<Grid1> idx_range1(Idx<Grid1>(0), IdxStep<Grid1>(r_ncells + 1));
    IdxRange<Grid2> idx_range2(Idx<Grid2>(0), IdxStep<Grid2>(theta_ncells + 1));
    ddc::init_discrete_space<LagBasisR<Patch>>(idx_range1);
    ddc::init_discrete_space<LagBasisTheta<Patch>>(idx_range2);
    // The last point in the periodic dimension is the same as the first point.
    return typename Patch::IdxRange12(idx_range1, idx_range2.remove_last(IdxStep<Grid2>(1)));
}

/**
 * Build the Lagrange coefficients of the function f(r, theta) = r^power sin(theta)
 * on the given patch.
 */
template <class Patch>
DFieldMem<IdxRangeLagrangeCoeff<Patch>> build_lagrange_coeffs(
        typename Patch::IdxRange12 const& idx_range,
        int const power)
{
    DFieldMem<typename Patch::IdxRange12> values_alloc(idx_range);
    DField<typename Patch::IdxRange12> values = get_field(values_alloc);
    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            idx_range,
            KOKKOS_LAMBDA(typename Patch::Idx12 const idx) {
                typename Patch::Idx1 const idx_r(idx);
                typename Patch::Idx2 const idx_theta(idx);
                double const r = ddc::coordinate(idx_r);
                double const theta = ddc::coordinate(idx_theta);
                values(idx) = Kokkos::pow(r, power) * Kokkos::sin(theta);
            });

    LagrangeBuilderRTheta<Patch> const builder;
    static_assert(std::is_same_v<
                  typename InterpolationBuilderTraits<LagrangeBuilderRTheta<Patch>>::
                          template batched_basis_idx_range_type<typename Patch::IdxRange12>,
                  IdxRangeLagrangeCoeff<Patch>>);
    DFieldMem<IdxRangeLagrangeCoeff<Patch>> coeffs_alloc(
            batched_basis_idx_range(builder, idx_range));
    builder(get_field(coeffs_alloc), get_const_field(values_alloc));
    return coeffs_alloc;
}

/// Create the Lagrange evaluator of a patch.
template <class Patch>
LagrangeEvaluatorRTheta<Patch> make_lagrange_evaluator()
{
    ddc::NullExtrapolationRule const null_extrap;
    ddc::PeriodicExtrapolationRule<typename Patch::Dim2> const periodic_extrap;
    LagrangeEvaluatorR<Patch> const evaluator_r(null_extrap, null_extrap);
    LagrangeEvaluatorTheta<Patch> const evaluator_theta(periodic_extrap, periodic_extrap);
    return LagrangeEvaluatorRTheta<Patch>(evaluator_r, evaluator_theta);
}

/**
 * Check a collection evaluated on batched domains against the evaluator of each patch.
 *
 * The values and the interpolation coefficients carry a batch dimension, the coordinates
 * being shared by all the batch points. Each batch slice of the evaluated values is compared
 * with the evaluation of the corresponding batch slice of the coefficients with the evaluator
 * of the patch where the coordinates are stored.
 *
 * @tparam EvaluatorCollection The type of the InterpolationEvaluator2DCollection.
 * @tparam Evaluator1 The type of the evaluator of the Patch1.
 * @tparam Evaluator2 The type of the evaluator of the Patch2.
 * @tparam MultipatchBatchedCoeffs The type of the MultipatchField of batched coefficients.
 * @tparam DerivDims Derivative dimension types. Empty for the evaluation of the values.
 * @param[in] deriv_order Order (k,l) of the derivatives (unused if empty).
 * @param[in] evaluators The InterpolationEvaluator2DCollection to test.
 * @param[in] evaluator_1 The evaluator of the Patch1.
 * @param[in] evaluator_2 The evaluator of the Patch2.
 * @param[in] batch_idx_range The index range of the batch points.
 * @param[in] eval_points MultipatchField of the coordinates where the interpolations
 *          are evaluated (defined on the 2D mesh of each patch).
 * @param[in] batched_coeffs MultipatchField of the batched interpolation coefficients.
 * @param[in] TOL The tolerance on each element.
 */
template <
        class EvaluatorCollection,
        class Evaluator1,
        class Evaluator2,
        class MultipatchBatchedCoeffs,
        class... DerivDims>
void check_batched_on_coord_field(
        Idx<DerivDims...> const& deriv_order,
        EvaluatorCollection const& evaluators,
        Evaluator1 const& evaluator_1,
        Evaluator2 const& evaluator_2,
        IdxRange<GridBatch> const& batch_idx_range,
        MultipatchConstField<Coord<R, Theta>, MultipatchIdxRange> const& eval_points,
        MultipatchBatchedCoeffs const& batched_coeffs,
        double const TOL)
{
    Patch1::IdxRange12 const idx_range_eval_1 = get_idx_range(eval_points.get<Patch1>());
    Patch2::IdxRange12 const idx_range_eval_2 = get_idx_range(eval_points.get<Patch2>());

    // Evaluated values on the batched domains.
    MultipatchType<IdxRangeBatchedOnPatch, Patch1, Patch2> batched_idx_range_evals(
            IdxRangeBatchedOnPatch<Patch1>(batch_idx_range, idx_range_eval_1),
            IdxRangeBatchedOnPatch<Patch2>(batch_idx_range, idx_range_eval_2));
    MultipatchDFieldMem<MultipatchIdxRangeBatched> eval_values_alloc(batched_idx_range_evals);
    MultipatchDField<MultipatchIdxRangeBatched> const eval_values = get_field(eval_values_alloc);

    if constexpr (sizeof...(DerivDims) == 0) {
        evaluators(eval_values, eval_points, batched_coeffs);
    } else {
        evaluators.deriv(deriv_order, eval_values, eval_points, batched_coeffs);
    }

    // Expected values, obtained by evaluating the corresponding batch slice of the
    // coefficients with the evaluator of each patch.
    MultipatchType<IdxRangeOnPatch, Patch1, Patch2>
            idx_range_evals(idx_range_eval_1, idx_range_eval_2);
    MultipatchDFieldMem<MultipatchIdxRange> expected_alloc(idx_range_evals);
    MultipatchDField<MultipatchIdxRange> const expected = get_field(expected_alloc);

    for (Idx<GridBatch> const batch : batch_idx_range) {
        if constexpr (sizeof...(DerivDims) == 0) {
            evaluator_1(
                    expected.get<Patch1>(),
                    eval_points.get<Patch1>(),
                    get_const_field(batched_coeffs.template get<Patch1>())[batch]);
            evaluator_2(
                    expected.get<Patch2>(),
                    eval_points.get<Patch2>(),
                    get_const_field(batched_coeffs.template get<Patch2>())[batch]);
        } else {
            evaluator_1
                    .deriv(deriv_order,
                           expected.get<Patch1>(),
                           eval_points.get<Patch1>(),
                           get_const_field(batched_coeffs.template get<Patch1>())[batch]);
            evaluator_2
                    .deriv(deriv_order,
                           expected.get<Patch2>(),
                           eval_points.get<Patch2>(),
                           get_const_field(batched_coeffs.template get<Patch2>())[batch]);
        }

        // Compare the batch slice of the collection output with the expected values.
        EXPECT_LE(
                error_norm_inf(
                        Kokkos::DefaultExecutionSpace(),
                        get_const_field(eval_values.get<Patch1>()[batch]),
                        get_const_field(expected.get<Patch1>())),
                TOL);
        EXPECT_LE(
                error_norm_inf(
                        Kokkos::DefaultExecutionSpace(),
                        get_const_field(eval_values.get<Patch2>()[batch]),
                        get_const_field(expected.get<Patch2>())),
                TOL);
    }
}

/**
 * @brief Check the derivatives evaluated on a batched DerivField against the evaluation of
 * each batch slice of the coefficients with the evaluator of the patch.
 *
 * For each batch point, the derivative (or the values if the order is 0) is checked on the
 * two edge lines of the given dimension. The coordinates are shared by all the batch points.
 *
 * @tparam PatchP The patch on which the derivatives are evaluated.
 * @tparam GridDeriv The grid of the dimension along which the edge lines are taken.
 * @param[in] deriv_order Order of the derivative (0 for the values).
 * @param[in] batch_idx_range The index range of the batch points.
 * @param[in] idx_range_eval_rtheta The 2D index range of the evaluation points, shared by all
 *          the batch points.
 * @param[in] eval_function_and_derivs The batched DerivField filled by the collection.
 * @param[in] evaluator The evaluator of the PatchP.
 * @param[in] batched_coeffs The batched interpolation coefficients on the PatchP.
 */
template <class PatchP, class GridDeriv>
void check_batched_deriv_match(
        Idx<ddc::Deriv<typename GridDeriv::continuous_dimension_type>> deriv_order,
        IdxRange<GridBatch> const& batch_idx_range,
        typename PatchP::IdxRange12 const& idx_range_eval_rtheta,
        BatchedDerivFieldOnPatch<PatchP> eval_function_and_derivs,
        SplineRThetaEvaluator<
                ddc::type_seq_rank_v<PatchP, ddc::TypeSeq<Patch1, Patch2>> + 1,
                DeviceExecSpace> const& evaluator,
        BatchedConstSplineCoeffOnPatch<PatchP> batched_coeffs)
{
    using GridEdge = std::conditional_t<
            std::is_same_v<GridDeriv, typename PatchP::Grid1>,
            typename PatchP::Grid2,
            typename PatchP::Grid1>;

    IdxRange<GridDeriv> idx_range_eval_1d(idx_range_eval_rtheta);
    IdxRange<GridEdge> idx_range_eval_edge(idx_range_eval_rtheta);

    for (Idx<GridBatch> const batch : batch_idx_range) {
        for (Idx<GridDeriv> idx_1d :
             std::vector<Idx<GridDeriv>> {idx_range_eval_1d.front(), idx_range_eval_1d.back()}) {
            IdxRange<GridDeriv> const idx_range_1d(idx_1d, IdxStep<GridDeriv>(1));
            typename PatchP::IdxRange12 idx_range_deriv(idx_range_1d, idx_range_eval_edge);

            // Evaluation points on the edge.
            FieldMem<typename PatchP::Coord12, typename PatchP::IdxRange12> eval_points_deriv_alloc(
                    idx_range_deriv);
            Field<typename PatchP::Coord12, typename PatchP::IdxRange12> eval_points_deriv(
                    eval_points_deriv_alloc);

            set_eval_points_2D<typename PatchP::Grid1, typename PatchP::Grid2>(eval_points_deriv);

            // Expected derivatives, evaluated from the batch slice of the coefficients.
            DFieldMem<typename PatchP::IdxRange12> expected_deriv_alloc(idx_range_deriv);
            DField<typename PatchP::IdxRange12> expected_deriv(expected_deriv_alloc);

            if (deriv_order == Idx<ddc::Deriv<typename GridDeriv::continuous_dimension_type>>(0)) {
                evaluator(
                        expected_deriv,
                        get_const_field(eval_points_deriv),
                        batched_coeffs[batch]);
            } else {
                evaluator
                        .deriv(deriv_order,
                               expected_deriv,
                               get_const_field(eval_points_deriv),
                               batched_coeffs[batch]);
            }

            // Compare the evaluated derivatives with the expected derivatives.
            // --- define DField for ddc::create_mirror_and_copy().
            DFieldMem<typename PatchP::IdxRange12> eval_deriv_alloc(idx_range_deriv);
            DField<typename PatchP::IdxRange12> eval_deriv(eval_deriv_alloc);

            ddc::parallel_for_each(
                    Kokkos::DefaultExecutionSpace(),
                    get_idx_range(eval_deriv),
                    KOKKOS_LAMBDA(typename PatchP::Idx12 const idx) {
                        eval_deriv(idx) = eval_function_and_derivs(deriv_order, batch, idx);
                    });

            // --- put the functions on host
            auto const expected_deriv_host = ddc::create_mirror_and_copy(expected_deriv);
            auto const eval_deriv_host = ddc::create_mirror_and_copy(eval_deriv);

            // --- check errors.
            check_near(get_field(expected_deriv_host), get_field(eval_deriv_host), 1e-11);
        }
    }
};

/**
 * @brief Check the cross-derivatives evaluated on a batched DerivField against the evaluation
 * of each batch slice of the coefficients with the evaluator of the patch.
 *
 * For each batch point, the cross-derivative is checked on the four corners of the mesh. The
 * coordinates are shared by all the batch points.
 *
 * @tparam PatchP The patch on which the cross-derivatives are evaluated.
 * @param[in] deriv_order Order of the cross-derivative.
 * @param[in] batch_idx_range The index range of the batch points.
 * @param[in] idx_range_eval_rtheta The 2D index range of the evaluation points, shared by all
 *          the batch points.
 * @param[in] eval_function_and_derivs The batched DerivField filled by the collection.
 * @param[in] evaluator The evaluator of the PatchP.
 * @param[in] batched_coeffs The batched interpolation coefficients on the PatchP.
 */
template <class PatchP>
void check_batched_cross_deriv_match(
        Idx<ddc::Deriv<typename PatchP::Dim1>, ddc::Deriv<typename PatchP::Dim2>> deriv_order,
        IdxRange<GridBatch> const& batch_idx_range,
        typename PatchP::IdxRange12 const& idx_range_eval_rtheta,
        BatchedDerivFieldOnPatch<PatchP> eval_function_and_derivs,
        SplineRThetaEvaluator<
                ddc::type_seq_rank_v<PatchP, ddc::TypeSeq<Patch1, Patch2>> + 1,
                DeviceExecSpace> const& evaluator,
        BatchedConstSplineCoeffOnPatch<PatchP> batched_coeffs)
{
    typename PatchP::IdxRange1 idx_range_eval_1(idx_range_eval_rtheta);
    typename PatchP::IdxRange2 idx_range_eval_2(idx_range_eval_rtheta);

    for (Idx<GridBatch> const batch : batch_idx_range) {
        for (typename PatchP::Idx1 idx_1 : std::vector<
                     typename PatchP::Idx1> {idx_range_eval_1.front(), idx_range_eval_1.back()}) {
            for (typename PatchP::Idx2 idx_2 :
                 std::vector<typename PatchP::
                                     Idx2> {idx_range_eval_2.front(), idx_range_eval_2.back()}) {
                typename PatchP::IdxRange1 const idx_range_1(idx_1, typename PatchP::IdxStep1(1));
                typename PatchP::IdxRange2 const idx_range_2(idx_2, typename PatchP::IdxStep2(1));
                typename PatchP::IdxRange12 idx_range_deriv(idx_range_1, idx_range_2);

                // Evaluation points on the corner.
                FieldMem<typename PatchP::Coord12, typename PatchP::IdxRange12>
                        eval_points_cross_deriv_alloc(idx_range_deriv);
                Field<typename PatchP::Coord12, typename PatchP::IdxRange12>
                        eval_points_cross_deriv(eval_points_cross_deriv_alloc);

                set_eval_points_2D<typename PatchP::Grid1, typename PatchP::Grid2>(
                        eval_points_cross_deriv);

                // Expected cross-derivatives, evaluated from the batch slice of the
                // coefficients.
                DFieldMem<typename PatchP::IdxRange12> expected_cross_deriv_alloc(idx_range_deriv);
                DField<typename PatchP::IdxRange12> expected_cross_deriv(
                        expected_cross_deriv_alloc);

                evaluator
                        .deriv(deriv_order,
                               expected_cross_deriv,
                               get_const_field(eval_points_cross_deriv),
                               batched_coeffs[batch]);

                // Compare the evaluated cross-derivatives with the expected cross-derivatives.
                // --- define DField for ddc::create_mirror_and_copy().
                DFieldMem<typename PatchP::IdxRange12> eval_cross_deriv_alloc(idx_range_deriv);
                DField<typename PatchP::IdxRange12> eval_cross_deriv(eval_cross_deriv_alloc);

                ddc::parallel_for_each(
                        Kokkos::DefaultExecutionSpace(),
                        get_idx_range(eval_cross_deriv),
                        KOKKOS_LAMBDA(typename PatchP::Idx12 const idx) {
                            eval_cross_deriv(idx)
                                    = eval_function_and_derivs(deriv_order, batch, idx);
                        });

                // --- put the functions on host
                auto const expected_cross_deriv_host
                        = ddc::create_mirror_and_copy(expected_cross_deriv);
                auto const eval_cross_deriv_host = ddc::create_mirror_and_copy(eval_cross_deriv);

                // --- check errors.
                check_near(
                        get_field(expected_cross_deriv_host),
                        get_field(eval_cross_deriv_host),
                        1e-10);
            }
        }
    }
};

// Helpers for the extrapolation test -------------------------------------------------------------

/**
 * @brief Fill a field of evaluation points with coordinates at theta = pi / 2: the first
 * point along the first dimension is at r_inside, inside the global domain, and the other
 * points are at r_outside, outside of the global domain.
 *
 * @tparam Patch The patch on which the evaluation points are defined.
 * @param[inout] eval_points The field of evaluation points to fill.
 * @param[in] r_inside The radius of the points inside the domain.
 * @param[in] r_outside The radius of the points outside of the domain.
 */
template <class Patch>
void set_eval_points_inside_and_outside(
        Field<typename Patch::Coord12, typename Patch::IdxRange12> eval_points,
        double const r_inside,
        double const r_outside)
{
    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(eval_points),
            KOKKOS_LAMBDA(typename Patch::Idx12 const idx) {
                bool const is_first_point(typename Patch::Idx1(idx) == typename Patch::Idx1(0));
                double const r = is_first_point ? r_inside : r_outside;
                eval_points(idx) = Coord<R, Theta>(r, M_PI / 2);
            });
}

/**
 * @brief Fill the expected values of the EvaluateBatchedExtrapolation test for one batch
 * slice of the coefficients: the evaluation points inside the global domain (r < r1_max)
 * are evaluated with the evaluator of the Patch1 on the batch slice of the coefficients of
 * the Patch1, and the points outside of the global domain (r > r2_max) with the constant
 * extrapolation rule at r2_max on the batch slice of the coefficients of the Patch2.
 *
 * @tparam Patch The patch on which the expected values are defined.
 * @param[in] eval_points The field of the evaluation points.
 * @param[out] expected_values The field of the expected values to fill.
 * @param[in] batch The batch slice of the coefficients to evaluate.
 * @param[in] evaluator_1 The evaluator of the Patch1.
 * @param[in] batched_coeffs_1 The batched spline coefficients on the Patch1.
 * @param[in] rule_max The constant extrapolation rule at the outer boundary of the domain.
 * @param[in] batched_coeffs_2 The batched spline coefficients on the Patch2.
 * @param[in] r1_max The maximum radius of the domain on the Patch1.
 * @param[in] r2_max The maximum radius of the domain on the Patch2.
 */
template <class Patch>
void fill_expected_extrapolation_values(
        Field<typename Patch::Coord12, typename Patch::IdxRange12> eval_points,
        DField<typename Patch::IdxRange12> expected_values,
        Idx<GridBatch> const batch,
        SplineRThetaEvaluator<1, DeviceExecSpace> const& evaluator_1,
        BatchedConstSplineCoeffOnPatch<Patch1> const& batched_coeffs_1,
        ddc::ConstantExtrapolationRule<R> const& rule_max,
        BatchedConstSplineCoeffOnPatch<Patch2> const& batched_coeffs_2,
        Coord<R> const r1_max,
        Coord<R> const r2_max)
{
    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(eval_points),
            KOKKOS_LAMBDA(typename Patch::Idx12 const idx) {
                Coord<R, Theta> const coord = eval_points(idx);
                Coord<R> const r(ddc::get<R>(coord));
                if (r < r1_max) {
                    expected_values(idx) = evaluator_1(coord, batched_coeffs_1[batch]);
                } else if (r > r2_max) {
                    expected_values(idx) = rule_max(coord, batched_coeffs_2[batch]);
                } else {
                    Kokkos::abort("Unexpected coordinate in EvaluateBatchedExtrapolation.");
                }
            });
}

/**
 * @brief Google test class to define the Lagrange interpolations on an Onion shape
 * domain with 2 patches.
 */
class InterpolationEvaluator2DCollectionLagrangeTest : public ::testing::Test
{
protected:
    Patch1::IdxRange12 const idx_range_rtheta1;
    Patch2::IdxRange12 const idx_range_rtheta2;

    // Lagrange coefficients of f(r, theta) = r sin(theta) on Patch1
    // and f(r, theta) = r^2 sin(theta) on Patch2.
    DFieldMem<IdxRangeLagrangeCoeff<Patch1>> const function_1_coef_alloc;
    DFieldMem<IdxRangeLagrangeCoeff<Patch2>> const function_2_coef_alloc;
    MultipatchDConstField<MultipatchIdxRangeL> const coeffs;

    MultipatchIdxRange const all_idx_ranges;
    LogicalToPhysicalMapping const to_physical_mapping;
    PhysicalToLogicalMapping const to_logical_mapping;

    // Interpolations on every patch (the NullExtrapolationRule is default-constructed)
    MultipatchLagrangeInterpolation const interpolation;

    // Evaluators on every patch
    LagrangeEvaluatorCollection const& evaluators;

    // Evaluators on single patch
    LagrangeEvaluatorRTheta<Patch1> const& evaluator_1;
    LagrangeEvaluatorRTheta<Patch2> const& evaluator_2;

public:
    InterpolationEvaluator2DCollectionLagrangeTest()
        : idx_range_rtheta1(
                init_lagrange_patch<Patch1>(Patch1::Coord1(0.25), Patch1::Coord1(1.0), 16, 10))
        , idx_range_rtheta2(
                  init_lagrange_patch<Patch2>(Patch2::Coord1(1.0), Patch2::Coord1(2.0), 8, 12))
        , function_1_coef_alloc(build_lagrange_coeffs<Patch1>(idx_range_rtheta1, 1))
        , function_2_coef_alloc(build_lagrange_coeffs<Patch2>(idx_range_rtheta2, 2))
        , coeffs(get_const_field(function_1_coef_alloc), get_const_field(function_2_coef_alloc))
        , all_idx_ranges(idx_range_rtheta1, idx_range_rtheta2)
        , to_physical_mapping()
        , to_logical_mapping()
        , interpolation(
                  all_idx_ranges,
                  PatchLocator<
                          DeviceExecSpace>(all_idx_ranges, to_physical_mapping, to_logical_mapping))
        , evaluators(interpolation.get_evaluator())
        , evaluator_1(interpolation.get_interpolation<Patch1>().get_evaluator())
        , evaluator_2(interpolation.get_interpolation<Patch2>().get_evaluator())
    {
    }
};

/**
 * Check the collection against the evaluator of each patch on fields of coordinates
 * (each coordinate is located on its storing patch).
 */
template <class... DerivDims>
void check_lagrange_on_coord_field(
        Idx<DerivDims...> const& deriv_order,
        LagrangeEvaluatorCollection const& evaluators,
        LagrangeEvaluatorRTheta<Patch1> const& evaluator_1,
        LagrangeEvaluatorRTheta<Patch2> const& evaluator_2,
        MultipatchConstField<Coord<R, Theta>, MultipatchIdxRange> const& eval_points,
        MultipatchDConstField<MultipatchIdxRangeL> const& coeffs)
{
    Patch1::IdxRange12 const idx_range_eval_1 = get_idx_range(eval_points.get<Patch1>());
    Patch2::IdxRange12 const idx_range_eval_2 = get_idx_range(eval_points.get<Patch2>());

    MultipatchIdxRange idx_range(idx_range_eval_1, idx_range_eval_2);

    MultipatchDFieldMem<MultipatchIdxRange> eval_alloc(idx_range);
    MultipatchDFieldMem<MultipatchIdxRange> expected_alloc(idx_range);

    MultipatchDField<MultipatchIdxRange> const eval_values = get_field(eval_alloc);

    if constexpr (sizeof...(DerivDims) == 0) {
        evaluators(eval_values, eval_points, coeffs);
        evaluator_1(expected_alloc.get<Patch1>(), eval_points.get<Patch1>(), coeffs.get<Patch1>());
        evaluator_2(expected_alloc.get<Patch2>(), eval_points.get<Patch2>(), coeffs.get<Patch2>());
    } else {
        evaluators.deriv(deriv_order, eval_values, eval_points, coeffs);
        evaluator_1
                .deriv(deriv_order,
                       expected_alloc.get<Patch1>(),
                       eval_points.get<Patch1>(),
                       coeffs.get<Patch1>());
        evaluator_2
                .deriv(deriv_order,
                       expected_alloc.get<Patch2>(),
                       eval_points.get<Patch2>(),
                       coeffs.get<Patch2>());
    }

    EXPECT_LE(
            error_norm_inf(
                    Kokkos::DefaultExecutionSpace(),
                    get_const_field(eval_alloc.get<Patch1>()),
                    get_const_field(expected_alloc.get<Patch1>())),
            1e-12);
    EXPECT_LE(
            error_norm_inf(
                    Kokkos::DefaultExecutionSpace(),
                    get_const_field(eval_alloc.get<Patch2>()),
                    get_const_field(expected_alloc.get<Patch2>())),
            1e-12);
}

/**
 * Check the collection against the evaluator of the patch where each coordinate is
 * physically located. Outside the domain the null extrapolation rule is expected.
 */
void check_lagrange_on_single_coords(
        LagrangeEvaluatorCollection const& evaluators,
        LagrangeEvaluatorRTheta<Patch1> const& evaluator_1,
        LagrangeEvaluatorRTheta<Patch2> const& evaluator_2,
        Kokkos::View<Coord<R, Theta>*, Kokkos::DefaultExecutionSpace::memory_space> const&
                eval_coords,
        MultipatchDConstField<MultipatchIdxRangeL> const& coeffs)
{
    DConstField<IdxRangeLagrangeCoeff<Patch1>> const coeffs_1 = coeffs.get<Patch1>();
    DConstField<IdxRangeLagrangeCoeff<Patch2>> const coeffs_2 = coeffs.get<Patch2>();
    // The interface between the patches is at r = 1 and the outer boundary at r = 2.
    double max_error = 0;
    Kokkos::parallel_reduce(
            eval_coords.extent(0),
            KOKKOS_LAMBDA(int i, double& err) {
                Coord<R, Theta> const coord = eval_coords(i);
                double const eval_function = evaluators(coord, coeffs);
                double expected_function = 0.0;
                double const r = ddc::get<R>(coord);
                if (r < 1.0) {
                    expected_function = evaluator_1(coord, coeffs_1);
                } else if (r <= 2.0) {
                    expected_function = evaluator_2(coord, coeffs_2);
                }
                err = Kokkos::max(Kokkos::abs(eval_function - expected_function), err);
            },
            Kokkos::Max<double>(max_error));
    EXPECT_LE(max_error, 1e-12);
}

} // namespace


/* -----------------------------------------------------------------------------------------------
    Test operator() for a single coordinate on host.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, HostEvaluateOnSingleCoord)
{
    // Compare the evaluated functions with the expected functions.
    // Evaluation points
    // --- patch 1
    typename Patch1::Coord12 const eval_coord_P1_on_patch_1(0.5, 0.0);
    typename Patch1::Coord12 const eval_coord_P1_on_patch_2(1.1, M_PI);

    // --- patch 2
    typename Patch2::Coord12 const eval_coord_P2_on_patch_1(0.5, 3 / 2. * M_PI);
    typename Patch2::Coord12 const eval_coord_P2_on_patch_2(1.9, 4 * M_PI);
    typename Patch2::Coord12 const eval_coord_P2_outside(2.3, -M_PI);

    auto const function_1_coef_host = ddc::create_mirror_and_copy(function_1_coef);
    auto const function_2_coef_host = ddc::create_mirror_and_copy(function_2_coef);
    MultipatchDConstField<MultipatchIdxRangeBS, Kokkos::HostSpace> const
            splines_host(get_field(function_1_coef_host), get_field(function_2_coef_host));

    host_t<DConstField<IdxRange<BSplinesR<1>, BSplinesTheta<1>>>> const const_function_1_coef_host(
            get_const_field(function_1_coef_host));
    host_t<DConstField<IdxRange<BSplinesR<2>, BSplinesTheta<2>>>> const const_function_2_coef_host(
            get_const_field(function_2_coef_host));

    // Check assignment operator on host.
    double eval_function = evaluators_host(eval_coord_P1_on_patch_1, splines_host);
    double expected_function
            = evaluator_1_host(eval_coord_P1_on_patch_1, const_function_1_coef_host);
    EXPECT_NEAR(eval_function, expected_function, 1e-12);

    eval_function = evaluators_host(eval_coord_P1_on_patch_2, splines_host);
    expected_function = evaluator_2_host(eval_coord_P1_on_patch_2, const_function_2_coef_host);
    EXPECT_NEAR(eval_function, expected_function, 1e-12);

    eval_function = evaluators_host(eval_coord_P2_on_patch_1, splines_host);
    expected_function = evaluator_1_host(eval_coord_P2_on_patch_1, const_function_1_coef_host);
    EXPECT_NEAR(eval_function, expected_function, 1e-12);

    eval_function = evaluators_host(eval_coord_P2_on_patch_2, splines_host);
    expected_function = evaluator_2_host(eval_coord_P2_on_patch_2, const_function_2_coef_host);
    EXPECT_NEAR(eval_function, expected_function, 1e-12);

    eval_function = evaluators_host(eval_coord_P2_outside, splines_host);
    expected_function = evaluator_2_host(eval_coord_P2_outside, const_function_2_coef_host);
    EXPECT_NEAR(eval_function, expected_function, 1e-12);

    /*
        REMARK: here Patch1::Coord12 == Patch2::Coord12 == Coord<R, Theta>.
            So we do not need conversion to apply the spline evaluators of the
            patch 1 a coordinate from the patch 2, and vice versa.
    */
}


/* -----------------------------------------------------------------------------------------------
    Test operator() for a single coordinate on device.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, DeviceEvaluateOnSingleCoord)
{
    // Compare the evaluated functions with the expected functions.
    // Evaluation points
    // --- patch 1
    typename Patch1::Coord12 const eval_coord_P1_on_patch_1(0.5, 0.0);
    typename Patch1::Coord12 const eval_coord_P1_on_patch_2(1.1, M_PI);

    // --- patch 2
    typename Patch2::Coord12 const eval_coord_P2_on_patch_1(0.5, 3 / 2. * M_PI);
    typename Patch2::Coord12 const eval_coord_P2_on_patch_2(1.9, 4 * M_PI);
    typename Patch2::Coord12 const eval_coord_P2_outside(2.3, -M_PI);

    // Coordinates and patch indices on device.
    Kokkos::View<Coord<R, Theta>*, Kokkos::DefaultExecutionSpace::memory_space> coords("coords", 5);
    Kokkos::View<Coord<R, Theta>*, Kokkos::HostSpace> coords_host("coords_host", 5);

    coords_host(0) = eval_coord_P1_on_patch_1;
    coords_host(1) = eval_coord_P1_on_patch_2;
    coords_host(2) = eval_coord_P2_on_patch_1;
    coords_host(3) = eval_coord_P2_on_patch_2;
    coords_host(4) = eval_coord_P2_outside;

    Kokkos::deep_copy(coords, coords_host);

    // Check assignment operator on device.
    test_operator_assignment(
            evaluators,
            evaluator_1,
            evaluator_2,
            coords,
            splines,
            get_const_field(function_1_coef),
            get_const_field(function_2_coef));

    /*
        REMARK: here Patch1::Coord12 == Patch2::Coord12 == Coord<R, Theta>.
            So we do not need conversion to apply the spline evaluators of the
            patch 1 a coordinate from the patch 2, and vice versa.
    */
}


/* -----------------------------------------------------------------------------------------------
    Test operator() for fields of coordinates called from host but stored on device.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, EvaluateOnCoordField)
{
    // Evaluation points
    // --- patch 1
    Patch1::IdxRange12 const idx_range_eval_periodic_rtheta1(idx_range_eval_r1, idx_range_theta1);
    FieldMem<Patch1::Coord12, Patch1::IdxRange12> eval_points_1_alloc(
            idx_range_eval_periodic_rtheta1);
    Field<Patch1::Coord12, Patch1::IdxRange12> eval_points_1 = get_field(eval_points_1_alloc);

    // --- patch 2
    Patch2::IdxRange12 const idx_range_eval_periodic_rtheta2(idx_range_eval_r2, idx_range_theta2);
    FieldMem<Patch2::Coord12, Patch2::IdxRange12> eval_points_2_alloc(
            idx_range_eval_periodic_rtheta2);
    Field<Patch2::Coord12, Patch2::IdxRange12> eval_points_2 = get_field(eval_points_2_alloc);

    set_eval_points_2D<Patch1::Grid1, Patch1::Grid2>(eval_points_1);
    set_eval_points_2D<Patch2::Grid1, Patch2::Grid2>(eval_points_2);

    // --- collection
    MultipatchConstField<Coord<R, Theta>, MultipatchIdxRange> const
            eval_points(get_const_field(eval_points_1), get_const_field(eval_points_2));


    // Evaluated functions
    // --- patch 1
    DFieldMem<Patch1::IdxRange12> eval_function_1_alloc(idx_range_eval_periodic_rtheta1);
    DField<Patch1::IdxRange12> eval_function_1 = get_field(eval_function_1_alloc);

    // --- patch 2
    DFieldMem<Patch2::IdxRange12> eval_function_2_alloc(idx_range_eval_periodic_rtheta2);
    DField<Patch2::IdxRange12> eval_function_2 = get_field(eval_function_2_alloc);

    // --- collection
    MultipatchDField<MultipatchIdxRange> const eval_functions(eval_function_1, eval_function_2);


    // The builder collection owned by the interpolation must give the spline coefficients
    // built in the fixture by hand-built builders (f = r sin(theta) and f = r^2 sin(theta)).
    MultipatchDFieldMem<MultipatchIdxRange> values_alloc(all_idx_ranges);
    initialise_function<Patch1>(values_alloc.get<Patch1>(), 1);
    initialise_function<Patch2>(values_alloc.get<Patch2>(), 2);
    MultipatchDConstField<MultipatchIdxRange> const values = get_const_field(values_alloc);

    MultipatchDFieldMem<MultipatchIdxRangeBS> coeffs_alloc(
            interpolation.get_builder().batched_basis_idx_ranges(all_idx_ranges));
    MultipatchDField<MultipatchIdxRangeBS> const coeffs = get_field(coeffs_alloc);
    interpolation.get_builder()(coeffs, values);

    EXPECT_LE(
            error_norm_inf(
                    Kokkos::DefaultExecutionSpace(),
                    get_const_field(coeffs_alloc.get<Patch1>()),
                    splines.get<Patch1>()),
            1e-14);
    EXPECT_LE(
            error_norm_inf(
                    Kokkos::DefaultExecutionSpace(),
                    get_const_field(coeffs_alloc.get<Patch2>()),
                    splines.get<Patch2>()),
            1e-14);

    // Evaluate the functions at the evaluation points.
    evaluators(eval_functions, get_const_field(eval_points), get_const_field(splines));

    // Expected functions
    // --- patch 1
    DFieldMem<Patch1::IdxRange12> expected_function_1_alloc(idx_range_eval_periodic_rtheta1);
    DField<Patch1::IdxRange12> expected_function_1 = get_field(expected_function_1_alloc);

    // --- patch 2
    DFieldMem<Patch2::IdxRange12> expected_function_2_alloc(idx_range_eval_periodic_rtheta2);
    DField<Patch2::IdxRange12> expected_function_2 = get_field(expected_function_2_alloc);

    evaluator_1(
            expected_function_1,
            get_const_field(eval_points_1),
            get_const_field(function_1_coef));
    evaluator_2(
            expected_function_2,
            get_const_field(eval_points_2),
            get_const_field(function_2_coef));


    // Compare the evaluated functions with the expected functions.
    // --- put the functions on host
    auto const expected_function_1_host = ddc::create_mirror_and_copy(expected_function_1);
    auto const expected_function_2_host = ddc::create_mirror_and_copy(expected_function_2);
    auto const eval_function_1_host = ddc::create_mirror_and_copy(eval_function_1);
    auto const eval_function_2_host = ddc::create_mirror_and_copy(eval_function_2);

    // --- check errors
    ddc::host_for_each(idx_range_eval_periodic_rtheta1, [&](typename Patch1::Idx12 const idx) {
        EXPECT_NEAR(eval_function_1_host(idx), expected_function_1_host(idx), 1e-12);
    });
    ddc::host_for_each(idx_range_eval_periodic_rtheta2, [&](typename Patch2::Idx12 const idx) {
        EXPECT_NEAR(eval_function_2_host(idx), expected_function_2_host(idx), 1e-12);
    });
}


namespace {

/**
 * @brief An exact function used to test the operators evaluating at the default
 * coordinates.
 *
 * The function is exactly representable in the spline spaces of both patches:
 * it is a cubic polynomial in r (a spline on any knot sequence) times a periodic
 * C^2 piecewise-cubic function of theta whose only breakpoints, 0 and pi, are
 * knots of the theta grids of both patches. The interpolations built on each
 * patch are therefore equal to the function (and to its derivatives) to machine
 * precision everywhere, so that both patches give the same values on their
 * interface.
 *
 * @param r The radial coordinate.
 * @param theta The poloidal coordinate in [0, 2pi).
 * @returns The value of the function at (r, theta).
 */
KOKKOS_FUNCTION double exact_function(double const r, double const theta)
{
    // Cubic polynomial in r.
    double const g = r * r * r - 2. * r + 0.5;
    // Periodic C^2 piecewise cubic in theta: smoothstep on [0, pi] mirrored on
    // [pi, 2pi].
    double const t = theta <= M_PI ? theta : 2. * M_PI - theta;
    double const x = t / M_PI;
    double const h = 3. * x * x - 2. * x * x * x;
    return g * h;
}

/**
 * @brief The cross-derivative @f$ d^2f/(dr\,dtheta) @f$ of exact_function().
 *
 * @param r The radial coordinate.
 * @param theta The poloidal coordinate in [0, 2pi).
 * @returns The value of the cross-derivative at (r, theta).
 */
KOKKOS_FUNCTION double exact_function_cross_deriv(double const r, double const theta)
{
    // Derivative of the cubic polynomial in r.
    double const g_r = 3. * r * r - 2.;
    // Derivative of the periodic piecewise cubic in theta.
    double const t = theta <= M_PI ? theta : 2. * M_PI - theta;
    double const h_t = 6. * t / (M_PI * M_PI) - 6. * t * t / (M_PI * M_PI * M_PI);
    double const h_theta = theta <= M_PI ? h_t : -h_t;
    return g_r * h_theta;
}

/**
 * @brief Build the spline coefficients interpolating exact_function() on the
 * grid of the given patch.
 *
 * As exact_function() belongs to the spline space of the patch, the resulting
 * spline is equal to the function to machine precision.
 *
 * @tparam PatchIdx The index of the patch.
 * @param[in] idx_range_rtheta The index range of the grid of the patch.
 * @param[out] function_coef The field of spline coefficients to compute.
 */
template <int PatchIdx>
void build_exact_spline(
        IdxRange<GridR<PatchIdx>, GridTheta<PatchIdx>> const& idx_range_rtheta,
        DField<IdxRange<BSplinesR<PatchIdx>, BSplinesTheta<PatchIdx>>> function_coef)
{
    SplineRThetaBuilder_host<PatchIdx, DeviceExecSpace> const builder(idx_range_rtheta);

    DFieldMem<IdxRange<GridR<PatchIdx>, GridTheta<PatchIdx>>> function_alloc(idx_range_rtheta);
    DField<IdxRange<GridR<PatchIdx>, GridTheta<PatchIdx>>> function = get_field(function_alloc);

    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            idx_range_rtheta,
            KOKKOS_LAMBDA(Idx<GridR<PatchIdx>, GridTheta<PatchIdx>> const idx) {
                double const r = ddc::coordinate(Idx<GridR<PatchIdx>>(idx));
                double const theta = ddc::coordinate(Idx<GridTheta<PatchIdx>>(idx));
                function(idx) = exact_function(r, theta);
            });

    builder(function_coef, get_const_field(function));
}

} // namespace


/* -----------------------------------------------------------------------------------------------
    Test operator() at the default coordinates (the grid points of the meshes).
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, EvaluateOnDefaultCoords)
{
    // Splines of a function exactly representable in the spline spaces of both
    // patches: both patches' interpolations are exact, in particular on the
    // patch interface where they therefore agree to machine precision.
    DFieldMem<Patch1::IdxRangeBS12> exact_function_1_coef_alloc(spline_idx_range_rtheta1);
    DField<Patch1::IdxRangeBS12> exact_function_1_coef = get_field(exact_function_1_coef_alloc);

    DFieldMem<Patch2::IdxRangeBS12> exact_function_2_coef_alloc(spline_idx_range_rtheta2);
    DField<Patch2::IdxRangeBS12> exact_function_2_coef = get_field(exact_function_2_coef_alloc);

    build_exact_spline<1>(idx_range_rtheta1, exact_function_1_coef);
    build_exact_spline<2>(idx_range_rtheta2, exact_function_2_coef);

    MultipatchDConstField<MultipatchIdxRangeBS> const exact_splines(
            get_const_field(exact_function_1_coef),
            get_const_field(exact_function_2_coef));


    // Evaluated functions
    // --- collection
    MultipatchIdxRange idx_range(idx_range_rtheta1, idx_range_rtheta2);
    MultipatchDFieldMem<MultipatchIdxRange> eval_functions_alloc(idx_range);
    MultipatchDField<MultipatchIdxRange> const eval_functions = get_field(eval_functions_alloc);


    // Evaluate the functions at the default coordinates (the grid points).
    evaluators(eval_functions, exact_splines);


    // Compare the evaluated functions with the exact function at the grid coordinates.
    // --- put the functions on host
    auto const eval_function_1_host = ddc::create_mirror_and_copy(eval_functions.get<Patch1>());
    auto const eval_function_2_host = ddc::create_mirror_and_copy(eval_functions.get<Patch2>());

    // --- check errors
    // The grid points lie on their own patch, except on the interface
    // r = r1_max = r2_min where both patches give the same exact value.
    ddc::host_for_each(idx_range_rtheta1, [&](typename Patch1::Idx12 const idx) {
        double const r = ddc::coordinate(Patch1::Idx1(idx));
        double const theta = ddc::coordinate(Patch1::Idx2(idx));
        EXPECT_NEAR(eval_function_1_host(idx), exact_function(r, theta), 1e-12);
    });
    ddc::host_for_each(idx_range_rtheta2, [&](typename Patch2::Idx12 const idx) {
        double const r = ddc::coordinate(Patch2::Idx1(idx));
        double const theta = ddc::coordinate(Patch2::Idx2(idx));
        EXPECT_NEAR(eval_function_2_host(idx), exact_function(r, theta), 1e-12);
    });
}


/* -----------------------------------------------------------------------------------------------
    Test deriv() for a single coordinate on host.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, HostDerivativesOnSingleCoord)
{
    // Compare the evaluated functions with the expected functions.
    // Evaluation points
    // --- patch 1
    typename Patch1::Coord12 const eval_coord_P1_on_patch_1(0.5, 0.0);
    typename Patch1::Coord12 const eval_coord_P1_on_patch_2(1.1, M_PI);

    // --- patch 2
    typename Patch2::Coord12 const eval_coord_P2_on_patch_1(0.5, 3 / 2. * M_PI);
    typename Patch2::Coord12 const eval_coord_P2_on_patch_2(1.9, 0.0);


    auto const function_1_coef_host = ddc::create_mirror_and_copy(function_1_coef);
    auto const function_2_coef_host = ddc::create_mirror_and_copy(function_2_coef);
    MultipatchDConstField<MultipatchIdxRangeBS, Kokkos::HostSpace> const
            splines_host(get_field(function_1_coef_host), get_field(function_2_coef_host));

    DConstField<Patch1::IdxRangeBS12, Kokkos::HostSpace> const spline_1_host(
            get_const_field(function_1_coef_host));
    DConstField<Patch2::IdxRangeBS12, Kokkos::HostSpace> const spline_2_host(
            get_const_field(function_2_coef_host));

    Kokkos::View<Coord<R, Theta>*, Kokkos::HostSpace> coords_host("coords_host", 4);

    coords_host(0) = eval_coord_P1_on_patch_1;
    coords_host(1) = eval_coord_P1_on_patch_2;
    coords_host(2) = eval_coord_P2_on_patch_1;
    coords_host(3) = eval_coord_P2_on_patch_2;

    // Check deriv() on host.
    test_deriv(
            evaluators_host,
            evaluator_1_host,
            evaluator_2_host,
            coords_host,
            splines_host,
            spline_1_host,
            spline_2_host);
}


/* -----------------------------------------------------------------------------------------------
    Test deriv for a single coordinate on device.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, DeviceDerivativesOnSingleCoord)
{
    // Compare the evaluated functions with the expected functions.
    // Evaluation points
    // --- patch 1
    typename Patch1::Coord12 const eval_coord_P1_on_patch_1(0.5, 0.0);
    typename Patch1::Coord12 const eval_coord_P1_on_patch_2(1.1, M_PI);

    // --- patch 2
    typename Patch2::Coord12 const eval_coord_P2_on_patch_1(0.5, 3 / 2. * M_PI);
    typename Patch2::Coord12 const eval_coord_P2_on_patch_2(1.9, 0.0);

    Kokkos::View<Coord<R, Theta>*> coords("coords", 4);
    Kokkos::View<Coord<R, Theta>*, Kokkos::HostSpace> coords_host("coords_host", 4);

    coords_host(0) = eval_coord_P1_on_patch_1;
    coords_host(1) = eval_coord_P1_on_patch_2;
    coords_host(2) = eval_coord_P2_on_patch_1;
    coords_host(3) = eval_coord_P2_on_patch_2;

    Kokkos::deep_copy(coords, coords_host);

    // Check deriv() on device.
    test_deriv(
            evaluators,
            evaluator_1,
            evaluator_2,
            coords,
            splines,
            get_const_field(function_1_coef),
            get_const_field(function_2_coef));
}


/* -----------------------------------------------------------------------------------------------
    Test deriv() for single coordinates outside of the domain. The operators are supposed to
    return an error.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, DerivativesOnSingleCoordDeathTest)
{
    // Evaluation points
    typename Patch1::Coord12 const eval_coord_P1_outside(2.5, 0.0);
    typename Patch2::Coord12 const eval_coord_P2_outside(2.5, 0.0);

    Idx<ddc::Deriv<R>> d_r(1);
    Idx<ddc::Deriv<Theta>> d_theta(1);
    Idx<ddc::Deriv<R>, ddc::Deriv<Theta>> d_rtheta(1, 1);

    // Test the Kokkos::abort only on host.
    if constexpr (std::is_same_v<
                          Kokkos::DefaultExecutionSpace::memory_space,
                          Kokkos::DefaultHostExecutionSpace::memory_space>) {
        // --- derivativative 1
        EXPECT_DEATH(
                evaluators.deriv(d_r, eval_coord_P1_outside, splines),
                "The evaluation coordinate has to be on a patch."
                "No extrapolation rule for derivatives. \n");

        EXPECT_DEATH(
                evaluators.deriv(d_r, eval_coord_P2_outside, splines),
                "The evaluation coordinate has to be on a patch."
                "No extrapolation rule for derivatives. \n");

        // --- derivativative 2
        EXPECT_DEATH(
                evaluators.deriv(d_theta, eval_coord_P1_outside, splines),
                "The evaluation coordinate has to be on a patch."
                "No extrapolation rule for derivatives. \n");

        EXPECT_DEATH(
                evaluators.deriv(d_theta, eval_coord_P2_outside, splines),
                "The evaluation coordinate has to be on a patch."
                "No extrapolation rule for derivatives. \n");

        // --- cross-derivativative
        EXPECT_DEATH(
                evaluators.deriv(d_rtheta, eval_coord_P1_outside, splines),
                "The evaluation coordinate has to be on a patch."
                "No extrapolation rule for derivatives. \n");

        EXPECT_DEATH(
                evaluators.deriv(d_rtheta, eval_coord_P2_outside, splines),
                "The evaluation coordinate has to be on a patch."
                "No extrapolation rule for derivatives. \n");
    }
}


/* -----------------------------------------------------------------------------------------------
    Test deriv() for fields of coordinates called from host and stored on device.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, DerivativesOnCoordField)
{
    // Evaluation points
    // --- patch 1
    FieldMem<Patch1::Coord12, Patch1::IdxRange12> eval_points_1_alloc(idx_range_eval_rtheta1);
    Field<Patch1::Coord12, Patch1::IdxRange12> eval_points_1 = get_field(eval_points_1_alloc);

    // --- patch 1
    FieldMem<Patch2::Coord12, Patch2::IdxRange12> eval_points_2_alloc(idx_range_eval_rtheta2);
    Field<Patch2::Coord12, Patch2::IdxRange12> eval_points_2 = get_field(eval_points_2_alloc);

    set_eval_points_2D<Patch1::Grid1, Patch1::Grid2>(eval_points_1);
    set_eval_points_2D<Patch2::Grid1, Patch2::Grid2>(eval_points_2);

    ConstField<Patch1::Coord12, Patch1::IdxRange12> const_eval_points_1
            = get_const_field(eval_points_1);
    ConstField<Patch2::Coord12, Patch2::IdxRange12> const_eval_points_2
            = get_const_field(eval_points_2);

    // --- collection
    MultipatchConstField<Coord<R, Theta>, MultipatchIdxRange> const
            eval_points(const_eval_points_1, const_eval_points_2);


    // Evaluated functions
    // --- derivativative 1
    DFieldMem<Patch1::IdxRange12> eval_derivs_1_patch_1_alloc(idx_range_eval_rtheta1);
    DField<Patch1::IdxRange12> eval_derivs_1_patch_1 = get_field(eval_derivs_1_patch_1_alloc);

    DFieldMem<Patch2::IdxRange12> eval_derivs_1_patch_2_alloc(idx_range_eval_rtheta2);
    DField<Patch2::IdxRange12> eval_derivs_1_patch_2 = get_field(eval_derivs_1_patch_2_alloc);

    // --- derivativative 2
    DFieldMem<Patch1::IdxRange12> eval_derivs_2_patch_1_alloc(idx_range_eval_rtheta1);
    DField<Patch1::IdxRange12> eval_derivs_2_patch_1 = get_field(eval_derivs_2_patch_1_alloc);

    DFieldMem<Patch2::IdxRange12> eval_derivs_2_patch_2_alloc(idx_range_eval_rtheta2);
    DField<Patch2::IdxRange12> eval_derivs_2_patch_2 = get_field(eval_derivs_2_patch_2_alloc);

    // --- cross-derivatives
    DFieldMem<Patch1::IdxRange12> eval_derivs_12_patch_1_alloc(idx_range_eval_rtheta1);
    DField<Patch1::IdxRange12> eval_derivs_12_patch_1 = get_field(eval_derivs_12_patch_1_alloc);

    DFieldMem<Patch2::IdxRange12> eval_derivs_12_patch_2_alloc(idx_range_eval_rtheta2);
    DField<Patch2::IdxRange12> eval_derivs_12_patch_2 = get_field(eval_derivs_12_patch_2_alloc);

    // ----- collections
    MultipatchDField<MultipatchIdxRange> const
            eval_derivs_1(eval_derivs_1_patch_1, eval_derivs_1_patch_2);
    MultipatchDField<MultipatchIdxRange> const
            eval_derivs_2(eval_derivs_2_patch_1, eval_derivs_2_patch_2);
    MultipatchDField<MultipatchIdxRange> const
            eval_derivs_12(eval_derivs_12_patch_1, eval_derivs_12_patch_2);


    // Derivative orders (arbitrary between 1 and 2)
    Idx<ddc::Deriv<R>> d_r(1);
    Idx<ddc::Deriv<Theta>> d_theta(2);
    Idx<ddc::Deriv<R>, ddc::Deriv<Theta>> d_r_d_theta(2, 1);

    // Evaluate the functions at the evaluation points.
    evaluators.deriv(d_r, eval_derivs_1, eval_points, splines);
    evaluators.deriv(d_theta, eval_derivs_2, eval_points, splines);
    evaluators.deriv(d_r_d_theta, eval_derivs_12, eval_points, splines);


    // Expected functions
    // --- derivative 1
    DFieldMem<Patch1::IdxRange12> expected_derivs_1_patch_1_alloc(idx_range_eval_rtheta1);
    DField<Patch1::IdxRange12> expected_derivs_1_patch_1
            = get_field(expected_derivs_1_patch_1_alloc);

    DFieldMem<Patch2::IdxRange12> expected_derivs_1_patch_2_alloc(idx_range_eval_rtheta2);
    DField<Patch2::IdxRange12> expected_derivs_1_patch_2
            = get_field(expected_derivs_1_patch_2_alloc);

    // --- derivative 2
    DFieldMem<Patch1::IdxRange12> expected_derivs_2_patch_1_alloc(idx_range_eval_rtheta1);
    DField<Patch1::IdxRange12> expected_derivs_2_patch_1
            = get_field(expected_derivs_2_patch_1_alloc);

    DFieldMem<Patch2::IdxRange12> expected_derivs_2_patch_2_alloc(idx_range_eval_rtheta2);
    DField<Patch2::IdxRange12> expected_derivs_2_patch_2
            = get_field(expected_derivs_2_patch_2_alloc);

    // --- cross-derivative
    DFieldMem<Patch1::IdxRange12> expected_derivs_12_patch_1_alloc(idx_range_eval_rtheta1);
    DField<Patch1::IdxRange12> expected_derivs_12_patch_1
            = get_field(expected_derivs_12_patch_1_alloc);

    DFieldMem<Patch2::IdxRange12> expected_derivs_12_patch_2_alloc(idx_range_eval_rtheta2);
    DField<Patch2::IdxRange12> expected_derivs_12_patch_2
            = get_field(expected_derivs_12_patch_2_alloc);


    DConstField<typename Patch1::IdxRangeBS12> const const_function_1_coef
            = get_const_field(function_1_coef);
    DConstField<typename Patch2::IdxRangeBS12> const const_function_2_coef
            = get_const_field(function_2_coef);


    evaluator_1.deriv(d_r, expected_derivs_1_patch_1, const_eval_points_1, const_function_1_coef);
    evaluator_2.deriv(d_r, expected_derivs_1_patch_2, const_eval_points_2, const_function_2_coef);

    evaluator_1
            .deriv(d_theta, expected_derivs_2_patch_1, const_eval_points_1, const_function_1_coef);
    evaluator_2
            .deriv(d_theta, expected_derivs_2_patch_2, const_eval_points_2, const_function_2_coef);

    evaluator_1
            .deriv(d_r_d_theta,
                   expected_derivs_12_patch_1,
                   const_eval_points_1,
                   const_function_1_coef);
    evaluator_2
            .deriv(d_r_d_theta,
                   expected_derivs_12_patch_2,
                   const_eval_points_2,
                   const_function_2_coef);


    // Compare the evaluated derivatives with the expected derivatives.
    // --- put the functions on host
    auto const expected_derivs_1_patch_1_host
            = ddc::create_mirror_and_copy(expected_derivs_1_patch_1);
    auto const expected_derivs_1_patch_2_host
            = ddc::create_mirror_and_copy(expected_derivs_1_patch_2);
    auto const eval_derivs_1_patch_1_host = ddc::create_mirror_and_copy(eval_derivs_1_patch_1);
    auto const eval_derivs_1_patch_2_host = ddc::create_mirror_and_copy(eval_derivs_1_patch_2);

    auto const expected_derivs_2_patch_1_host
            = ddc::create_mirror_and_copy(expected_derivs_2_patch_1);
    auto const expected_derivs_2_patch_2_host
            = ddc::create_mirror_and_copy(expected_derivs_2_patch_2);
    auto const eval_derivs_2_patch_1_host = ddc::create_mirror_and_copy(eval_derivs_2_patch_1);
    auto const eval_derivs_2_patch_2_host = ddc::create_mirror_and_copy(eval_derivs_2_patch_2);

    auto const expected_derivs_12_patch_1_host
            = ddc::create_mirror_and_copy(expected_derivs_12_patch_1);
    auto const expected_derivs_12_patch_2_host
            = ddc::create_mirror_and_copy(expected_derivs_12_patch_2);
    auto const eval_derivs_12_patch_1_host = ddc::create_mirror_and_copy(eval_derivs_12_patch_1);
    auto const eval_derivs_12_patch_2_host = ddc::create_mirror_and_copy(eval_derivs_12_patch_2);

    // --- check errors
    ddc::host_for_each(idx_range_eval_rtheta1, [&](typename Patch1::Idx12 const idx) {
        EXPECT_NEAR(expected_derivs_1_patch_1_host(idx), eval_derivs_1_patch_1_host(idx), 1e-11);
        EXPECT_NEAR(expected_derivs_2_patch_1_host(idx), eval_derivs_2_patch_1_host(idx), 1e-11);
        EXPECT_NEAR(expected_derivs_12_patch_1_host(idx), eval_derivs_12_patch_1_host(idx), 1e-10);
    });
    ddc::host_for_each(idx_range_eval_rtheta2, [&](typename Patch2::Idx12 const idx) {
        EXPECT_NEAR(expected_derivs_1_patch_2_host(idx), eval_derivs_1_patch_2_host(idx), 1e-11);
        EXPECT_NEAR(expected_derivs_2_patch_2_host(idx), eval_derivs_2_patch_2_host(idx), 1e-11);
        EXPECT_NEAR(expected_derivs_12_patch_2_host(idx), eval_derivs_12_patch_2_host(idx), 1e-10);
    });
}


/* -----------------------------------------------------------------------------------------------
    Test deriv() at the default coordinates (the grid points of the meshes).
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, DerivativesOnDefaultCoords)
{
    // Splines of a function exactly representable in the spline spaces of both
    // patches: both patches' interpolations are exact, in particular on the
    // patch interface where they therefore agree to machine precision.
    DFieldMem<Patch1::IdxRangeBS12> exact_function_1_coef_alloc(spline_idx_range_rtheta1);
    DField<Patch1::IdxRangeBS12> exact_function_1_coef = get_field(exact_function_1_coef_alloc);

    DFieldMem<Patch2::IdxRangeBS12> exact_function_2_coef_alloc(spline_idx_range_rtheta2);
    DField<Patch2::IdxRangeBS12> exact_function_2_coef = get_field(exact_function_2_coef_alloc);

    build_exact_spline<1>(idx_range_rtheta1, exact_function_1_coef);
    build_exact_spline<2>(idx_range_rtheta2, exact_function_2_coef);

    MultipatchDConstField<MultipatchIdxRangeBS> const exact_splines(
            get_const_field(exact_function_1_coef),
            get_const_field(exact_function_2_coef));


    // Evaluated derivatives
    // ----- collections
    MultipatchDFieldMem<MultipatchIdxRange> eval_derivs_12_alloc(all_idx_ranges);
    MultipatchDField<MultipatchIdxRange> const eval_derivs_12 = get_field(eval_derivs_12_alloc);


    // Derivative order (cross-derivative).
    Idx<ddc::Deriv<R>, ddc::Deriv<Theta>> d_r_d_theta(1, 1);

    // Evaluate the derivatives at the default coordinates (the grid points).
    evaluators.deriv(d_r_d_theta, eval_derivs_12, exact_splines);


    // Compare the evaluated derivatives with the exact cross-derivative at the
    // grid coordinates.
    // --- put the functions on host
    auto const eval_derivs_12_patch_1_host
            = ddc::create_mirror_and_copy(eval_derivs_12.get<Patch1>());
    auto const eval_derivs_12_patch_2_host
            = ddc::create_mirror_and_copy(eval_derivs_12.get<Patch2>());

    // --- check errors
    // The grid points lie on their own patch, except on the interface
    // r = r1_max = r2_min where both patches give the same exact derivative.
    ddc::host_for_each(idx_range_rtheta1, [&](typename Patch1::Idx12 const idx) {
        double const r = ddc::coordinate(Patch1::Idx1(idx));
        double const theta = ddc::coordinate(Patch1::Idx2(idx));
        EXPECT_NEAR(eval_derivs_12_patch_1_host(idx), exact_function_cross_deriv(r, theta), 1e-10);
    });
    ddc::host_for_each(idx_range_rtheta2, [&](typename Patch2::Idx12 const idx) {
        double const r = ddc::coordinate(Patch2::Idx1(idx));
        double const theta = ddc::coordinate(Patch2::Idx2(idx));
        EXPECT_NEAR(eval_derivs_12_patch_2_host(idx), exact_function_cross_deriv(r, theta), 1e-10);
    });
}


/* -----------------------------------------------------------------------------------------------
    Test integrate() on host.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, HostIntegrateOnCoordField)
{
    auto function_1_coef_host = ddc::create_mirror_and_copy(function_1_coef);
    auto function_2_coef_host = ddc::create_mirror_and_copy(function_2_coef);
    MultipatchDConstField<MultipatchIdxRangeBS, Kokkos::HostSpace> const splines_host(
            get_const_field(function_1_coef_host),
            get_const_field(function_2_coef_host));

    // Evaluate the functions at the evaluation points.
    Kokkos::View<double[2], HostExecSpace> eval_integrals("eval_integrals", 2);
    evaluators_host.integrate(eval_integrals, splines_host);

    // Expected functions
    double const expected_integral_1 = 0.0;
    double const expected_integral_2 = 0.0;

    // Compare the evaluated functions with the expected functions.
    EXPECT_NEAR(eval_integrals(0), expected_integral_1, 1e-12);
    EXPECT_NEAR(eval_integrals(1), expected_integral_2, 1e-12);

    /*
        REMARK: Cannot compare to SplineEvaluator2D as long as the .integrate()
            function is only defined on batch domain.
    */
}


/* -----------------------------------------------------------------------------------------------
    Test operator() for DerivField and fields of coordinates called from host but stored on device.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, EvaluateDerivFieldOnCoordField)
{
    // Evaluation points
    // --- patch 1
    Patch1::IdxRange12 const idx_range_eval_periodic_rtheta1(idx_range_eval_r1, idx_range_theta1);
    FieldMem<Patch1::Coord12, Patch1::IdxRange12> eval_points_1_alloc(
            idx_range_eval_periodic_rtheta1);
    Field<Patch1::Coord12, Patch1::IdxRange12> eval_points_1 = get_field(eval_points_1_alloc);

    // --- patch 1
    Patch2::IdxRange12 const idx_range_eval_periodic_rtheta2(idx_range_eval_r2, idx_range_theta2);
    FieldMem<Patch2::Coord12, Patch2::IdxRange12> eval_points_2_alloc(
            idx_range_eval_periodic_rtheta2);
    Field<Patch2::Coord12, Patch2::IdxRange12> eval_points_2 = get_field(eval_points_2_alloc);

    set_eval_points_2D<Patch1::Grid1, Patch1::Grid2>(eval_points_1);
    set_eval_points_2D<Patch2::Grid1, Patch2::Grid2>(eval_points_2);

    // --- collection
    MultipatchConstField<Coord<R, Theta>, MultipatchIdxRange> const
            eval_points(get_const_field(eval_points_1), get_const_field(eval_points_2));


    // Evaluated functions
    MultipatchIdxRange
            idx_range_evals(idx_range_eval_periodic_rtheta1, idx_range_eval_periodic_rtheta2);

    MultipatchDDerivFieldMem<MultipatchIdxRangeDeriv, 1> eval_functions_and_derivs_alloc(
            idx_range_evals);
    MultipatchDDerivField<MultipatchIdxRangeDeriv> eval_functions_and_derivs(
            eval_functions_and_derivs_alloc);

    // Evaluate the functions at the evaluation points.
    evaluators(eval_functions_and_derivs, eval_points, splines);

    // Expected functions
    // --- patch 1
    DFieldMem<Patch1::IdxRange12> expected_function_1_alloc(idx_range_eval_periodic_rtheta1);
    DField<Patch1::IdxRange12> expected_function_1 = get_field(expected_function_1_alloc);

    // --- patch 2
    DFieldMem<Patch2::IdxRange12> expected_function_2_alloc(idx_range_eval_periodic_rtheta2);
    DField<Patch2::IdxRange12> expected_function_2 = get_field(expected_function_2_alloc);

    evaluator_1(
            expected_function_1,
            get_const_field(eval_points_1),
            get_const_field(function_1_coef));
    evaluator_2(
            expected_function_2,
            get_const_field(eval_points_2),
            get_const_field(function_2_coef));


    // Compare the evaluated functions with the expected functions.
    // --- put the functions on host
    auto const expected_function_1_host = ddc::create_mirror_and_copy(expected_function_1);
    auto const expected_function_2_host = ddc::create_mirror_and_copy(expected_function_2);

    // --- define DField for ddc::create_mirror_and_copy().
    // --- patch 1
    DFieldMem<Patch1::IdxRange12> eval_function_1_alloc(idx_range_eval_periodic_rtheta1);
    DField<Patch1::IdxRange12> eval_function_1 = get_field(eval_function_1_alloc);

    // --- patch 2
    DFieldMem<Patch2::IdxRange12> eval_function_2_alloc(idx_range_eval_periodic_rtheta2);
    DField<Patch2::IdxRange12> eval_function_2 = get_field(eval_function_2_alloc);

    ddc::parallel_deepcopy(
            eval_function_1,
            eval_functions_and_derivs.template get<Patch1>().get_values_field());
    ddc::parallel_deepcopy(
            eval_function_2,
            eval_functions_and_derivs.template get<Patch2>().get_values_field());

    auto const eval_function_1_host = ddc::create_mirror_and_copy(eval_function_1);
    auto const eval_function_2_host = ddc::create_mirror_and_copy(eval_function_2);

    // --- check errors
    ddc::host_for_each(idx_range_eval_periodic_rtheta1, [&](typename Patch1::Idx12 const idx) {
        EXPECT_NEAR(eval_function_1_host(idx), expected_function_1_host(idx), 1e-12);
    });
    ddc::host_for_each(idx_range_eval_periodic_rtheta2, [&](typename Patch2::Idx12 const idx) {
        EXPECT_NEAR(eval_function_2_host(idx), expected_function_2_host(idx), 1e-12);
    });
}


/* -----------------------------------------------------------------------------------------------
    Test deriv() for DerivField and fields of coordinates called from host and stored on device.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, DerivativesDerivFieldOnCoordField)
{
    // Evaluation points
    // --- patch 1
    FieldMem<Patch1::Coord12, Patch1::IdxRange12> eval_points_1_alloc(idx_range_eval_rtheta1);
    Field<Patch1::Coord12, Patch1::IdxRange12> eval_points_1 = get_field(eval_points_1_alloc);

    // --- patch 1
    FieldMem<Patch2::Coord12, Patch2::IdxRange12> eval_points_2_alloc(idx_range_eval_rtheta2);
    Field<Patch2::Coord12, Patch2::IdxRange12> eval_points_2 = get_field(eval_points_2_alloc);

    set_eval_points_2D<Patch1::Grid1, Patch1::Grid2>(eval_points_1);
    set_eval_points_2D<Patch2::Grid1, Patch2::Grid2>(eval_points_2);

    // --- collection
    MultipatchConstField<Coord<R, Theta>, MultipatchIdxRange> const
            eval_points(get_const_field(eval_points_1), get_const_field(eval_points_2));


    // Evaluated functions
    MultipatchIdxRange idx_range_evals(idx_range_eval_rtheta1, idx_range_eval_rtheta2);

    MultipatchDDerivFieldMem<MultipatchIdxRangeDeriv, 1> eval_functions_and_derivs_alloc(
            idx_range_evals);
    MultipatchDDerivField<MultipatchIdxRangeDeriv> eval_functions_and_derivs(
            eval_functions_and_derivs_alloc);

    // Derivative orders.
    Idx<ddc::Deriv<R>> d_r(1);
    Idx<ddc::Deriv<Theta>> d_theta(0);
    Idx<ddc::Deriv<R>, ddc::Deriv<Theta>> d_r_d_theta(1, 1);

    // Evaluate the functions at the evaluation points.
    evaluators.deriv(d_r, eval_functions_and_derivs, eval_points, splines);
    evaluators.deriv(d_theta, eval_functions_and_derivs, eval_points, splines);
    evaluators.deriv(d_r_d_theta, eval_functions_and_derivs, eval_points, splines);

    DConstField<typename Patch1::IdxRangeBS12> const const_spline_1
            = get_const_field(function_1_coef);
    DConstField<typename Patch2::IdxRangeBS12> const const_spline_2
            = get_const_field(function_2_coef);


    // Check derivatives.
    // --- derivatives 1
    check_deriv_match<Patch1, typename Patch1::Grid1>(
            d_r,
            idx_range_eval_rtheta1,
            eval_functions_and_derivs.template get<Patch1>(),
            evaluator_1,
            const_spline_1);
    check_deriv_match<Patch2, typename Patch2::Grid1>(
            d_r,
            idx_range_eval_rtheta2,
            eval_functions_and_derivs.template get<Patch2>(),
            evaluator_2,
            const_spline_2);

    // --- derivatives 2
    check_deriv_match<Patch1, typename Patch1::Grid2>(
            d_theta,
            idx_range_eval_rtheta1,
            eval_functions_and_derivs.template get<Patch1>(),
            evaluator_1,
            const_spline_1);
    check_deriv_match<Patch2, typename Patch2::Grid2>(
            d_theta,
            idx_range_eval_rtheta2,
            eval_functions_and_derivs.template get<Patch2>(),
            evaluator_2,
            const_spline_2);

    // --- cross-derivatives
    check_cross_deriv_match<Patch1>(
            d_r_d_theta,
            idx_range_eval_rtheta1,
            eval_functions_and_derivs.template get<Patch1>(),
            evaluator_1,
            const_spline_1);
    check_cross_deriv_match<Patch2>(
            d_r_d_theta,
            idx_range_eval_rtheta2,
            eval_functions_and_derivs.template get<Patch2>(),
            evaluator_2,
            const_spline_2);
}


/* -----------------------------------------------------------------------------------------------
    Test operator() and deriv() for fields of coordinates on batched domains. The values and
    the interpolation coefficients carry a batch dimension, the coordinates being shared by
    all the batch points.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, EvaluateBatchedOnCoordField)
{
    // Number of batch points.
    IdxRange<GridBatch> const batch_idx_range(Idx<GridBatch>(0), IdxStep<GridBatch>(2));

    // Batched values on the interpolation mesh of each patch, each batch slice being the
    // function interpolated on the patch scaled by the batch index + 1.
    MultipatchType<IdxRangeBatchedOnPatch, Patch1, Patch2> batched_idx_range_rtheta(
            IdxRangeBatchedOnPatch<Patch1>(batch_idx_range, idx_range_rtheta1),
            IdxRangeBatchedOnPatch<Patch2>(batch_idx_range, idx_range_rtheta2));
    MultipatchDFieldMem<MultipatchIdxRangeBatched> batched_values_alloc(batched_idx_range_rtheta);
    set_batched_function_values(batched_values_alloc.get<Patch1>(), 1);
    set_batched_function_values(batched_values_alloc.get<Patch2>(), 2);

    // Definition of InterpolationEvaluator2DCollection
    PatchLocator<DeviceExecSpace> const
            patch_locator(all_idx_ranges, to_physical_mapping, to_logical_mapping);
    ConstantExtrapolationRuleOnion<PatchLocator<DeviceExecSpace>>
            extrapolation_rule(r1_min, r2_max);
    MultipatchSplineRThetaInterpolation<DeviceExecSpace> const
            interpolator(all_idx_ranges, patch_locator, extrapolation_rule);

    // --- collection
    MultipatchType<IdxRangeBatchedSplineCoeffOnPatch, Patch1, Patch2> batched_spline_idx_ranges(
            interpolator.get_builder().batched_basis_idx_ranges(batched_idx_range_rtheta));
    MultipatchDFieldMem<MultipatchIdxRangeBatchedBS> batched_splines_alloc(
            batched_spline_idx_ranges);
    interpolator
            .get_builder()(get_field(batched_splines_alloc), get_const_field(batched_values_alloc));
    MultipatchDConstField<MultipatchIdxRangeBatchedBS> const batched_splines(
            get_const_field(batched_splines_alloc));

    // Evaluation points, shared by all the batch points.
    MultipatchType<IdxRangeOnPatch, Patch1, Patch2>
            idx_range_evals(idx_range_eval_rtheta1, idx_range_eval_rtheta2);
    MultipatchFieldMem<Coord<R, Theta>, MultipatchIdxRange> eval_points_alloc(idx_range_evals);

    set_eval_points_2D<Patch1::Grid1, Patch1::Grid2>(eval_points_alloc.get<Patch1>());
    set_eval_points_2D<Patch2::Grid1, Patch2::Grid2>(eval_points_alloc.get<Patch2>());

    // --- collection
    MultipatchField<Coord<R, Theta>, MultipatchIdxRange> const eval_points(eval_points_alloc);

    // Values
    check_batched_on_coord_field(
            Idx<>(),
            evaluators,
            evaluator_1,
            evaluator_2,
            batch_idx_range,
            get_const_field(eval_points),
            batched_splines,
            1e-12);

    // Derivatives
    check_batched_on_coord_field(
            Idx<ddc::Deriv<R>>(1),
            evaluators,
            evaluator_1,
            evaluator_2,
            batch_idx_range,
            get_const_field(eval_points),
            batched_splines,
            1e-11);
    check_batched_on_coord_field(
            Idx<ddc::Deriv<Theta>>(1),
            evaluators,
            evaluator_1,
            evaluator_2,
            batch_idx_range,
            get_const_field(eval_points),
            batched_splines,
            1e-11);
    check_batched_on_coord_field(
            Idx<ddc::Deriv<R>, ddc::Deriv<Theta>>(1, 1),
            evaluators,
            evaluator_1,
            evaluator_2,
            batch_idx_range,
            get_const_field(eval_points),
            batched_splines,
            1e-10);
}


/* -----------------------------------------------------------------------------------------------
    Test operator() on a field of coordinates containing points outside of the domain, with
    batched interpolation coefficients. The extrapolation rule is called with the batch slice
    of the coefficients corresponding to the evaluated point.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, EvaluateBatchedExtrapolation)
{
    // Number of batch points.
    IdxRange<GridBatch> const batch_idx_range(Idx<GridBatch>(0), IdxStep<GridBatch>(2));

    // Batched interpolation coefficients: each batch slice is the coefficients of the fixture
    // scaled by the batch index + 1 (the spline representation is linear in the coefficients).
    MultipatchType<IdxRangeBatchedSplineCoeffOnPatch, Patch1, Patch2> batched_spline_idx_ranges(
            IdxRangeBatchedSplineCoeffOnPatch<Patch1>(batch_idx_range, spline_idx_range_rtheta1),
            IdxRangeBatchedSplineCoeffOnPatch<Patch2>(batch_idx_range, spline_idx_range_rtheta2));
    MultipatchDFieldMem<MultipatchIdxRangeBatchedBS> batched_coeffs_alloc(
            batched_spline_idx_ranges);
    fill_batched_spline_coeffs<
            Patch1>(batched_coeffs_alloc.get<Patch1>(), get_const_field(function_1_coef));
    fill_batched_spline_coeffs<
            Patch2>(batched_coeffs_alloc.get<Patch2>(), get_const_field(function_2_coef));

    // --- collection
    MultipatchDConstField<MultipatchIdxRangeBatchedBS> const batched_splines(
            get_const_field(batched_coeffs_alloc));

    // Definition of InterpolationEvaluator2DCollection
    PatchLocator<DeviceExecSpace> const
            patch_locator(all_idx_ranges, to_physical_mapping, to_logical_mapping);
    ConstantExtrapolationRuleOnion<PatchLocator<DeviceExecSpace>>
            extrapolation_rule(r1_min, r2_max);
    MultipatchSplineRThetaInterpolation<DeviceExecSpace> const
            interpolator(all_idx_ranges, patch_locator, extrapolation_rule);

    // Coordinates on a small mesh of each patch: a point located on the Patch1 (r = 0.5)
    // and a point outside of the domain (r = 2.3).
    // --- patch 1
    Patch1::IdxRange1 const idx_range_r_1(Idx<GridR<1>>(0), Patch1::IdxStep1(2));
    Patch1::IdxRange2 const idx_range_theta_1(Idx<GridTheta<1>>(0), Patch1::IdxStep2(1));
    Patch1::IdxRange12 const idx_range_coords_1(idx_range_r_1, idx_range_theta_1);

    // --- patch 2
    Patch2::IdxRange1 const idx_range_r_2(Idx<GridR<2>>(0), Patch2::IdxStep1(2));
    Patch2::IdxRange2 const idx_range_theta_2(Idx<GridTheta<2>>(0), Patch2::IdxStep2(1));
    Patch2::IdxRange12 const idx_range_coords_2(idx_range_r_2, idx_range_theta_2);

    MultipatchType<IdxRangeOnPatch, Patch1, Patch2>
            idx_range_coords(idx_range_coords_1, idx_range_coords_2);
    MultipatchFieldMem<Coord<R, Theta>, MultipatchIdxRange> eval_points_alloc(idx_range_coords);
    Field<Patch1::Coord12, Patch1::IdxRange12> eval_points_1 = eval_points_alloc.get<Patch1>();
    Field<Patch2::Coord12, Patch2::IdxRange12> eval_points_2 = eval_points_alloc.get<Patch2>();

    set_eval_points_inside_and_outside<Patch1>(eval_points_1, 0.5, 2.3);
    set_eval_points_inside_and_outside<Patch2>(eval_points_2, 0.5, 2.3);

    // --- collection
    MultipatchConstField<Coord<R, Theta>, MultipatchIdxRange> const eval_points(
            get_const_field(eval_points_alloc));

    // Batched evaluated values on the same meshes.
    MultipatchType<IdxRangeBatchedOnPatch, Patch1, Patch2> batched_idx_range_evals(
            IdxRangeBatchedOnPatch<Patch1>(batch_idx_range, idx_range_coords_1),
            IdxRangeBatchedOnPatch<Patch2>(batch_idx_range, idx_range_coords_2));
    MultipatchDFieldMem<MultipatchIdxRangeBatched> eval_functions_alloc(batched_idx_range_evals);
    MultipatchDField<MultipatchIdxRangeBatched> const eval_functions(eval_functions_alloc);

    // Evaluate the functions at the evaluation points. The point outside of the domain
    // activates the extrapolation rule on the batch slice of the coefficients.
    interpolator.get_evaluator()(eval_functions, eval_points, batched_splines);

    // Check the evaluated values: each batch slice must match the evaluation of the
    // corresponding batch slice of the coefficients, the point outside of the domain being
    // evaluated with a constant extrapolation at r2_max.
    BatchedConstSplineCoeffOnPatch<Patch1> const batched_coeffs_1_const
            = batched_splines.get<Patch1>();
    BatchedConstSplineCoeffOnPatch<Patch2> const batched_coeffs_2_const
            = batched_splines.get<Patch2>();
    ddc::ConstantExtrapolationRule<R> const rule_max(r2_max);

    // Expected values on the meshes of the patches.
    MultipatchType<IdxRangeOnPatch, Patch1, Patch2>
            idx_range_expecteds(idx_range_coords_1, idx_range_coords_2);
    MultipatchDFieldMem<MultipatchIdxRange> expected_alloc(idx_range_expecteds);
    DField<Patch1::IdxRange12> expected_1 = expected_alloc.get<Patch1>();
    DField<Patch2::IdxRange12> expected_2 = expected_alloc.get<Patch2>();

    for (Idx<GridBatch> const batch : batch_idx_range) {
        // --- expected values on the mesh of the patch 1
        fill_expected_extrapolation_values<Patch1>(
                eval_points_1,
                expected_1,
                batch,
                evaluator_1,
                batched_coeffs_1_const,
                rule_max,
                batched_coeffs_2_const,
                r1_max,
                r2_max);

        // --- expected values on the mesh of the patch 2 (same coordinates)
        fill_expected_extrapolation_values<Patch2>(
                eval_points_2,
                expected_2,
                batch,
                evaluator_1,
                batched_coeffs_1_const,
                rule_max,
                batched_coeffs_2_const,
                r1_max,
                r2_max);

        // --- compare the batch slices of the collection output with the expected values
        EXPECT_LE(
                error_norm_inf(
                        Kokkos::DefaultExecutionSpace(),
                        get_const_field(eval_functions.get<Patch1>()[batch]),
                        get_const_field(expected_1)),
                1e-12);
        EXPECT_LE(
                error_norm_inf(
                        Kokkos::DefaultExecutionSpace(),
                        get_const_field(eval_functions.get<Patch2>()[batch]),
                        get_const_field(expected_2)),
                1e-12);
    }
}


/* -----------------------------------------------------------------------------------------------
    Test operator() and deriv() for a batched DerivField and fields of coordinates. The
    interpolation coefficients carry a batch dimension, each batch slice being the coefficients
    of the fixture scaled by the batch index + 1, and the coordinates are shared by all the
    batch points.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionTest, EvaluateBatchedDerivFieldOnCoordField)
{
    // Number of batch points.
    IdxRange<GridBatch> const batch_idx_range(Idx<GridBatch>(0), IdxStep<GridBatch>(2));

    // Batched interpolation coefficients: each batch slice is the coefficients of the fixture
    // scaled by the batch index + 1 (the spline representation is linear in the coefficients).
    MultipatchType<IdxRangeBatchedSplineCoeffOnPatch, Patch1, Patch2> batched_spline_idx_ranges(
            IdxRangeBatchedSplineCoeffOnPatch<Patch1>(batch_idx_range, spline_idx_range_rtheta1),
            IdxRangeBatchedSplineCoeffOnPatch<Patch2>(batch_idx_range, spline_idx_range_rtheta2));
    MultipatchDFieldMem<MultipatchIdxRangeBatchedBS> batched_coeffs_alloc(
            batched_spline_idx_ranges);
    fill_batched_spline_coeffs<
            Patch1>(batched_coeffs_alloc.get<Patch1>(), get_const_field(function_1_coef));
    fill_batched_spline_coeffs<
            Patch2>(batched_coeffs_alloc.get<Patch2>(), get_const_field(function_2_coef));

    // --- collection
    MultipatchDConstField<MultipatchIdxRangeBatchedBS> const batched_splines(
            get_const_field(batched_coeffs_alloc));

    // Coordinates on the meshes of the patches (shared by all the batch points).
    MultipatchType<IdxRangeOnPatch, Patch1, Patch2>
            idx_range_evals(idx_range_eval_rtheta1, idx_range_eval_rtheta2);
    MultipatchFieldMem<Coord<R, Theta>, MultipatchIdxRange> eval_points_alloc(idx_range_evals);
    Field<Patch1::Coord12, Patch1::IdxRange12> eval_points_1 = eval_points_alloc.get<Patch1>();
    Field<Patch2::Coord12, Patch2::IdxRange12> eval_points_2 = eval_points_alloc.get<Patch2>();

    set_eval_points_2D<Patch1::Grid1, Patch1::Grid2>(eval_points_1);
    set_eval_points_2D<Patch2::Grid1, Patch2::Grid2>(eval_points_2);

    // --- collection
    MultipatchConstField<Coord<R, Theta>, MultipatchIdxRange> const eval_points(
            get_const_field(eval_points_alloc));

    // Batched values and derivatives on the meshes of the patches.
    MultipatchType<IdxRangeBatchedOnPatch, Patch1, Patch2> idx_range_batched_evals(
            IdxRangeBatchedOnPatch<Patch1>(batch_idx_range, idx_range_eval_rtheta1),
            IdxRangeBatchedOnPatch<Patch2>(batch_idx_range, idx_range_eval_rtheta2));
    MultipatchDDerivFieldMem<MultipatchIdxRangeBatchedDeriv, 1> eval_functions_and_derivs_alloc(
            idx_range_batched_evals);
    MultipatchDDerivField<MultipatchIdxRangeBatchedDeriv> eval_functions_and_derivs(
            eval_functions_and_derivs_alloc);

    // Definition of InterpolationEvaluator2DCollection
    PatchLocator<DeviceExecSpace> const
            patch_locator(all_idx_ranges, to_physical_mapping, to_logical_mapping);
    ConstantExtrapolationRuleOnion<PatchLocator<DeviceExecSpace>>
            extrapolation_rule(r1_min, r2_max);
    MultipatchSplineRThetaInterpolation<DeviceExecSpace> const
            interpolator(all_idx_ranges, patch_locator, extrapolation_rule);
    MultipatchSplineRThetaEvaluator<DeviceExecSpace> const& evaluators
            = interpolator.get_evaluator();

    // Derivative orders.
    Idx<ddc::Deriv<R>> d_r(1);
    Idx<ddc::Deriv<Theta>> d_theta(0);
    Idx<ddc::Deriv<R>, ddc::Deriv<Theta>> d_r_d_theta(1, 1);

    // Evaluate the functions and their derivatives at the evaluation points.
    evaluators(eval_functions_and_derivs, eval_points, batched_splines);
    evaluators.deriv(d_r, eval_functions_and_derivs, eval_points, batched_splines);
    evaluators.deriv(d_theta, eval_functions_and_derivs, eval_points, batched_splines);
    evaluators.deriv(d_r_d_theta, eval_functions_and_derivs, eval_points, batched_splines);

    // Check the values: each batch slice must match the evaluation of the corresponding batch
    // slice of the coefficients.
    BatchedConstSplineCoeffOnPatch<Patch1> const batched_coeffs_1_const
            = batched_splines.get<Patch1>();
    BatchedConstSplineCoeffOnPatch<Patch2> const batched_coeffs_2_const
            = batched_splines.get<Patch2>();

    // The values component of the batched DerivField, copied into plain batched fields.
    MultipatchDFieldMem<MultipatchIdxRangeBatched> eval_values_alloc(idx_range_batched_evals);
    ddc::parallel_deepcopy(
            eval_values_alloc.get<Patch1>(),
            eval_functions_and_derivs.template get<Patch1>().get_values_field());
    ddc::parallel_deepcopy(
            eval_values_alloc.get<Patch2>(),
            eval_functions_and_derivs.template get<Patch2>().get_values_field());
    MultipatchDField<MultipatchIdxRangeBatched> const eval_values(eval_values_alloc);

    // Expected values on the meshes of the patches.
    MultipatchDFieldMem<MultipatchIdxRange> expected_alloc(idx_range_evals);
    DField<Patch1::IdxRange12> expected_1 = expected_alloc.get<Patch1>();
    DField<Patch2::IdxRange12> expected_2 = expected_alloc.get<Patch2>();

    for (Idx<GridBatch> const batch : batch_idx_range) {
        evaluator_1(expected_1, get_const_field(eval_points_1), batched_coeffs_1_const[batch]);
        evaluator_2(expected_2, get_const_field(eval_points_2), batched_coeffs_2_const[batch]);

        // --- compare the batch slices of the values with the expected values
        EXPECT_LE(
                error_norm_inf(
                        Kokkos::DefaultExecutionSpace(),
                        get_const_field(eval_values.get<Patch1>()[batch]),
                        get_const_field(expected_1)),
                1e-12);
        EXPECT_LE(
                error_norm_inf(
                        Kokkos::DefaultExecutionSpace(),
                        get_const_field(eval_values.get<Patch2>()[batch]),
                        get_const_field(expected_2)),
                1e-12);
    }

    // Check the derivatives on the edge lines of each dimension.
    // --- derivatives along the first dimension
    check_batched_deriv_match<Patch1, typename Patch1::Grid1>(
            d_r,
            batch_idx_range,
            idx_range_eval_rtheta1,
            eval_functions_and_derivs.template get<Patch1>(),
            evaluator_1,
            batched_coeffs_1_const);
    check_batched_deriv_match<Patch2, typename Patch2::Grid1>(
            d_r,
            batch_idx_range,
            idx_range_eval_rtheta2,
            eval_functions_and_derivs.template get<Patch2>(),
            evaluator_2,
            batched_coeffs_2_const);

    // --- derivatives along the second dimension
    check_batched_deriv_match<Patch1, typename Patch1::Grid2>(
            d_theta,
            batch_idx_range,
            idx_range_eval_rtheta1,
            eval_functions_and_derivs.template get<Patch1>(),
            evaluator_1,
            batched_coeffs_1_const);
    check_batched_deriv_match<Patch2, typename Patch2::Grid2>(
            d_theta,
            batch_idx_range,
            idx_range_eval_rtheta2,
            eval_functions_and_derivs.template get<Patch2>(),
            evaluator_2,
            batched_coeffs_2_const);

    // --- cross-derivatives on the corners
    check_batched_cross_deriv_match<Patch1>(
            d_r_d_theta,
            batch_idx_range,
            idx_range_eval_rtheta1,
            eval_functions_and_derivs.template get<Patch1>(),
            evaluator_1,
            batched_coeffs_1_const);
    check_batched_cross_deriv_match<Patch2>(
            d_r_d_theta,
            batch_idx_range,
            idx_range_eval_rtheta2,
            eval_functions_and_derivs.template get<Patch2>(),
            evaluator_2,
            batched_coeffs_2_const);
}


/* -----------------------------------------------------------------------------------------------
    Test operator() for single coordinates with non-spline (Lagrange) evaluators.
    The coordinates are located on different patches, outside the periodic domain and
    outside the global domain.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionLagrangeTest, EvaluateOnSingleCoord)
{
    std::array<Coord<R, Theta>, 5> const eval_coords_array {
            Coord<R, Theta>(0.5, 0.0),
            Coord<R, Theta>(1.1, M_PI),
            Coord<R, Theta>(0.5, 3 / 2. * M_PI),
            Coord<R, Theta>(1.9, 4 * M_PI),
            Coord<R, Theta>(2.3, -M_PI)};

    Kokkos::View<Coord<R, Theta>*, Kokkos::DefaultExecutionSpace::memory_space>
            coords("coords", eval_coords_array.size());
    Kokkos::View<Coord<R, Theta>*, Kokkos::HostSpace>
            coords_host("coords_host", eval_coords_array.size());
    for (std::size_t i(0); i < eval_coords_array.size(); ++i) {
        coords_host(i) = eval_coords_array[i];
    }
    Kokkos::deep_copy(coords, coords_host);

    check_lagrange_on_single_coords(evaluators, evaluator_1, evaluator_2, coords, coeffs);
}


/* -----------------------------------------------------------------------------------------------
    Test operator() and deriv() for fields of coordinates with non-spline (Lagrange) evaluators.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionLagrangeTest, EvaluateOnCoordField)
{
    // Evaluation points
    Patch1::IdxRange12 const idx_range_eval_1(
            Patch1::IdxRange1(idx_range_rtheta1).remove_last(Patch1::IdxStep1(1)),
            Patch1::IdxRange2(idx_range_rtheta1));
    Patch2::IdxRange12 const idx_range_eval_2(
            Patch2::IdxRange1(idx_range_rtheta2).remove_last(Patch2::IdxStep1(1)),
            Patch2::IdxRange2(idx_range_rtheta2));

    MultipatchType<IdxRangeOnPatch, Patch1, Patch2> idx_range(idx_range_eval_1, idx_range_eval_2);

    MultipatchFieldMem<Coord<R, Theta>, MultipatchIdxRange> eval_points_alloc(idx_range);
    set_eval_points_2D<Patch1::Grid1, Patch1::Grid2>(eval_points_alloc.get<Patch1>());
    set_eval_points_2D<Patch2::Grid1, Patch2::Grid2>(eval_points_alloc.get<Patch2>());

    MultipatchConstField<Coord<R, Theta>, MultipatchIdxRange> const eval_points
            = get_const_field(eval_points_alloc);

    // Values
    check_lagrange_on_coord_field(
            Idx<>(),
            evaluators,
            evaluator_1,
            evaluator_2,
            eval_points,
            coeffs);

    // Derivatives
    check_lagrange_on_coord_field(
            Idx<ddc::Deriv<R>>(1),
            evaluators,
            evaluator_1,
            evaluator_2,
            eval_points,
            coeffs);
    check_lagrange_on_coord_field(
            Idx<ddc::Deriv<Theta>>(2),
            evaluators,
            evaluator_1,
            evaluator_2,
            eval_points,
            coeffs);
    check_lagrange_on_coord_field(
            Idx<ddc::Deriv<R>, ddc::Deriv<Theta>>(1, 1),
            evaluators,
            evaluator_1,
            evaluator_2,
            eval_points,
            coeffs);
}


/* -----------------------------------------------------------------------------------------------
    Test operator() and deriv() for fields of coordinates on batched domains with non-spline
    (Lagrange) evaluators. The values and the interpolation coefficients carry a batch
    dimension, the coordinates being shared by all the batch points.
    --------------------------------------------------------------------------------------------*/
TEST_F(InterpolationEvaluator2DCollectionLagrangeTest, EvaluateBatchedOnCoordField)
{
    // Number of batch points.
    IdxRange<GridBatch> const batch_idx_range(Idx<GridBatch>(0), IdxStep<GridBatch>(2));

    // Batched values on the interpolation mesh of each patch, each batch slice being the
    // function interpolated on the patch scaled by the batch index + 1.
    MultipatchType<IdxRangeBatchedOnPatch, Patch1, Patch2> batched_idx_range_rtheta(
            IdxRangeBatchedOnPatch<Patch1>(batch_idx_range, idx_range_rtheta1),
            IdxRangeBatchedOnPatch<Patch2>(batch_idx_range, idx_range_rtheta2));
    MultipatchDFieldMem<MultipatchIdxRangeBatched> batched_values_alloc(batched_idx_range_rtheta);
    set_batched_function_values(batched_values_alloc.get<Patch1>(), 1);
    set_batched_function_values(batched_values_alloc.get<Patch2>(), 2);

    // Batched Lagrange interpolation coefficients, built with the Lagrange builders.
    LagrangeBuilderRTheta<Patch1> const builder_1;
    LagrangeBuilderRTheta<Patch2> const builder_2;
    LagrangeBuilderCollection const builder_collection(builder_1, builder_2);

    // --- collection
    MultipatchType<IdxRangeBatchedLagCoeffOnPatch, Patch1, Patch2> batched_coeffs_idx_ranges(
            builder_collection.batched_basis_idx_ranges(batched_idx_range_rtheta));
    MultipatchDFieldMem<MultipatchIdxRangeBatchedL> batched_coeffs_alloc(batched_coeffs_idx_ranges);
    builder_collection(get_field(batched_coeffs_alloc), get_const_field(batched_values_alloc));
    MultipatchDConstField<MultipatchIdxRangeBatchedL> const batched_coeffs(
            get_const_field(batched_coeffs_alloc));

    // Definition of InterpolationEvaluator2DCollection
    PatchLocator<DeviceExecSpace> const
            patch_locator(all_idx_ranges, to_physical_mapping, to_logical_mapping);
    NullExtrapolationRule const extrapolation_rule;
    LagrangeEvaluatorCollection const
            evaluators(evaluator_1, evaluator_2, patch_locator, extrapolation_rule);

    // Evaluation points, shared by all the batch points.
    Patch1::IdxRange12 const idx_range_eval_1(
            Patch1::IdxRange1(idx_range_rtheta1).remove_last(Patch1::IdxStep1(1)),
            Patch1::IdxRange2(idx_range_rtheta1));
    Patch2::IdxRange12 const idx_range_eval_2(
            Patch2::IdxRange1(idx_range_rtheta2).remove_last(Patch2::IdxStep1(1)),
            Patch2::IdxRange2(idx_range_rtheta2));

    MultipatchType<IdxRangeOnPatch, Patch1, Patch2>
            idx_range_evals(idx_range_eval_1, idx_range_eval_2);
    MultipatchFieldMem<Coord<R, Theta>, MultipatchIdxRange> eval_points_alloc(idx_range_evals);
    set_eval_points_2D<Patch1::Grid1, Patch1::Grid2>(eval_points_alloc.get<Patch1>());
    set_eval_points_2D<Patch2::Grid1, Patch2::Grid2>(eval_points_alloc.get<Patch2>());

    MultipatchField<Coord<R, Theta>, MultipatchIdxRange> const eval_points(eval_points_alloc);

    // Values
    check_batched_on_coord_field(
            Idx<>(),
            evaluators,
            evaluator_1,
            evaluator_2,
            batch_idx_range,
            get_const_field(eval_points),
            batched_coeffs,
            1e-12);

    // Derivatives
    check_batched_on_coord_field(
            Idx<ddc::Deriv<R>>(1),
            evaluators,
            evaluator_1,
            evaluator_2,
            batch_idx_range,
            get_const_field(eval_points),
            batched_coeffs,
            1e-12);
    check_batched_on_coord_field(
            Idx<ddc::Deriv<Theta>>(2),
            evaluators,
            evaluator_1,
            evaluator_2,
            batch_idx_range,
            get_const_field(eval_points),
            batched_coeffs,
            1e-12);
    check_batched_on_coord_field(
            Idx<ddc::Deriv<R>, ddc::Deriv<Theta>>(1, 1),
            evaluators,
            evaluator_1,
            evaluator_2,
            batch_idx_range,
            get_const_field(eval_points),
            batched_coeffs,
            1e-12);
}
