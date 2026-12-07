// SPDX-License-Identifier: MIT
#include <ddc/ddc.hpp>
#include <ddc/kernels/splines.hpp>

#include <gtest/gtest.h>

#if defined(UNIFORM_MESH)
#include "2patches_2d_onion_shape_uniform.hpp"
#else
#include "2patches_2d_onion_shape_non_uniform.hpp"
#endif
#include "../../test_utils.hpp"

#include "ddc_alias_inline_functions.hpp"
#include "ddc_helper.hpp"
#include "global_2d_onion_shape_non_uniform.hpp"
#include "interface.hpp"
#include "interface_derivative_coefficients.hpp"
#include "interface_derivatives_test_utils.hpp"
#include "mesh_builder.hpp"
#include "non_uniform_interpolation_points.hpp"


/*
    Test: 
    * Interpolation with Hermite boundary conditions. 
        * Non-uniform per patch case => test the recursive formula. 
        * Uniform per patch case => test the explicit formula. 
        * Exact formula for 30, 20, 25, 10 and 5 cells. 
        * Approximation formula for 30, 20, 25, 10 and 5 cells. 

    * Interpolation points as closure condition. 
        * Non-uniform per patch case => test the recursive formula. 
        * Exact formula 5|10 cells (we only need to test the boundaries). 
    
    * Different connections between the patches: 
        * Interface East 1 | West 2.  
        * Interface East 1 | East 2.  
        * Interface West 1 | East 2.  
        * Interface West 1 | West 2.  
        * Interface East 1 | South 2.  
*/

namespace {
#if defined(UNIFORM_MESH)
using namespace onion_shape_uniform_2d_2patches;
#else
using namespace onion_shape_non_uniform_2d_2patches;
#endif
using namespace onion_shape_non_uniform_2d_global;


using HostExecSpace = Kokkos::DefaultHostExecutionSpace;
using DeviceExecSpace = Kokkos::DefaultExecutionSpace;


// Rename edge structures for a better readability in the TEST names.
struct EastEdge1 : EastEdge<1>
{
};
struct WestEdge1 : WestEdge<1>
{
};
struct EastEdge2 : EastEdge<2>
{
};
struct WestEdge2 : WestEdge<2>
{
};
struct SouthEdge2 : SouthEdge<2>
{
};

// Rename continuous dimensions of Patch2 to avoid confusion with East1|South2 connection.
using Eta = R;
using Xi = Theta;


// Interpolation points type for the 2 patches
// --- patch 1
template <ddc::SplineBuilderClosure SplineBuilderClosureR>
using SplineInterpPointsR1 = ddcHelper::NonUniformInterpolationPoints<
        BSplinesR<1>,
        SplineBuilderClosureR,
        ddc::SplineBuilderClosure::HERMITE>;
using SplineInterpPointsTheta1 = ddc::KnotsAsInterpolationPoints<
        BSplinesTheta<1>,
        ddc::SplineBuilderClosure::PERIODIC,
        ddc::SplineBuilderClosure::PERIODIC>;

// --- patch 2
template <ddc::SplineBuilderClosure SplineBuilderClosureR>
using SplineInterpPointsEta2 = ddcHelper::NonUniformInterpolationPoints<
        BSplinesR<2>,
        ddc::SplineBuilderClosure::HERMITE,
        SplineBuilderClosureR>;
using SplineInterpPointsXi2 = ddc::KnotsAsInterpolationPoints<
        BSplinesTheta<2>,
        ddc::SplineBuilderClosure::PERIODIC,
        ddc::SplineBuilderClosure::PERIODIC>;


// Interpolation points type for the equivalent global spline.
template <ddc::SplineBuilderClosure SplineBuilderClosureR>
using SplineInterpPointsRg = ddcHelper::
        NonUniformInterpolationPoints<BSplinesRg, SplineBuilderClosureR, SplineBuilderClosureR>;
using SplineInterpPointsThetag = ddcHelper::NonUniformInterpolationPoints<
        BSplinesThetag,
        ddc::SplineBuilderClosure::PERIODIC,
        ddc::SplineBuilderClosure::PERIODIC>;


// Operators on the equivalent global spline
template <ddc::SplineBuilderClosure SplineBuilderClosureR>
using SplineRThetagBuilder = ddc::SplineBuilder2D<
        HostExecSpace,
        typename HostExecSpace::memory_space,
        BSplinesRg,
        BSplinesThetag,
        GridRg,
        GridThetag,
        SplineBuilderClosureR,
        SplineBuilderClosureR,
        ddc::SplineBuilderClosure::PERIODIC,
        ddc::SplineBuilderClosure::PERIODIC,
        ddc::SplineSolver::LAPACK>;

using SplineRThetagEvaluator = ddc::SplineEvaluatorND<
        HostExecSpace,
        typename HostExecSpace::memory_space,
        ddc::TypeSeq<BSplinesRg, BSplinesThetag>,
        ddc::TypeSeq<GridRg, GridThetag>,
        ddc::TypeSeq<
                ddc::ConstantExtrapolationRule<Rg>,
                ddc::ConstantExtrapolationRule<Rg>,
                ddc::PeriodicExtrapolationRule<Thetag>,
                ddc::PeriodicExtrapolationRule<Thetag>>>;



/// @brief Initialise the function with f(r,theta) = r(3-r)sin(theta).
template <class Grid1, class Grid2, class ExecSpace = DeviceExecSpace>
void initialise_2D_function(
        DField<IdxRange<Grid1, Grid2>, typename Kokkos::layout_right, typename ExecSpace::memory>
                function)
{
    const std::source_location location = std::source_location::current();
    ddc::parallel_for_each(
            location.function_name(),
            ExecSpace(),
            get_idx_range(function),
            KOKKOS_LAMBDA(Idx<Grid1, Grid2> idx) {
                // Get the coordinate on the equivalent global mesh.
                double const rg = ddc::coordinate(Idx<Grid1>(idx));
                double const thetag = ddc::coordinate(Idx<Grid2>(idx));
                function(idx) = rg * (3. - rg) * Kokkos::sin(thetag);
            });
}

/// @brief Initialise the function with f(r,theta) = r(3-r)sin(theta).
template <class Grid1, class Grid2, bool is_deriv>
void initialise_2D_function_reversed(
        DField<IdxRange<Grid1, Grid2>> function,
        double r_min,
        double r_max,
        double theta_max)
{
    constexpr int sign = !is_deriv - is_deriv;
    const std::source_location location = std::source_location::current();
    ddc::parallel_for_each(
            location.function_name(),
            DeviceExecSpace(),
            get_idx_range(function),
            KOKKOS_LAMBDA(Idx<Grid1, Grid2> idx) {
                // Get the coordinate on the equivalent global mesh.
                double const rg = r_min + r_max - ddc::coordinate(Idx<Grid1>(idx));
                double const thetag = theta_max - ddc::coordinate(Idx<Grid2>(idx));
                function(idx) = sign * rg * (3. - rg) * Kokkos::sin(thetag);
            });
}

/// @brief Initialise the function with f(r,theta) = r(3-r)sin(theta).
template <class Grid1, class Grid2, bool is_deriv>
void initialise_2D_function_diff_dim(
        DField<IdxRange<Grid1, Grid2>> function,
        double r_min,
        double theta_max)
{
    constexpr int sign = !is_deriv - is_deriv;
    const std::source_location location = std::source_location::current();
    ddc::parallel_for_each(
            location.function_name(),
            DeviceExecSpace(),
            get_idx_range(function),
            KOKKOS_LAMBDA(Idx<Grid1, Grid2> idx) {
                // Get the coordinate on the equivalent global mesh.
                double const rg = r_min + ddc::coordinate(Idx<Grid2>(idx));
                double const thetag = theta_max - ddc::coordinate(Idx<Grid1>(idx));
                function(idx) = sign * rg * (3. - rg) * Kokkos::sin(thetag);
            });
}

/// @brief Initialise the derivatives with +/- 3*sin(theta).
void set_global_derivatives(
        host_t<DField<IdxRange<ddc::Deriv<Rg>, GridThetag>>> derivs_rgmin,
        host_t<DField<IdxRange<ddc::Deriv<Rg>, GridThetag>>> derivs_rgmax)
{
    const std::source_location location = std::source_location::current();
    ddc::parallel_for_each(
            location.function_name(),
            HostExecSpace(),
            IdxRange<GridThetag>(get_idx_range(derivs_rgmin)),
            KOKKOS_LAMBDA(Idx<GridThetag> const& idx_thetag) {
                derivs_rgmin(Idx<ddc::Deriv<Rg>>(1), idx_thetag)
                        = 3 * Kokkos::sin(ddc::coordinate(idx_thetag));
                derivs_rgmax(Idx<ddc::Deriv<Rg>>(1), idx_thetag)
                        = -3 * Kokkos::sin(ddc::coordinate(idx_thetag));
            });
}

/// @brief Set deriv_changed_sign = - deriv.
template <class Grid1, class Grid2>
void change_sign(
        DField<IdxRange<Grid1, Grid2>> deriv_changed_sign,
        DField<IdxRange<Grid1, Grid2>> deriv)
{
    const std::source_location location = std::source_location::current();
    ddc::parallel_for_each(
            location.function_name(),
            DeviceExecSpace(),
            get_idx_range(deriv),
            KOKKOS_LAMBDA(Idx<Grid1, Grid2> idx) { deriv_changed_sign(idx) = -deriv(idx); });
}


template <class T>
struct InterfaceDerivCoeffsFixture;

template <class InterpolationType, class Edge_Patch1, class Edge_Patch2>
struct InterfaceDerivCoeffsFixture<std::tuple<InterpolationType, Edge_Patch1, Edge_Patch2>>
    : public ::testing::Test
{
    // Get the parameters of the test: patch connection and interpolation type.
    using Interpolation = InterpolationType;
    static constexpr ddc::SplineBuilderClosure closure = InterpolationType::value;
    using Edge1 = Edge_Patch1;
    using Edge2 = Edge_Patch2;


    // DEFINE BOUNDARIES OF THE DOMAINS ----------------------------------------------------------
    // patch 1 -----------------------------------
    static constexpr Coord<R> r1_min
            = (std::is_same_v<Edge1, EastEdge1>) ? Coord<R>(-1.0) : Coord<R>(0.0);
    static constexpr Coord<R> r1_max = Coord<R>(1.0);
    // Select less cells for ddc::SplineBuilderClosure::GREVILLE to test the boundary.
    static constexpr IdxStep<GridR<1>> r1_ncells = (closure == ddc::SplineBuilderClosure::GREVILLE)
                                                           ? IdxStep<GridR<1>>(5)
                                                           : IdxStep<GridR<1>>(30);

    static constexpr Coord<Theta> theta1_min = Coord<Theta>(0.0);
    static constexpr Coord<Theta> theta1_max = Coord<Theta>(2 * M_PI);
    static constexpr IdxStep<GridTheta<1>> theta1_ncells = IdxStep<GridTheta<1>>(30);

    // patch 2 -----------------------------------
    // Exchange R and Theta values for a connection with SouthEdge2.
    static constexpr Coord<Eta> eta2_min
            = (std::is_same_v<Edge2, SouthEdge2>) ? Coord<Eta>(1.0 * 2 * M_PI) : Coord<Eta>(1.0);
    static constexpr Coord<R> eta2_max
            = (std::is_same_v<Edge2, SouthEdge2>) ? Coord<Eta>(2.0 * 2 * M_PI) : Coord<Eta>(2.0);
    // Select less cells for ddc::SplineBuilderClosure::GREVILLE to test the boundary.
    static constexpr IdxStep<GridR<2>> eta2_ncells
            = (closure == ddc::SplineBuilderClosure::GREVILLE) ? IdxStep<GridR<2>>(5)
                                                               : IdxStep<GridR<2>>(30);

    // Exchange R and Theta values for a connection with SouthEdge2.
    static constexpr Coord<Theta> xi2_min = Coord<Xi>(0.0);
    static constexpr Coord<Theta> xi2_max
            = (std::is_same_v<Edge2, SouthEdge2>) ? Coord<Xi>(1.0) : Coord<Xi>(2 * M_PI);
    static constexpr IdxStep<GridTheta<2>> xi2_ncells = IdxStep<GridTheta<2>>(30);


    // global ------------------------------------
    static constexpr Coord<Rg> rg_min = Coord<Rg> {double(r1_min)};
    static constexpr Coord<Rg> rg_max = Coord<Rg> {double(eta2_max)};

    static constexpr Coord<Thetag> thetag_min = Coord<Thetag>(0.0);
    static constexpr Coord<Thetag> thetag_max = Coord<Thetag>(2 * M_PI);
    static constexpr IdxStep<GridThetag> thetag_ncells = IdxStep<GridThetag>(30);


    // INITIALISE DOMAINS ------------------------------------------------------------------------
    static void SetUpTestSuite()
    {
        // Creating of meshes and supports .......................................................
        // Patch 1 ...............................................................................
        std::vector<Coord<R>> break_points_r1;
#if defined(UNIFORM_MESH)
        break_points_r1 = build_uniform_break_points(r1_min, r1_max, r1_ncells);
        ddc::init_discrete_space<BSplinesR<1>>(r1_min, r1_max, r1_ncells);
        ddc::init_discrete_space<BSplinesTheta<1>>(theta1_min, theta1_max, theta1_ncells);
#else
        break_points_r1 = build_random_non_uniform_break_points(r1_min, r1_max, r1_ncells);
        ddc::init_discrete_space<BSplinesR<1>>(break_points_r1);
        ddc::init_discrete_space<BSplinesTheta<1>>(
                build_uniform_break_points(theta1_min, theta1_max, theta1_ncells));
#endif

        std::vector<Coord<R>> interpolation_points_r1;
        if constexpr (closure == ddc::SplineBuilderClosure::GREVILLE) {
            // Add an interpolation point in the cell on the boundary of the equivalent global domain.
            // The other interpolation points are the break points.
            if constexpr (std::is_same_v<Edge1, EastEdge1>) {
                interpolation_points_r1 = get_interpolation_points_add_one_on_left(break_points_r1);
            } else if (std::is_same_v<Edge1, WestEdge1>) {
                interpolation_points_r1
                        = get_interpolation_points_add_one_on_right(break_points_r1);
            }
        } else if (closure == ddc::SplineBuilderClosure::HERMITE) {
            // Use the break points as interpolation points.
            interpolation_points_r1 = break_points_r1;
        }
        ddc::init_discrete_space<GridR<1>>(
                SplineInterpPointsR1<closure>::template get_sampling<GridR<1>>(
                        interpolation_points_r1));
        ddc::init_discrete_space<GridTheta<1>>(
                SplineInterpPointsTheta1::get_sampling<GridTheta<1>>());


        // Patch 2 ...............................................................................
        std::vector<Coord<R>> break_points_eta2;
        std::vector<Coord<Theta>> break_points_xi2;
#if defined(UNIFORM_MESH)
        break_points_eta2 = build_uniform_break_points(eta2_min, eta2_max, eta2_ncells);
        break_points_xi2 = build_uniform_break_points(xi2_min, xi2_max, xi2_ncells);
        ddc::init_discrete_space<BSplinesR<2>>(eta2_min, eta2_max, eta2_ncells);
        ddc::init_discrete_space<BSplinesTheta<2>>(xi2_min, xi2_max, xi2_ncells);
#else
        if constexpr (std::is_same_v<Edge2, SouthEdge2>) {
            // The break points have to match with the ones of the equivalent global domain.
            break_points_eta2 = build_uniform_break_points(eta2_min, eta2_max, eta2_ncells);
            break_points_xi2 = build_random_non_uniform_break_points(xi2_min, xi2_max, xi2_ncells);
        } else {
            break_points_eta2
                    = build_random_non_uniform_break_points(eta2_min, eta2_max, eta2_ncells);
            break_points_xi2 = build_uniform_break_points(xi2_min, xi2_max, xi2_ncells);
        }
        ddc::init_discrete_space<BSplinesR<2>>(break_points_eta2);
        ddc::init_discrete_space<BSplinesTheta<2>>(break_points_xi2);
#endif

        std::vector<Coord<R>> interpolation_points_eta2;
        std::vector<Coord<Theta>> interpolation_points_xi2;
        if constexpr (closure == ddc::SplineBuilderClosure::GREVILLE) {
            // Add an interpolation point in the cell on the boundary of the equivalent global domain.
            // The other interpolation points are the break points.
            if constexpr (std::is_same_v<Edge2, EastEdge2>) {
                interpolation_points_eta2
                        = get_interpolation_points_add_one_on_left(break_points_eta2);
                interpolation_points_xi2 = break_points_xi2;
            } else if (std::is_same_v<Edge2, WestEdge2>) {
                interpolation_points_eta2
                        = get_interpolation_points_add_one_on_right(break_points_eta2);
                interpolation_points_xi2 = break_points_xi2;
            } else if (std::is_same_v<Edge2, SouthEdge2>) {
                interpolation_points_xi2
                        = get_interpolation_points_add_one_on_right(break_points_xi2);
                interpolation_points_eta2 = break_points_eta2;
            }
        } else if (closure == ddc::SplineBuilderClosure::HERMITE) {
            // Use the break points as interpolation points.
            interpolation_points_eta2 = break_points_eta2;
            interpolation_points_xi2 = break_points_xi2;
        }
        ddc::init_discrete_space<GridR<2>>(
                SplineInterpPointsEta2<closure>::template get_sampling<GridR<2>>(
                        interpolation_points_eta2));
        ddc::init_discrete_space<GridTheta<2>>(SplineInterpPointsXi2::get_sampling<GridTheta<2>>());


        // Equivalent global domain ..............................................................
        std::vector<Coord<Rg>> break_points_rg;
        std::vector<Coord<Rg>> interpolation_points_rg;
        // --- fill in with points from patch 1
        if constexpr (std::is_same_v<Edge1, EastEdge1>) {
            // orientation global: ↑→  | local: ↑→
            break_points_r1.pop_back();
            interpolation_points_r1.pop_back();
            append(break_points_rg, break_points_r1);
            append(interpolation_points_rg, interpolation_points_r1);
        } else if (std::is_same_v<Edge1, WestEdge1>) {
            // orientation global: ↑→  | local: ←↓
            append_reverse(break_points_rg, break_points_r1);
            append_reverse(interpolation_points_rg, interpolation_points_r1);
            break_points_rg.pop_back();
            interpolation_points_rg.pop_back();
        }

        // --- fill in with points from patch 2
        if constexpr (std::is_same_v<Edge2, EastEdge2>) {
            // orientation global: ↑→  | local: ←↓
            append_reverse(break_points_rg, break_points_eta2);
            append_reverse(interpolation_points_rg, interpolation_points_eta2);
        } else if (std::is_same_v<Edge2, WestEdge2>) {
            // orientation global: ↑→  | local: ↑→
            append(break_points_rg, break_points_eta2);
            append(interpolation_points_rg, interpolation_points_eta2);
        } else if (std::is_same_v<Edge2, SouthEdge2>) {
            // orientation global: ↑→  | local: ↓→
            for (typename Patch2::Coord2 xi : break_points_xi2) {
                break_points_rg.push_back(Coord<Rg> {double(xi / xi2_max) + double(r1_max)});
            }
            for (typename Patch2::Coord2 xi : interpolation_points_xi2) {
                interpolation_points_rg.push_back(
                        Coord<Rg> {double(xi / xi2_max) + double(r1_max)});
            }
        }
        std::vector<Coord<Thetag>> break_points_thetag
                = build_uniform_break_points(thetag_min, thetag_max, thetag_ncells);
        std::vector<Coord<Thetag>> interpolation_points_thetag = break_points_thetag;
        interpolation_points_thetag.pop_back();

        ddc::init_discrete_space<BSplinesRg>(break_points_rg);
        ddc::init_discrete_space<BSplinesThetag>(break_points_thetag);

        ddc::init_discrete_space<GridRg>(
                SplineInterpPointsRg<closure>::template get_sampling<GridRg>(
                        interpolation_points_rg));
        ddc::init_discrete_space<GridThetag>(
                SplineInterpPointsThetag::get_sampling<GridThetag>(interpolation_points_thetag));
    }


    // DEFINE INDEX RANGES -----------------------------------------------------------------------
    using SplineInterpPoints_R1 = SplineInterpPointsR1<closure>;
    const typename Patch1::IdxRange1 idx_range_r1 =
            typename Patch1::IdxRange1(SplineInterpPoints_R1::template get_domain<GridR<1>>());
    const typename Patch1::IdxRange2 idx_range_theta1 =
            typename Patch1::IdxRange2(SplineInterpPointsTheta1::get_domain<GridTheta<1>>());
    const typename Patch1::IdxRange12 idx_range_rtheta1 =
            typename Patch1::IdxRange12(idx_range_r1, idx_range_theta1);

    using SplineInterpPoints_R2 = SplineInterpPointsEta2<closure>;
    const typename Patch2::IdxRange1 idx_range_eta2 =
            typename Patch2::IdxRange1(SplineInterpPoints_R2::template get_domain<GridR<2>>());
    const typename Patch2::IdxRange2 idx_range_xi2 =
            typename Patch2::IdxRange2(SplineInterpPointsXi2::get_domain<GridTheta<2>>());
    const typename Patch2::IdxRange12 idx_range_etaxi2 =
            typename Patch2::IdxRange12(idx_range_eta2, idx_range_xi2);

    using SplineInterpPoints_Rg = SplineInterpPointsRg<closure>;
    const IdxRange<GridRg> idx_range_r_g
            = IdxRange<GridRg>(SplineInterpPoints_Rg::template get_domain<GridRg>());
    const IdxRange<GridThetag> idx_range_theta_g
            = IdxRange<GridThetag>(SplineInterpPointsThetag::get_domain<GridThetag>());
    const IdxRange<GridRg, GridThetag> idx_range_rtheta_g
            = IdxRange<GridRg, GridThetag>(idx_range_r_g, idx_range_theta_g);


    // PATCH CONNECTION --------------------------------------------------------------------------
    static constexpr bool orientation_agree
            = ((std::is_same_v<Edge1, EastEdge1> && std::is_same_v<Edge2, WestEdge2>))
              || ((std::is_same_v<Edge1, WestEdge1> && std::is_same_v<Edge2, EastEdge2>));
    using Interface_1_2 = Interface<Edge1, Edge2, orientation_agree>;


    // TEST OPERATORS ----------------------------------------------------------------------------
    /**
     * @brief Check that the computed interface derivatives match with the equivalent global spline
     * derivatives for the exact formula. 
     * Check that error of the computed interface derivatives with respect to the equivalent global 
     * spline derivatives for the approximation are smaller than a given bound.
     * Test with different number of cells. 
     */
    void check_exact_and_approximation(
            int const n_cells,
            double const approximation_error_bound,
            DField<Patch1::IdxRange12> const& function_1,
            DField<Patch2::IdxRange12> const& function_2,
            SplineRThetagEvaluator const& evaluator_g,
            host_t<DField<IdxRange<BSplinesRg, BSplinesThetag>>> const& function_g_coef,
            EdgeTransformation<Interface_1_2> const& idx_convertor_12)
    {
        std::size_t n_points_1 = Kokkos::min(n_cells + 1, int(r1_ncells.value()));
        std::size_t n_points_2 = Kokkos::min(n_cells + 1, int(eta2_ncells.value()));
        // --- select the cells in patch 1
        Patch1::IdxRange1 reduced_idx_range_perp1;
        if constexpr (std::is_same_v<Edge1, EastEdge1>) {
            reduced_idx_range_perp1 = idx_range_r1.take_last(Patch1::IdxStep1(n_points_1));
        } else if (std::is_same_v<Edge1, WestEdge1>) {
            reduced_idx_range_perp1 = idx_range_r1.take_first(Patch1::IdxStep1(n_points_1));
        }

        // --- select the cells in patch 2
        using IdxRangePerp2 = std::conditional_t<
                std::is_same_v<Edge2, SouthEdge2>,
                Patch2::IdxRange2,
                Patch2::IdxRange1>;
        IdxRangePerp2 reduced_idx_range_perp2;
        if constexpr (std::is_same_v<Edge2, EastEdge2>) {
            reduced_idx_range_perp2 = idx_range_eta2.take_last(Patch2::IdxStep1(n_points_2));
        } else if constexpr (std::is_same_v<Edge2, WestEdge2>) {
            reduced_idx_range_perp2 = idx_range_eta2.take_first(Patch2::IdxStep1(n_points_2));
        } else if constexpr (std::is_same_v<Edge2, SouthEdge2>) {
            reduced_idx_range_perp2 = idx_range_xi2.take_first(Patch2::IdxStep2(n_points_2));
        }

        // Instantiation with the reduced index range.
        InterfaceDerivCoeffs<Interface_1_2> const
                deriv_coeffs(reduced_idx_range_perp1, reduced_idx_range_perp2);


        IdxRangePerp2 idx_range_perp2;
        if constexpr (std::is_same_v<Edge2, SouthEdge2>) {
            idx_range_perp2 = idx_range_xi2;
        } else {
            idx_range_perp2 = idx_range_eta2;
        }
        // Instantiation with the indicated number of chosen cells.
        InterfaceDerivCoeffs<Interface_1_2> const
                deriv_coeffs_approx(idx_range_r1, idx_range_perp2, n_cells);

        // Instantiation with the indicated number of chosen cells and 2D index ranges.
        InterfaceDerivCoeffs<Interface_1_2> const
                deriv_coeffs_approx_2D(idx_range_etaxi2, idx_range_rtheta1, n_cells);

        // Coefficients a and b
        double const coeff_deriv_patch_1 = deriv_coeffs.get_coeff_deriv_patch_1();
        double const coeff_deriv_patch_2 = deriv_coeffs.get_coeff_deriv_patch_2();

        // Compare get_coeff_deriv_patch_1/2 and get_coeff_deriv_on_patch<Patch1/2>.
        EXPECT_EQ(coeff_deriv_patch_1, deriv_coeffs.template get_coeff_deriv_on_patch<Patch1>());
        EXPECT_EQ(coeff_deriv_patch_2, deriv_coeffs.template get_coeff_deriv_on_patch<Patch2>());

        // Compare deriv_coeffs and deriv_coeffs_approx.
        EXPECT_NEAR(
                coeff_deriv_patch_1,
                deriv_coeffs_approx.template get_coeff_deriv_on_patch<Patch1>(),
                1e-12);
        EXPECT_NEAR(
                coeff_deriv_patch_2,
                deriv_coeffs_approx.template get_coeff_deriv_on_patch<Patch2>(),
                1e-12);

        // Compare deriv_coeffs and deriv_coeffs_approx_2D.
        EXPECT_NEAR(
                coeff_deriv_patch_1,
                deriv_coeffs_approx_2D.template get_coeff_deriv_on_patch<Patch1>(),
                1e-12);
        EXPECT_NEAR(
                coeff_deriv_patch_2,
                deriv_coeffs_approx_2D.template get_coeff_deriv_on_patch<Patch2>(),
                1e-12);


        using IdxPar2
                = std::conditional_t<std::is_same_v<Edge2, SouthEdge2>, Patch2::Idx1, Patch2::Idx2>;

        ddc::host_for_each(idx_range_theta1, [&](Patch1::Idx2 const& idx_par_1) {
            IdxPar2 idx_par_2 = idx_convertor_12(idx_par_1);

            // Coordinates to evaluate the derivative of the equivalent global spline.
            // --- coordinate of the boundary on the patch 1 (left of the interface)
            double coord_theta;
            Coord<Rg, Thetag> interface_minus_coord;
            if constexpr (std::is_same_v<Edge1, EastEdge1>) {
                coord_theta = double(ddc::coordinate(idx_par_1));
                interface_minus_coord = Coord<Rg, Thetag>(
                        double(ddc::coordinate(reduced_idx_range_perp1.front())),
                        coord_theta);
            } else if (std::is_same_v<Edge1, WestEdge1>) {
                coord_theta = double(theta1_max - ddc::coordinate(idx_par_1));
                interface_minus_coord = Coord<Rg, Thetag>(
                        double(r1_max - ddc::coordinate(reduced_idx_range_perp1.back())),
                        coord_theta);
            }

            // --- coordinate at the interface
            Coord<Rg, Thetag> interface_coord(double(r1_max), coord_theta);

            // --- coordinate of the boundary on the patch 2 (right of the interface)
            Coord<Rg, Thetag> interface_plus_coord;
            if constexpr (std::is_same_v<Edge2, EastEdge2>) {
                interface_plus_coord = Coord<Rg, Thetag>(
                        double(eta2_max - ddc::coordinate(reduced_idx_range_perp2.front())
                               + r1_max),
                        coord_theta);
            } else if (std::is_same_v<Edge2, WestEdge2>) {
                interface_plus_coord = Coord<Rg, Thetag>(
                        double(ddc::coordinate(reduced_idx_range_perp2.back())),
                        coord_theta);
            } else if (std::is_same_v<Edge2, SouthEdge2>) {
                interface_plus_coord = Coord<Rg, Thetag>(
                        double(ddc::coordinate(reduced_idx_range_perp2.back()) / xi2_max)
                                + double(r1_max),
                        coord_theta);
            }

            // Coefficient c (or the approximation of the interface derivative)
            double deriv_interface_approx = deriv_coeffs.get_approx_deriv(
                    get_const_field(function_1[idx_par_1][reduced_idx_range_perp1]),
                    get_const_field(function_2[idx_par_2][reduced_idx_range_perp2]));

            // Compare deriv_coeffs and deriv_coeffs_approx.
            EXPECT_NEAR(
                    deriv_interface_approx,
                    deriv_coeffs_approx.get_approx_deriv(
                            get_const_field(function_1[idx_par_1]),
                            get_const_field(function_2[idx_par_2])),
                    1e-12);

            // Compare deriv_coeffs and deriv_coeffs_approx_2D.
            EXPECT_NEAR(
                    deriv_interface_approx,
                    deriv_coeffs_approx_2D.get_approx_deriv(
                            get_const_field(function_1[idx_par_1]),
                            get_const_field(function_2[idx_par_2])),
                    1e-12);

            Idx<ddc::Deriv<Rg>> idx_dr(1);
            double global_deriv
                    = evaluator_g.deriv(idx_dr, interface_coord, get_const_field(function_g_coef));

            // Exact formula ---------------------------------------------------------------------
            /* The exact interface derivative is the approximated derivative + the contributions
               of the derivatives on the other boundaries of the patches. 
            */
            double const deriv_bound_patch_1 = evaluator_g
                                                       .deriv(idx_dr,
                                                              interface_minus_coord,
                                                              get_const_field(function_g_coef));
            double const deriv_bound_patch_2 = evaluator_g
                                                       .deriv(idx_dr,
                                                              interface_plus_coord,
                                                              get_const_field(function_g_coef));
            double const local_deriv = deriv_interface_approx
                                       + coeff_deriv_patch_1 * deriv_bound_patch_1
                                       + coeff_deriv_patch_2 * deriv_bound_patch_2;
            EXPECT_NEAR(local_deriv, global_deriv, 1e-12);

            // Approximation ---------------------------------------------------------------------
            EXPECT_NEAR(deriv_interface_approx, global_deriv, approximation_error_bound);
        });
    };
};

} // end namespace


// Tuple of all the combinations of parameters we want to test.
template <typename... input_t>
using tuple_cat_t = decltype(std::tuple_cat(std::declval<input_t>()...));

using Cases = tuple_to_types_t<tuple_cat_t<
        cartesian_product_t<
                std::tuple<
                        std::integral_constant<
                                ddc::SplineBuilderClosure,
                                ddc::SplineBuilderClosure::HERMITE>
#if defined(NON_UNIFORM_MESH)
                        /*
                            Test with additional interpolation points as closure.
                            They are not especially Greville points. 
                            The mesh cannot be uniform to use the additional interpolation 
                            points as closure. 
                        */
                        ,
                        std::integral_constant<
                                ddc::SplineBuilderClosure,
                                ddc::SplineBuilderClosure::GREVILLE>
#endif
                        >,
                std::tuple<EastEdge1, WestEdge1>,
                std::tuple<EastEdge2, WestEdge2>>,
        std::tuple<std::tuple<
                std::integral_constant<
                        ddc::SplineBuilderClosure,
                        ddc::SplineBuilderClosure::HERMITE>,
                EastEdge1,
                SouthEdge2>>>>;


TYPED_TEST_SUITE(InterfaceDerivCoeffsFixture, Cases);



// Check that the local grids and the equivalent global grid match together.
TYPED_TEST(InterfaceDerivCoeffsFixture, InterpolationPointsCheck)
{
    // Get parameters of the test.
    constexpr ddc::SplineBuilderClosure closure = TestFixture::closure;
    using Edge1 = typename TestFixture::Edge1;
    using Edge2 = typename TestFixture::Edge2;

    // --- Check with the patch 1 ----------------------------------------------------------------
    if constexpr (std::is_same_v<Edge1, EastEdge1>) {
        // Orientation first patch:   ↑→
        // Orientation global domain: ↑→
        ddc::host_for_each(TestFixture::idx_range_rtheta1, [&](Patch1::Idx12 const& idx) {
            Patch1::IdxStep1 idx_r(Patch1::Idx1(idx) - TestFixture::idx_range_r1.front());
            Patch1::IdxStep2 idx_theta(Patch1::Idx2(idx) - TestFixture::idx_range_theta1.front());
            Idx<GridRg, GridThetag> idx_g(idx_r.value(), idx_theta.value());
            EXPECT_NEAR(
                    ddc::coordinate(Patch1::Idx1(idx)),
                    ddc::coordinate(Idx<GridRg>(idx_g)),
                    1e-15);
            EXPECT_NEAR(
                    ddc::coordinate(Patch1::Idx2(idx)),
                    ddc::coordinate(Idx<GridThetag>(idx_g)),
                    1e-15);
        });
    } else if (std::is_same_v<Edge1, WestEdge1>) {
        // Orientation first patch:   ←↓
        // Orientation global domain: ↑→
        ddc::host_for_each(TestFixture::idx_range_rtheta1, [&](Patch1::Idx12 const& idx) {
            Patch1::IdxStep1 idx_r(Patch1::Idx1(idx) - TestFixture::idx_range_r1.front());
            Patch1::IdxStep2 idx_theta(Patch1::Idx2(idx) - TestFixture::idx_range_theta1.front());
            Idx<GridRg, GridThetag> idx_g;
            if constexpr (closure == ddc::SplineBuilderClosure::GREVILLE) {
                idx_g = Idx<GridRg, GridThetag>(
                        TestFixture::r1_ncells.value() + 1 - idx_r.value(),
                        TestFixture::theta1_ncells.value() - 1 - idx_theta.value());
            } else {
                idx_g = Idx<GridRg, GridThetag>(
                        TestFixture::r1_ncells.value() - idx_r.value(),
                        TestFixture::theta1_ncells.value() - 1 - idx_theta.value());
            }
            EXPECT_NEAR(
                    TestFixture::r1_max - ddc::coordinate(Patch1::Idx1(idx)),
                    ddc::coordinate(Idx<GridRg>(idx_g)),
                    1e-15);
            EXPECT_NEAR(
                    ddc::coordinate(Patch1::Idx2(idx)),
                    ddc::coordinate(TestFixture::idx_range_theta_g.back())
                            - ddc::coordinate(Idx<GridThetag>(idx_g)),
                    1e-15);
        });
    }

    // --- Check with the patch 2 ----------------------------------------------------------------
    if constexpr (std::is_same_v<Edge2, EastEdge2>) {
        // Orientation second patch:  ←↓
        // Orientation global domain: ↑→
        ddc::host_for_each(TestFixture::idx_range_etaxi2, [&](Patch2::Idx12 const& idx) {
            Patch2::IdxStep1 idx_eta(Patch2::Idx1(idx) - TestFixture::idx_range_eta2.front());
            Patch2::IdxStep2 idx_xi(Patch2::Idx2(idx) - TestFixture::idx_range_xi2.front());
            Idx<GridRg, GridThetag> idx_g;
            if constexpr (closure == ddc::SplineBuilderClosure::GREVILLE) {
                idx_g = Idx<GridRg, GridThetag>(
                        TestFixture::eta2_ncells.value() - idx_eta.value()
                                + TestFixture::r1_ncells.value() + 2,
                        idx_xi.value());
            } else {
                idx_g = Idx<GridRg, GridThetag>(
                        TestFixture::eta2_ncells.value() - idx_eta.value()
                                + TestFixture::r1_ncells.value(),
                        idx_xi.value());
            }
            EXPECT_NEAR(
                    TestFixture::eta2_max - ddc::coordinate(Patch2::Idx1(idx))
                            + TestFixture::r1_max,
                    ddc::coordinate(Idx<GridRg>(idx_g)),
                    5e-15);
            EXPECT_NEAR(
                    ddc::coordinate(Patch2::Idx2(idx)),
                    ddc::coordinate(Idx<GridThetag>(idx_g)),
                    1e-15);
        });
    } else if (std ::is_same_v<Edge2, WestEdge2>) {
        // Orientation second patch:  ↑→
        // Orientation global domain: ↑→
        ddc::host_for_each(TestFixture::idx_range_etaxi2, [&](Patch2::Idx12 const& idx) {
            Patch2::IdxStep1 idx_eta(Patch2::Idx1(idx) - TestFixture::idx_range_eta2.front());
            Patch2::IdxStep2 idx_xi(Patch2::Idx2(idx) - TestFixture::idx_range_xi2.front());
            Idx<GridRg, GridThetag> idx_g;
            if constexpr (closure == ddc::SplineBuilderClosure::GREVILLE) {
                idx_g = Idx<GridRg, GridThetag>(
                        idx_eta.value() + TestFixture::r1_ncells.value() + 1,
                        idx_xi.value());
            } else {
                idx_g = Idx<GridRg, GridThetag>(
                        idx_eta.value() + TestFixture::r1_ncells.value(),
                        idx_xi.value());
            }
            EXPECT_NEAR(
                    ddc::coordinate(Patch2::Idx1(idx)),
                    ddc::coordinate(Idx<GridRg>(idx_g)),
                    5e-15);
            EXPECT_NEAR(
                    ddc::coordinate(Patch2::Idx2(idx)),
                    ddc::coordinate(Idx<GridThetag>(idx_g)),
                    1e-15);
        });
    } else if (std ::is_same_v<Edge2, SouthEdge2>) {
        // Orientation second patch:  ↓→
        // Orientation global domain: ↑→
        if constexpr (closure == ddc::SplineBuilderClosure::GREVILLE) {
            Kokkos::abort("Test case not implemented."
                          "We cannot make the Edge1 on Theta with N points to match with the "
                          "Edge2 on R with N+1 points.");
        }
        ddc::host_for_each(TestFixture::idx_range_etaxi2, [&](Patch2::Idx12 const& idx) {
            Patch2::IdxStep1 idx_eta(Patch2::Idx1(idx) - TestFixture::idx_range_eta2.front());
            Patch2::IdxStep2 idx_xi(Patch2::Idx2(idx) - TestFixture::idx_range_xi2.front());
            Idx<GridRg, GridThetag>
                    idx_g(idx_xi.value() + TestFixture::r1_ncells.value(),
                          TestFixture::eta2_ncells.value() - idx_eta.value());
            EXPECT_NEAR(
                    double(ddc::coordinate(Patch2::Idx2(idx))) + double(TestFixture::r1_max),
                    ddc::coordinate(Idx<GridRg>(idx_g)),
                    5e-15);
            // On periodic mesh, the last interpolation point is not the last break point.
            if (idx_eta.value() != 0) {
                EXPECT_NEAR(
                        double(TestFixture::eta2_max - ddc::coordinate(Patch2::Idx1(idx))),
                        ddc::coordinate(Idx<GridThetag>(idx_g)),
                        1e-14);
            }
        });
    }
}


// Check the values of the computed interface derivatives.
TYPED_TEST(InterfaceDerivCoeffsFixture, InterfaceDerivativesExactAndApproximationFormulae)
{
    // Get parameters of the test.
    constexpr ddc::SplineBuilderClosure closure = TestFixture::closure;
    using Edge1 = typename TestFixture::Edge1;
    using Edge2 = typename TestFixture::Edge2;
    using Interface_1_2 = typename TestFixture::Interface_1_2;

    // Define EdgeTransformation operator.
    using IdxRangePar2 = std::conditional_t<
            (std::is_same_v<Edge2, SouthEdge2>),
            typename Patch2::IdxRange1,
            typename Patch2::IdxRange2>;
    IdxRangePar2 idx_range_par2;
    if constexpr (std::is_same_v<Edge2, SouthEdge2>) {
        idx_range_par2 = TestFixture::idx_range_eta2;
    } else {
        idx_range_par2 = TestFixture::idx_range_xi2;
    }

    EdgeTransformation<Interface_1_2>
            idx_convertor_12(TestFixture::idx_range_theta1, idx_range_par2);

    // Initialise functions values ===============================================================
    // --- patch 1
    DFieldMem<Patch1::IdxRange12> function_1_alloc(TestFixture::idx_range_rtheta1);
    DField<Patch1::IdxRange12> function_1 = get_field(function_1_alloc);

    // --- patch 2
    DFieldMem<Patch2::IdxRange12> function_2_alloc(TestFixture::idx_range_etaxi2);
    DField<Patch2::IdxRange12> function_2 = get_field(function_2_alloc);

    // --- global
    host_t<DFieldMem<IdxRange<GridRg, GridThetag>>> function_g_alloc(
            TestFixture::idx_range_rtheta_g);
    host_t<DField<IdxRange<GridRg, GridThetag>>> function_g = get_field(function_g_alloc);

    // Fill in with the correct value.
    // --- patch 1
    if constexpr (std::is_same_v<Edge1, EastEdge1>) {
        // Same orientation than the equivalent global domain.
        initialise_2D_function<Patch1::Grid1, Patch1::Grid2>(function_1);
    } else {
        // Different orientation: global: ↑→ | local: ←↓
        initialise_2D_function_reversed<
                Patch1::Grid1,
                Patch1::Grid2,
                false>(function_1, 0, TestFixture::r1_max, TestFixture::theta1_max);
    }

    // --- patch 2
    if constexpr (std::is_same_v<Edge2, WestEdge2>) {
        // Same orientation than the equivalent global domain.
        initialise_2D_function<Patch2::Grid1, Patch2::Grid2>(function_2);
    } else if (std::is_same_v<Edge2, EastEdge2>) {
        // Different orientation: global: ↑→ | local: ←↓
        initialise_2D_function_reversed<Patch2::Grid1, Patch2::Grid2, false>(
                function_2,
                TestFixture::r1_max,
                TestFixture::eta2_max,
                TestFixture::xi2_max);
    } else if (std::is_same_v<Edge2, SouthEdge2>) {
        // Different orientation: global: ↑→ | local: ↓→
        initialise_2D_function_diff_dim<
                Patch2::Grid1,
                Patch2::Grid2,
                false>(function_2, TestFixture::r1_max, TestFixture::eta2_max);
    }

    // --- global
    initialise_2D_function < GridRg, GridThetag, HostExecSpace(function_g);


    // Build an equivalent global spline =========================================================
    SplineRThetagBuilder<closure> builder_g(TestFixture::idx_range_rtheta_g);

    host_t<DFieldMem<IdxRange<BSplinesRg, BSplinesThetag>>> function_g_coef_alloc(
            builder_g.batched_spline_domain(TestFixture::idx_range_rtheta_g));
    host_t<DField<IdxRange<BSplinesRg, BSplinesThetag>>> function_g_coef
            = get_field(function_g_coef_alloc);

    if constexpr (closure == ddc::SplineBuilderClosure::GREVILLE) {
        // --- Spline builder
        builder_g(function_g_coef, get_const_field(function_g));
    } else {
        // --- Set derivatives
        Idx<ddc::Deriv<Rg>> first_deriv_rg(1);
        IdxStep<ddc::Deriv<Rg>> n_deriv_rg(1);
        IdxRange<ddc::Deriv<Rg>> deriv_rg_idx_range(first_deriv_rg, n_deriv_rg);

        IdxRange<ddc::Deriv<Rg>, GridThetag>
                derivs_rg_idx_range(deriv_rg_idx_range, TestFixture::idx_range_theta_g);

        host_t<DFieldMem<IdxRange<ddc::Deriv<Rg>, GridThetag>>> derivs_rgmin_alloc(
                derivs_rg_idx_range);
        host_t<DField<IdxRange<ddc::Deriv<Rg>, GridThetag>>> derivs_rgmin
                = get_field(derivs_rgmin_alloc);

        host_t<DFieldMem<IdxRange<ddc::Deriv<Rg>, GridThetag>>> derivs_rgmax_alloc(
                derivs_rg_idx_range);
        host_t<DField<IdxRange<ddc::Deriv<Rg>, GridThetag>>> derivs_rgmax
                = get_field(derivs_rgmax_alloc);

        set_global_derivatives(derivs_rgmin, derivs_rgmax);

        // --- Spline builder
        builder_g(
                function_g_coef,
                get_const_field(function_g),
                std::optional(get_const_field(derivs_rgmin)),
                std::optional(get_const_field(derivs_rgmax)));
    }

    ddc::ConstantExtrapolationRule<Rg> bc_rmin_g(TestFixture::rg_min);
    ddc::ConstantExtrapolationRule<Rg> bc_rmax_g(TestFixture::rg_max);
    ddc::PeriodicExtrapolationRule<Thetag> bc_theta_g;
    SplineRThetagEvaluator evaluator_g(bc_rmin_g, bc_rmax_g, bc_theta_g, bc_theta_g);


    // Check the local derivatives with the global ones at the interfaces ========================
    if constexpr (closure == ddc::SplineBuilderClosure::GREVILLE) {
        // We test if the boundaries are well treated => only work with 5 cells to better identify an error.
        // 5 cells -------------------------------------------------------------------------------
        InterfaceDerivCoeffs<Interface_1_2> const deriv_coeffs(
                TestFixture::idx_range_rtheta1,
                TestFixture::idx_range_etaxi2,
                ddc::SplineBuilderClosure::GREVILLE,
                ddc::SplineBuilderClosure::GREVILLE);


        ddc::host_for_each(TestFixture::idx_range_theta1, [&](Patch1::Idx2 const& idx2_1) {
            Patch2::Idx2 idx2_2 = idx_convertor_12(idx2_1);

            // Coordinate at the interface.
            Coord<Rg, Thetag> interface_coord;
            if constexpr (std::is_same_v<Edge1, EastEdge1>) {
                interface_coord = Coord<
                        Rg,
                        Thetag>(double(TestFixture::r1_max), double(ddc::coordinate(idx2_1)));
            } else {
                interface_coord = Coord<Rg, Thetag>(
                        double(TestFixture::r1_max),
                        double(TestFixture::theta1_max - ddc::coordinate(idx2_1)));
            }

            // Coefficient c (or the approximation of the interface derivative).
            double const deriv_interface_approx = deriv_coeffs.get_approx_deriv(
                    get_const_field(function_2[idx2_2]),
                    get_const_field(function_1[idx2_1]));

            double const global_deriv = evaluator_g
                                                .deriv(Idx<ddc::Deriv<Rg>>(1),
                                                       interface_coord,
                                                       get_const_field(function_g_coef));

            // Exact formula ---------------------------------------------------------------------
            double const local_deriv = deriv_interface_approx;
            EXPECT_NEAR(local_deriv, global_deriv, 5e-12);
        });
    } else {
        // 30 cells ------------------------------------------------------------------------------
        TestFixture::check_exact_and_approximation(
                30,
                5e-12,
                function_1,
                function_2,
                evaluator_g,
                function_g_coef,
                idx_convertor_12);

        // 20 cells ------------------------------------------------------------------------------
        TestFixture::check_exact_and_approximation(
                20,
                1e-10,
                function_1,
                function_2,
                evaluator_g,
                function_g_coef,
                idx_convertor_12);

        // 15 cells ------------------------------------------------------------------------------
        TestFixture::check_exact_and_approximation(
                15,
                1e-7,
                function_1,
                function_2,
                evaluator_g,
                function_g_coef,
                idx_convertor_12);

        // 10 cells ------------------------------------------------------------------------------
        TestFixture::check_exact_and_approximation(
                10,
                5e-5,
                function_1,
                function_2,
                evaluator_g,
                function_g_coef,
                idx_convertor_12);

        // 5 cells -------------------------------------------------------------------------------
        TestFixture::check_exact_and_approximation(
                5,
                2e-2,
                function_1,
                function_2,
                evaluator_g,
                function_g_coef,
                idx_convertor_12);
    }
}


// Check get_approx_cross_deriv().
TYPED_TEST(InterfaceDerivCoeffsFixture, GetAppoxCrossDeriv)
{
    // Get parameters of the test.
    constexpr ddc::SplineBuilderClosure closure = TestFixture::closure;
    using Edge1 = typename TestFixture::Edge1;
    using Edge2 = typename TestFixture::Edge2;
    using Interface_1_2 = typename TestFixture::Interface_1_2;

    // Define EdgeTransformation operator.
    using GridPar2 = std::conditional_t<
            (std::is_same_v<Edge2, SouthEdge2>),
            typename Patch2::Grid1,
            typename Patch2::Grid2>;
    IdxRange<GridPar2> idx_range_par2;
    if constexpr (std::is_same_v<Edge2, SouthEdge2>) {
        idx_range_par2 = TestFixture::idx_range_eta2;
    } else {
        idx_range_par2 = TestFixture::idx_range_xi2;
    }

    EdgeTransformation<Interface_1_2>
            idx_convertor_12(TestFixture::idx_range_theta1, idx_range_par2);

    // Initialise functions values ===============================================================
    // --- patch 1
    DFieldMem<Patch1::IdxRange12> deriv_theta_1_alloc(TestFixture::idx_range_rtheta1);
    DField<Patch1::IdxRange12> deriv_theta_1 = get_field(deriv_theta_1_alloc);

    // --- patch 2
    DFieldMem<Patch2::IdxRange12> deriv_theta_2_alloc(TestFixture::idx_range_etaxi2);
    DField<Patch2::IdxRange12> deriv_theta_2 = get_field(deriv_theta_2_alloc);

    DFieldMem<Patch2::IdxRange12> deriv_theta_2_changed_sign_alloc(TestFixture::idx_range_etaxi2);
    DField<Patch2::IdxRange12> deriv_theta_2_changed_sign
            = get_field(deriv_theta_2_changed_sign_alloc);

    // Fill in with the correct value.
    // --- patch 1
    if constexpr (std::is_same_v<Edge1, EastEdge1>) {
        // Same orientation than the equivalent global domain.
        initialise_2D_function<Patch1::Grid1, Patch1::Grid2>(deriv_theta_1);
    } else {
        // Different orientation: global: ↑→ | local: ←↓
        initialise_2D_function_reversed<
                Patch1::Grid1,
                Patch1::Grid2,
                true>(deriv_theta_1, 0, TestFixture::r1_max, TestFixture::theta1_max);
    }

    // --- patch 2
    if constexpr (std::is_same_v<Edge2, WestEdge2>) {
        // Same orientation than the equivalent global domain.
        initialise_2D_function<Patch2::Grid1, Patch2::Grid2>(deriv_theta_2);
    } else if (std::is_same_v<Edge2, EastEdge2>) {
        // Different orientation: global: ↑→ | local: ←↓
        initialise_2D_function_reversed<Patch2::Grid1, Patch2::Grid2, true>(
                deriv_theta_2,
                TestFixture::r1_max,
                TestFixture::eta2_max,
                TestFixture::xi2_max);
    } else if (std::is_same_v<Edge2, SouthEdge2>) {
        // Different orientation: global: ↑→ | local: ↓→
        initialise_2D_function_diff_dim<
                Patch2::Grid1,
                Patch2::Grid2,
                true>(deriv_theta_2, TestFixture::r1_max, TestFixture::eta2_max);
    }

    change_sign<Patch2::Grid1, Patch2::Grid2>(deriv_theta_2_changed_sign, deriv_theta_2);


    // Check get_approx_cross_deriv() ============================================================
    InterfaceDerivCoeffs<Interface_1_2> const deriv_coeffs(
            TestFixture::idx_range_rtheta1,
            TestFixture::idx_range_etaxi2,
            closure,
            closure);

    constexpr bool has_matching_deriv_orientation = Interface_1_2::orientations_agree;

    ddc::host_for_each(TestFixture::idx_range_theta1, [&](Patch1::Idx2 const& idx2_1) {
        Idx<GridPar2> idx2_2 = idx_convertor_12(idx2_1);

        double const cross_deriv_interface_approx = deriv_coeffs.get_approx_cross_deriv(
                get_const_field(deriv_theta_1[idx2_1]),
                get_const_field(deriv_theta_2[idx2_2]));

        double const cross_deriv_interface_approx_21 = deriv_coeffs.get_approx_cross_deriv(
                get_const_field(deriv_theta_2[idx2_2]),
                get_const_field(deriv_theta_1[idx2_1]));

        // Check that the input order does not affect the result.
        EXPECT_NEAR(cross_deriv_interface_approx, cross_deriv_interface_approx_21, 1e-15);

        // Cross-derivatives computed with get_approx_deriv().
        double deriv_interface_approx;
        if constexpr (has_matching_deriv_orientation) {
            deriv_interface_approx = deriv_coeffs.get_approx_deriv(
                    get_const_field(deriv_theta_1[idx2_1]),
                    get_const_field(deriv_theta_2[idx2_2]));
        } else {
            deriv_interface_approx = deriv_coeffs.get_approx_deriv(
                    get_const_field(deriv_theta_1[idx2_1]),
                    get_const_field(deriv_theta_2_changed_sign[idx2_2]));
        }

        // Check that get_approx_cross_deriv() agrees with get_approx_deriv() when the correct sign is given.
        EXPECT_NEAR(cross_deriv_interface_approx, deriv_interface_approx, 1e-15);
    });
}
