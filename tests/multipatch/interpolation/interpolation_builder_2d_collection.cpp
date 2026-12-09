// SPDX-License-Identifier: MIT
#include <ddc/ddc.hpp>
#include <ddc/kernels/splines.hpp>

#include <gtest/gtest.h>

#include "2patches_2d_non_periodic_non_uniform.hpp"
#include "2patches_2d_onion_shape_non_uniform.hpp"
#include "ddc_alias_inline_functions.hpp"
#include "ddc_helper.hpp"
#include "i_interpolation_builder.hpp"
#include "interpolation_builder_2d_collection.hpp"
#include "lagrange_basis_non_uniform.hpp"
#include "mesh_builder.hpp"
#include "multipatch_field.hpp"
#include "multipatch_field_mem.hpp"
#include "nd_identity_interpolation_builder.hpp"
#include "vector_field.hpp"
#include "vector_field_mem.hpp"

template <class Patch>
struct LagBasis1 : NonUniformLagrangeBasis<typename Patch::Dim1, 3>
{
};
template <class Patch>
struct LagBasis2 : NonUniformLagrangeBasis<typename Patch::Dim2, 3>
{
};


namespace {
using namespace non_periodic_non_uniform_2d_2patches;

template <int PatchIdx, ddc::SplineBuilderClosure BC>
using SplineInterpPointsX = ddc::GrevilleInterpolationPoints<BSplinesX<PatchIdx>, BC, BC>;
template <int PatchIdx, ddc::SplineBuilderClosure BC>
using SplineInterpPointsY = ddc::GrevilleInterpolationPoints<BSplinesY<PatchIdx>, BC, BC>;

// Operators
template <int PatchIdx, ddc::SplineBuilderClosure BC>
using SplineXYBuilder = ddc::SplineBuilder2D<
        Kokkos::DefaultExecutionSpace,
        Kokkos::DefaultExecutionSpace::memory_space,
        BSplinesX<PatchIdx>,
        BSplinesY<PatchIdx>,
        GridX<PatchIdx>,
        GridY<PatchIdx>,
        BC,
        BC,
        BC,
        BC,
        ddc::SplineSolver::LAPACK>;

template <ddc::SplineBuilderClosure BC>
using SplineBuilderCollectionXY = InterpolationBuilder2DCollection<
        ddc::TypeSeq<Patch1, Patch2>,
        ddc::TypeSeq<SplineXYBuilder<1, BC>, SplineXYBuilder<2, BC>>>;

// Non-spline builders
template <class Patch>
using IdentityXYBuilder = NDIdentityInterpolationBuilder<
        Kokkos::DefaultExecutionSpace,
        Kokkos::DefaultExecutionSpace::memory_space,
        double,
        typename Patch::IdxRange12,
        IdxRange<LagBasis1<Patch>, LagBasis2<Patch>>>;

template <class Patch>
using IdxRangeIdentityCoeff = typename InterpolationBuilderTraits<IdentityXYBuilder<Patch>>::
        template batched_basis_idx_range_type<typename Patch::IdxRange12>;

using IdentityBuilderCollectionXY = InterpolationBuilder2DCollection<
        ddc::TypeSeq<Patch1, Patch2>,
        ddc::TypeSeq<IdentityXYBuilder<Patch1>, IdentityXYBuilder<Patch2>>>;

// Multipatch index ranges
using MultipatchIdxRange12 = MultipatchType<IdxRangeOnPatch, Patch1, Patch2>;
using MultipatchIdxRangeDeriv = MultipatchType<IdxRangeDerivOnPatch, Patch1, Patch2>;
using MultipatchIdxRangeDeriv1 = MultipatchType<IdxRangeDeriv1Grid2OnPatch, Patch1, Patch2>;
using MultipatchIdxRangeDeriv2 = MultipatchType<IdxRangeGrid1Deriv2OnPatch, Patch1, Patch2>;
using MultipatchIdxRangeDeriv12 = MultipatchType<IdxRangeDeriv12OnPatch, Patch1, Patch2>;
using MultipatchIdxRangeSplineCoeff = MultipatchType<IdxRangeBSOnPatch, Patch1, Patch2>;
using MultipatchIdxRangeIdentityCoeff = MultipatchType<IdxRangeIdentityCoeff, Patch1, Patch2>;

/// Get the maximum absolute difference between two fields defined on the same index range.
template <class FieldType>
double max_abs_difference(FieldType field, FieldType field_expected)
{
    auto field_host = ddc::create_mirror_and_copy(field);
    auto field_expected_host = ddc::create_mirror_and_copy(field_expected);
    using IdxType = typename FieldType::discrete_domain_type::discrete_element_type;
    double max_abs_error = 0;
    ddc::host_for_each(get_idx_range(field_expected_host), [&](IdxType const idx) {
        double err = std::abs(field_expected_host(idx) - field_host(idx));
        max_abs_error = std::max(max_abs_error, err);
    });
    return max_abs_error;
}

/**
 * Initialise the (non-uniform) grids of a patch with uniformly spaced points and the
 * Lagrange bases defined on these grids.
 */
template <class Patch>
typename Patch::IdxRange12 init_lagrange_patch(
        typename Patch::Coord1 min1,
        typename Patch::Coord1 max1,
        std::size_t ncells1,
        typename Patch::Coord2 min2,
        typename Patch::Coord2 max2,
        std::size_t ncells2)
{
    using Grid1 = typename Patch::Grid1;
    using Grid2 = typename Patch::Grid2;
    ddc::init_discrete_space<Grid1>(
            build_uniform_break_points(min1, max1, IdxStep<Grid1>(ncells1)));
    ddc::init_discrete_space<Grid2>(
            build_uniform_break_points(min2, max2, IdxStep<Grid2>(ncells2)));
    IdxRange<Grid1> idx_range1(Idx<Grid1>(0), IdxStep<Grid1>(ncells1 + 1));
    IdxRange<Grid2> idx_range2(Idx<Grid2>(0), IdxStep<Grid2>(ncells2 + 1));
    ddc::init_discrete_space<LagBasis1<Patch>>(idx_range1);
    ddc::init_discrete_space<LagBasis2<Patch>>(idx_range2);
    return typename Patch::IdxRange12(idx_range1, idx_range2);
}

class InterpolationBuilder2DCollectionTest : public ::testing::Test
{
public:
    InterpolationBuilder2DCollectionTest() {}

    static void SetUpTestSuite()
    {
        // Creating of meshes and supports ...........................................................
        // Patch 1
        Coord<X<1>> const x1_min(0.0);
        Coord<X<1>> const x1_max(2 * M_PI);
        IdxStep<GridX<1>> x1_ncells(10);

        Coord<Y<1>> const y1_min(0.0);
        Coord<Y<1>> const y1_max(1.0);
        IdxStep<GridY<1>> y1_ncells(12);

        ddc::init_discrete_space<BSplinesX<1>>(
                build_uniform_break_points(x1_min, x1_max, x1_ncells));
        ddc::init_discrete_space<BSplinesY<1>>(
                build_uniform_break_points(y1_min, y1_max, y1_ncells));

        // Patch 2
        Coord<X<2>> const x2_min(2 * M_PI);
        Coord<X<2>> const x2_max(4 * M_PI);
        IdxStep<GridX<2>> x2_ncells(6);

        Coord<Y<2>> const y2_min(0.0);
        Coord<Y<2>> const y2_max(1.0);
        IdxStep<GridY<2>> y2_ncells(8);

        ddc::init_discrete_space<BSplinesX<2>>(
                build_uniform_break_points(x2_min, x2_max, x2_ncells));
        ddc::init_discrete_space<BSplinesY<2>>(
                build_uniform_break_points(y2_min, y2_max, y2_ncells));
    }

    template <class ExecSpace, class Layout>
    void initialise_2D_functions(
            DField<typename Patch1::IdxRange12, ExecSpace, Layout> function_1,
            DField<typename Patch2::IdxRange12, ExecSpace, Layout> function_2)
    {
        ddc::parallel_for_each(
                get_idx_range(function_1),
                KOKKOS_LAMBDA(Idx<GridX<1>, GridY<1>> idx) {
                    double const x = ddc::coordinate(Idx<GridX<1>>(idx));
                    double const y = ddc::coordinate(Idx<GridY<1>>(idx));
                    function_1(idx) = Kokkos::sin(x) + Kokkos::cos(y);
                });
        ddc::parallel_for_each(
                get_idx_range(function_2),
                KOKKOS_LAMBDA(Idx<GridX<2>, GridY<2>> idx) {
                    double const x = ddc::coordinate(Idx<GridX<2>>(idx));
                    double const y = ddc::coordinate(Idx<GridY<2>>(idx));
                    function_2(idx) = Kokkos::sin(2 * x * y);
                });
    }

    template <class ExecSpace, class LayoutX, class LayoutY>
    void initialise_2D_derivatives_2(
            DField<IdxRange<GridY<2>>, ExecSpace, LayoutX> derivs_xmin2,
            DField<IdxRange<GridY<2>>, ExecSpace, LayoutX> derivs_xmax2,
            DField<IdxRange<GridX<2>>, ExecSpace, LayoutY> derivs_ymin2,
            DField<IdxRange<GridX<2>>, ExecSpace, LayoutY> derivs_ymax2)
    {
        IdxRange<GridX<2>> idx_range_x2 = get_idx_range<GridX<2>>(derivs_ymin2);
        IdxRange<GridY<2>> idx_range_y2 = get_idx_range<GridY<2>>(derivs_xmin2);
        double const xmin2 = ddc::coordinate(idx_range_x2.front());
        double const xmax2 = ddc::coordinate(idx_range_x2.back());
        double const ymin2 = ddc::coordinate(idx_range_y2.front());
        double const ymax2 = ddc::coordinate(idx_range_y2.back());
        ddc::parallel_for_each(
                idx_range_y2,
                KOKKOS_LAMBDA(Idx<GridY<2>> idx) {
                    double const y = ddc::coordinate(Idx<GridY<2>>(idx));
                    derivs_xmin2(idx) = 2 * y * Kokkos::cos(2 * xmin2 * y);
                    derivs_xmax2(idx) = 2 * y * Kokkos::cos(2 * xmax2 * y);
                });
        ddc::parallel_for_each(
                idx_range_x2,
                KOKKOS_LAMBDA(Idx<GridX<2>> idx) {
                    double const x = ddc::coordinate(Idx<GridX<2>>(idx));
                    derivs_ymin2(idx) = 2 * x * Kokkos::cos(2 * x * ymin2);
                    derivs_ymax2(idx) = 2 * x * Kokkos::cos(2 * x * ymax2);
                });
    }

    template <class ExecSpace, class Layout>
    void initialise_2D_derivatives_2(
            DField<IdxRange<ddc::Deriv<X<2>>, GridY<2>>, ExecSpace, Layout> derivs_xmin2,
            DField<IdxRange<ddc::Deriv<X<2>>, GridY<2>>, ExecSpace, Layout> derivs_xmax2,
            DField<IdxRange<GridX<2>, ddc::Deriv<Y<2>>>, ExecSpace, Layout> derivs_ymin2,
            DField<IdxRange<GridX<2>, ddc::Deriv<Y<2>>>, ExecSpace, Layout> derivs_ymax2)
    {
        initialise_2D_derivatives_2(
                derivs_xmin2[Idx<ddc::Deriv<X<2>>>(1)],
                derivs_xmax2[Idx<ddc::Deriv<X<2>>>(1)],
                derivs_ymin2[Idx<ddc::Deriv<Y<2>>>(1)],
                derivs_ymax2[Idx<ddc::Deriv<Y<2>>>(1)]);
    }

    // Test method -------------------------------------------------------------------------------
    void check_if_equal_to_expected(
            MultipatchDField<MultipatchIdxRangeSplineCoeff> const& function_coef,
            DField<typename Patch1::IdxRangeBS12> function_1_coef_expected,
            DField<typename Patch2::IdxRangeBS12> function_2_coef_expected)
    {
        // --- get the spline representation on CPU
        auto function_coef_1_host
                = ddc::create_mirror_and_copy(function_coef.template get<Patch1>());
        auto function_coef_2_host
                = ddc::create_mirror_and_copy(function_coef.template get<Patch2>());

        // --- get expected spline representations on CPU
        auto function_coef_1_expected_host = ddc::create_mirror_and_copy(function_1_coef_expected);
        auto function_coef_2_expected_host = ddc::create_mirror_and_copy(function_2_coef_expected);

        // --- check error
        double max_abs_error = 0;
        ddc::host_for_each(
                get_idx_range(function_coef_1_expected_host),
                [&](Idx<Patch1::BSplines1, Patch1::BSplines2> const idx) {
                    double err = std::abs(
                            function_coef_1_expected_host(idx) - function_coef_1_host(idx));
                    max_abs_error = std::max(max_abs_error, err);
                });
        ddc::host_for_each(
                get_idx_range(function_coef_2_expected_host),
                [&](Idx<Patch2::BSplines1, Patch2::BSplines2> const idx) {
                    double err = std::abs(
                            function_coef_2_expected_host(idx) - function_coef_2_host(idx));
                    max_abs_error = std::max(max_abs_error, err);
                });
        std::cout << "Max absolute error: " << max_abs_error << std::endl;
        EXPECT_LE(max_abs_error, 1e-15);
    }
};

} // namespace


/// Tools for the test on a 2-patch geometry which is periodic along the second dimension.
namespace periodic_dim2 {
using namespace onion_shape_non_uniform_2d_2patches;

template <class P>
using InterpPointsR = ddc::GrevilleInterpolationPoints<
        typename P::BSplines1,
        ddc::SplineBuilderClosure::GREVILLE,
        ddc::SplineBuilderClosure::GREVILLE>;
template <class P>
using InterpPointsTheta = ddc::KnotsAsInterpolationPoints<
        typename P::BSplines2,
        ddc::SplineBuilderClosure::PERIODIC,
        ddc::SplineBuilderClosure::PERIODIC>;

template <class P>
using Builder = ddc::SplineBuilder2D<
        Kokkos::DefaultExecutionSpace,
        Kokkos::DefaultExecutionSpace::memory_space,
        typename P::BSplines1,
        typename P::BSplines2,
        typename P::Grid1,
        typename P::Grid2,
        ddc::SplineBuilderClosure::GREVILLE,
        ddc::SplineBuilderClosure::GREVILLE,
        ddc::SplineBuilderClosure::PERIODIC,
        ddc::SplineBuilderClosure::PERIODIC,
        ddc::SplineSolver::LAPACK>;

/// Initialise the splines and the interpolation grids of patch I.
template <class P>
typename P::IdxRange12 init_patch(double rmin, double rmax, std::size_t ncells)
{
    ddc::init_discrete_space<typename P::BSplines1>(build_uniform_break_points(
            Coord<R>(rmin),
            Coord<R>(rmax),
            typename P::IdxStep1(ncells)));
    ddc::init_discrete_space<typename P::BSplines2>(build_uniform_break_points(
            Coord<Theta>(0.0),
            Coord<Theta>(2 * M_PI),
            typename P::IdxStep2(ncells)));
    ddc::init_discrete_space<typename P::Grid1>(
            InterpPointsR<P>::template get_sampling<typename P::Grid1>());
    ddc::init_discrete_space<typename P::Grid2>(
            InterpPointsTheta<P>::template get_sampling<typename P::Grid2>());
    return typename P::IdxRange12(
            InterpPointsR<P>::template get_domain<typename P::Grid1>(),
            InterpPointsTheta<P>::template get_domain<typename P::Grid2>());
}

/// Fill f(r, theta) = r^2 + cos(theta) on patch I.
template <class P>
void fill_function(DField<typename P::IdxRange12> f)
{
    ddc::parallel_for_each(
            get_idx_range(f),
            KOKKOS_LAMBDA(typename P::Idx12 idx) {
                double const r = ddc::coordinate(typename P::Idx1(idx));
                double const theta = ddc::coordinate(typename P::Idx2(idx));
                f(idx) = r * r + Kokkos::cos(theta);
            });
}
} // namespace periodic_dim2


/*
    The global domain is split into two 2D patches on (X1, Y1) and (X2, Y2).
 */
TEST_F(InterpolationBuilder2DCollectionTest, TwoPatches2D)
{
    ddc::init_discrete_space<GridX<1>>(
            SplineInterpPointsX<1, ddc::SplineBuilderClosure::GREVILLE>::get_sampling<GridX<1>>());
    ddc::init_discrete_space<GridY<1>>(
            SplineInterpPointsY<1, ddc::SplineBuilderClosure::GREVILLE>::get_sampling<GridY<1>>());

    ddc::init_discrete_space<GridX<2>>(
            SplineInterpPointsX<2, ddc::SplineBuilderClosure::GREVILLE>::get_sampling<GridX<2>>());
    ddc::init_discrete_space<GridY<2>>(
            SplineInterpPointsY<2, ddc::SplineBuilderClosure::GREVILLE>::get_sampling<GridY<2>>());

    IdxRange<GridX<1>> const idx_range_x1
            = SplineInterpPointsX<1, ddc::SplineBuilderClosure::GREVILLE>::get_domain<GridX<1>>();
    IdxRange<GridY<1>> const idx_range_y1
            = SplineInterpPointsY<1, ddc::SplineBuilderClosure::GREVILLE>::get_domain<GridY<1>>();

    IdxRange<GridX<2>> const idx_range_x2
            = SplineInterpPointsX<2, ddc::SplineBuilderClosure::GREVILLE>::get_domain<GridX<2>>();
    IdxRange<GridY<2>> const idx_range_y2
            = SplineInterpPointsY<2, ddc::SplineBuilderClosure::GREVILLE>::get_domain<GridY<2>>();

    IdxRange<GridX<1>, GridY<1>> const idx_range_xy1(idx_range_x1, idx_range_y1);
    IdxRange<GridX<2>, GridY<2>> const idx_range_xy2(idx_range_x2, idx_range_y2);

    // List of spline builders
    SplineXYBuilder<1, ddc::SplineBuilderClosure::GREVILLE> builder1(idx_range_xy1);
    SplineXYBuilder<2, ddc::SplineBuilderClosure::GREVILLE> builder2(idx_range_xy2);

    // Collection of builders for each patch
    SplineBuilderCollectionXY<ddc::SplineBuilderClosure::GREVILLE> builder(builder1, builder2);


    // Function tests
    // --- patch 1
    DFieldMem<typename Patch1::IdxRange12> function_1_alloc(idx_range_xy1);
    DField<typename Patch1::IdxRange12> function_1 = get_field(function_1_alloc);

    // --- patch 2
    DFieldMem<typename Patch2::IdxRange12> function_2_alloc(idx_range_xy2);
    DField<typename Patch2::IdxRange12> function_2 = get_field(function_2_alloc);

    initialise_2D_functions(function_1, function_2);

    // --- collection of values of the function on each patch
    MultipatchDConstField<MultipatchIdxRange12>
            function_values(get_const_field(function_1), get_const_field(function_2));



    // Spline representations
    // --- patch 1
    DFieldMem<typename Patch1::IdxRangeBS12> function_1_coef_alloc(
            builder1.batched_spline_domain(idx_range_xy1));
    DField<typename Patch1::IdxRangeBS12> function_1_coef = get_field(function_1_coef_alloc);

    DFieldMem<typename Patch1::IdxRangeBS12> function_1_coef_expected_alloc(
            builder1.batched_spline_domain(idx_range_xy1));
    DField<typename Patch1::IdxRangeBS12> function_1_coef_expected
            = get_field(function_1_coef_expected_alloc);

    // --- patch 2
    DFieldMem<typename Patch2::IdxRangeBS12> function_2_coef_alloc(
            builder2.batched_spline_domain(idx_range_xy2));
    DField<typename Patch2::IdxRangeBS12> function_2_coef = get_field(function_2_coef_alloc);

    DFieldMem<typename Patch2::IdxRangeBS12> function_2_coef_expected_alloc(
            builder2.batched_spline_domain(idx_range_xy2));
    DField<typename Patch2::IdxRangeBS12> function_2_coef_expected
            = get_field(function_2_coef_expected_alloc);

    // --- collection
    MultipatchDField<MultipatchIdxRangeSplineCoeff> function_coef(function_1_coef, function_2_coef);


    // Build the spline representations on each patch
    builder(function_coef, function_values);

    // Check the results are the same than with one by one spline building
    builder1(function_1_coef_expected, get_const_field(function_1));
    builder2(function_2_coef_expected, get_const_field(function_2));

    check_if_equal_to_expected(function_coef, function_1_coef_expected, function_2_coef_expected);
}

TEST_F(InterpolationBuilder2DCollectionTest, TwoPatches2DHermite)
{
    ddc::init_discrete_space<GridX<1>>(
            SplineInterpPointsX<1, ddc::SplineBuilderClosure::HERMITE>::get_sampling<GridX<1>>());
    ddc::init_discrete_space<GridY<1>>(
            SplineInterpPointsY<1, ddc::SplineBuilderClosure::HERMITE>::get_sampling<GridY<1>>());

    ddc::init_discrete_space<GridX<2>>(
            SplineInterpPointsX<2, ddc::SplineBuilderClosure::HERMITE>::get_sampling<GridX<2>>());
    ddc::init_discrete_space<GridY<2>>(
            SplineInterpPointsY<2, ddc::SplineBuilderClosure::HERMITE>::get_sampling<GridY<2>>());

    IdxRange<GridX<1>> const idx_range_x1
            = SplineInterpPointsX<1, ddc::SplineBuilderClosure::HERMITE>::get_domain<GridX<1>>();
    IdxRange<GridY<1>> const idx_range_y1
            = SplineInterpPointsY<1, ddc::SplineBuilderClosure::HERMITE>::get_domain<GridY<1>>();

    IdxRange<GridX<2>> const idx_range_x2
            = SplineInterpPointsX<2, ddc::SplineBuilderClosure::HERMITE>::get_domain<GridX<2>>();
    IdxRange<GridY<2>> const idx_range_y2
            = SplineInterpPointsY<2, ddc::SplineBuilderClosure::HERMITE>::get_domain<GridY<2>>();

    IdxRange<GridX<1>, GridY<1>> const idx_range_xy1(idx_range_x1, idx_range_y1);
    IdxRange<GridX<2>, GridY<2>> const idx_range_xy2(idx_range_x2, idx_range_y2);

    // List of spline builders
    SplineXYBuilder<1, ddc::SplineBuilderClosure::HERMITE> builder1(idx_range_xy1);
    SplineXYBuilder<2, ddc::SplineBuilderClosure::HERMITE> builder2(idx_range_xy2);

    // Collection of builders for each patch
    SplineBuilderCollectionXY<ddc::SplineBuilderClosure::HERMITE> builder(builder1, builder2);


    // Function tests
    // --- patch 1
    DFieldMem<typename Patch1::IdxRange12> function_1_alloc(idx_range_xy1);
    DField<typename Patch1::IdxRange12> function_1 = get_field(function_1_alloc);

    // --- patch 2
    DFieldMem<typename Patch2::IdxRange12> function_2_alloc(idx_range_xy2);
    DField<typename Patch2::IdxRange12> function_2 = get_field(function_2_alloc);

    initialise_2D_functions(function_1, function_2);

    // --- collection of values of the function on each patch
    MultipatchDConstField<MultipatchIdxRange12>
            function_values(get_const_field(function_1), get_const_field(function_2));

    // Derivatives Patch1
    Idx<ddc::Deriv<X<1>>> first_deriv_x1(1);
    IdxStep<ddc::Deriv<X<1>>> n_deriv_x1(1);
    IdxRange<ddc::Deriv<X<1>>> deriv_x_idx_range1(first_deriv_x1, n_deriv_x1);

    Idx<ddc::Deriv<Y<1>>> first_deriv_y1(1);
    IdxStep<ddc::Deriv<Y<1>>> n_deriv_y1(1);
    IdxRange<ddc::Deriv<Y<1>>> deriv_y_idx_range1(first_deriv_y1, n_deriv_y1);

    IdxRange<ddc::Deriv<X<1>>, GridY<1>> derivs_x1_idx_range(deriv_x_idx_range1, idx_range_y1);
    DFieldMem<IdxRange<ddc::Deriv<X<1>>, GridY<1>>> derivs_xmin1_alloc(derivs_x1_idx_range);
    DField<IdxRange<ddc::Deriv<X<1>>, GridY<1>>> derivs_xmin1 = get_field(derivs_xmin1_alloc);
    DFieldMem<IdxRange<ddc::Deriv<X<1>>, GridY<1>>> derivs_xmax1_alloc(derivs_x1_idx_range);
    DField<IdxRange<ddc::Deriv<X<1>>, GridY<1>>> derivs_xmax1 = get_field(derivs_xmax1_alloc);

    double const xmin1 = ddc::coordinate(idx_range_x1.front());
    double const xmax1 = ddc::coordinate(idx_range_x1.back());
    ddc::parallel_fill(derivs_xmin1, Kokkos::cos(xmin1));
    ddc::parallel_fill(derivs_xmax1, Kokkos::cos(xmax1));

    IdxRange<GridX<1>, ddc::Deriv<Y<1>>> derivs_y1_idx_range(deriv_y_idx_range1, idx_range_x1);
    DFieldMem<IdxRange<GridX<1>, ddc::Deriv<Y<1>>>> derivs_ymin1_alloc(derivs_y1_idx_range);
    DField<IdxRange<GridX<1>, ddc::Deriv<Y<1>>>> derivs_ymin1 = get_field(derivs_ymin1_alloc);
    DFieldMem<IdxRange<GridX<1>, ddc::Deriv<Y<1>>>> derivs_ymax1_alloc(derivs_y1_idx_range);
    DField<IdxRange<GridX<1>, ddc::Deriv<Y<1>>>> derivs_ymax1 = get_field(derivs_ymax1_alloc);

    double const ymin1 = ddc::coordinate(idx_range_y1.front());
    double const ymax1 = ddc::coordinate(idx_range_y1.back());
    ddc::parallel_fill(derivs_ymin1, -Kokkos::sin(ymin1));
    ddc::parallel_fill(derivs_ymax1, -Kokkos::sin(ymax1));

    // Derivatives Patch 2
    Idx<ddc::Deriv<X<2>>> first_deriv_x2(1);
    IdxStep<ddc::Deriv<X<2>>> n_deriv_x2(1);
    IdxRange<ddc::Deriv<X<2>>> deriv_x_idx_range2(first_deriv_x2, n_deriv_x2);

    Idx<ddc::Deriv<Y<2>>> first_deriv_y2(1);
    IdxStep<ddc::Deriv<Y<2>>> n_deriv_y2(1);
    IdxRange<ddc::Deriv<Y<2>>> deriv_y_idx_range2(first_deriv_y2, n_deriv_y2);

    IdxRange<ddc::Deriv<X<2>>, GridY<2>> derivs_x2_idx_range(deriv_x_idx_range2, idx_range_y2);
    DFieldMem<IdxRange<ddc::Deriv<X<2>>, GridY<2>>> derivs_xmin2_alloc(derivs_x2_idx_range);
    DField<IdxRange<ddc::Deriv<X<2>>, GridY<2>>> derivs_xmin2 = get_field(derivs_xmin2_alloc);
    DFieldMem<IdxRange<ddc::Deriv<X<2>>, GridY<2>>> derivs_xmax2_alloc(derivs_x2_idx_range);
    DField<IdxRange<ddc::Deriv<X<2>>, GridY<2>>> derivs_xmax2 = get_field(derivs_xmax2_alloc);

    IdxRange<GridX<2>, ddc::Deriv<Y<2>>> derivs_y2_idx_range(deriv_y_idx_range2, idx_range_x2);
    DFieldMem<IdxRange<GridX<2>, ddc::Deriv<Y<2>>>> derivs_ymin2_alloc(derivs_y2_idx_range);
    DField<IdxRange<GridX<2>, ddc::Deriv<Y<2>>>> derivs_ymin2 = get_field(derivs_ymin2_alloc);
    DFieldMem<IdxRange<GridX<2>, ddc::Deriv<Y<2>>>> derivs_ymax2_alloc(derivs_y2_idx_range);
    DField<IdxRange<GridX<2>, ddc::Deriv<Y<2>>>> derivs_ymax2 = get_field(derivs_ymax2_alloc);

    initialise_2D_derivatives_2(derivs_xmin2, derivs_xmax2, derivs_ymin2, derivs_ymax2);


    // --- collection of values of the function on each patch
    MultipatchDConstField<MultipatchIdxRangeDeriv1>
            derivs_xmin(get_const_field(derivs_xmin1), get_const_field(derivs_xmin2));
    MultipatchDConstField<MultipatchIdxRangeDeriv1>
            derivs_xmax(get_const_field(derivs_xmax1), get_const_field(derivs_xmax2));
    MultipatchDConstField<MultipatchIdxRangeDeriv2>
            derivs_ymin(get_const_field(derivs_ymin1), get_const_field(derivs_ymin2));
    MultipatchDConstField<MultipatchIdxRangeDeriv2>
            derivs_ymax(get_const_field(derivs_ymax1), get_const_field(derivs_ymax2));

    IdxRange<ddc::Deriv<X<1>>, ddc::Deriv<Y<1>>>
            cross_derivs_idx_range1(deriv_x_idx_range1, deriv_y_idx_range1);
    IdxRange<ddc::Deriv<X<2>>, ddc::Deriv<Y<2>>>
            cross_derivs_idx_range2(deriv_x_idx_range2, deriv_y_idx_range2);

    DFieldMem<IdxRange<ddc::Deriv<X<1>>, ddc::Deriv<Y<1>>>> cross_derivs_min1_min2_alloc1(
            cross_derivs_idx_range1);
    DFieldMem<IdxRange<ddc::Deriv<X<1>>, ddc::Deriv<Y<1>>>> cross_derivs_max1_min2_alloc1(
            cross_derivs_idx_range1);
    DFieldMem<IdxRange<ddc::Deriv<X<1>>, ddc::Deriv<Y<1>>>> cross_derivs_min1_max2_alloc1(
            cross_derivs_idx_range1);
    DFieldMem<IdxRange<ddc::Deriv<X<1>>, ddc::Deriv<Y<1>>>> cross_derivs_max1_max2_alloc1(
            cross_derivs_idx_range1);

    DFieldMem<IdxRange<ddc::Deriv<X<2>>, ddc::Deriv<Y<2>>>> cross_derivs_min1_min2_alloc2(
            cross_derivs_idx_range2);
    DFieldMem<IdxRange<ddc::Deriv<X<2>>, ddc::Deriv<Y<2>>>> cross_derivs_max1_min2_alloc2(
            cross_derivs_idx_range2);
    DFieldMem<IdxRange<ddc::Deriv<X<2>>, ddc::Deriv<Y<2>>>> cross_derivs_min1_max2_alloc2(
            cross_derivs_idx_range2);
    DFieldMem<IdxRange<ddc::Deriv<X<2>>, ddc::Deriv<Y<2>>>> cross_derivs_max1_max2_alloc2(
            cross_derivs_idx_range2);

    ddc::parallel_fill(get_field(cross_derivs_min1_min2_alloc1), 0.0);
    ddc::parallel_fill(get_field(cross_derivs_max1_min2_alloc1), 0.0);
    ddc::parallel_fill(get_field(cross_derivs_min1_max2_alloc1), 0.0);
    ddc::parallel_fill(get_field(cross_derivs_max1_max2_alloc1), 0.0);

    double const xmin2 = ddc::coordinate(idx_range_x2.front());
    double const xmax2 = ddc::coordinate(idx_range_x2.back());
    double const ymin2 = ddc::coordinate(idx_range_y2.front());
    double const ymax2 = ddc::coordinate(idx_range_y2.back());
    ddc::parallel_fill(
            get_field(cross_derivs_min1_min2_alloc2),
            2.
                    * (Kokkos::cos(2. * xmin2 * ymin2)
                       - 2. * xmin2 * ymin2 * Kokkos::sin(2. * xmin2 * ymin2)));
    ddc::parallel_fill(
            get_field(cross_derivs_max1_min2_alloc2),
            2.
                    * (Kokkos::cos(2. * xmax2 * ymin2)
                       - 2. * xmax2 * ymin2 * Kokkos::sin(2. * xmax2 * ymin2)));
    ddc::parallel_fill(
            get_field(cross_derivs_min1_max2_alloc2),
            2.
                    * (Kokkos::cos(2. * xmin2 * ymax2)
                       - 2. * xmin2 * ymax2 * Kokkos::sin(2. * xmin2 * ymax2)));
    ddc::parallel_fill(
            get_field(cross_derivs_max1_max2_alloc2),
            2.
                    * (Kokkos::cos(2. * xmax2 * ymax2)
                       - 2. * xmax2 * ymax2 * Kokkos::sin(2. * xmax2 * ymax2)));

    MultipatchDConstField<MultipatchIdxRangeDeriv12> cross_derivs_min1_min2(
            get_const_field(cross_derivs_min1_min2_alloc1),
            get_const_field(cross_derivs_min1_min2_alloc2));
    MultipatchDConstField<MultipatchIdxRangeDeriv12> cross_derivs_max1_min2(
            get_const_field(cross_derivs_max1_min2_alloc1),
            get_const_field(cross_derivs_max1_min2_alloc2));
    MultipatchDConstField<MultipatchIdxRangeDeriv12> cross_derivs_min1_max2(
            get_const_field(cross_derivs_min1_max2_alloc1),
            get_const_field(cross_derivs_min1_max2_alloc2));
    MultipatchDConstField<MultipatchIdxRangeDeriv12> cross_derivs_max1_max2(
            get_const_field(cross_derivs_max1_max2_alloc1),
            get_const_field(cross_derivs_max1_max2_alloc2));

    // Spline representations
    // --- patch 1
    DFieldMem<typename Patch1::IdxRangeBS12> function_1_coef_alloc(
            builder1.batched_spline_domain(idx_range_xy1));
    DField<typename Patch1::IdxRangeBS12> function_1_coef = get_field(function_1_coef_alloc);

    DFieldMem<typename Patch1::IdxRangeBS12> function_1_coef_expected_alloc(
            builder1.batched_spline_domain(idx_range_xy1));
    DField<typename Patch1::IdxRangeBS12> function_1_coef_expected
            = get_field(function_1_coef_expected_alloc);

    // --- patch 2
    DFieldMem<typename Patch2::IdxRangeBS12> function_2_coef_alloc(
            builder2.batched_spline_domain(idx_range_xy2));
    DField<typename Patch2::IdxRangeBS12> function_2_coef = get_field(function_2_coef_alloc);

    DFieldMem<typename Patch2::IdxRangeBS12> function_2_coef_expected_alloc(
            builder2.batched_spline_domain(idx_range_xy2));
    DField<typename Patch2::IdxRangeBS12> function_2_coef_expected
            = get_field(function_2_coef_expected_alloc);

    // --- collection
    MultipatchDField<MultipatchIdxRangeSplineCoeff> function_coef(function_1_coef, function_2_coef);


    // Build the spline representations on each patch
    builder(function_coef,
            function_values,
            derivs_xmin,
            derivs_xmax,
            derivs_ymin,
            derivs_ymax,
            cross_derivs_min1_min2,
            cross_derivs_max1_min2,
            cross_derivs_min1_max2,
            cross_derivs_max1_max2);



    // Check the results are the same than with one by one spline building
    builder1(
            function_1_coef_expected,
            get_const_field(function_1),
            std::optional(get_const_field(derivs_xmin1)),
            std::optional(get_const_field(derivs_xmax1)),
            std::optional(get_const_field(derivs_ymin1)),
            std::optional(get_const_field(derivs_ymax1)),
            std::optional(get_const_field(cross_derivs_min1_min2_alloc1)),
            std::optional(get_const_field(cross_derivs_max1_min2_alloc1)),
            std::optional(get_const_field(cross_derivs_min1_max2_alloc1)),
            std::optional(get_const_field(cross_derivs_max1_max2_alloc1)));
    builder2(
            function_2_coef_expected,
            get_const_field(function_2),
            std::optional(get_const_field(derivs_xmin2)),
            std::optional(get_const_field(derivs_xmax2)),
            std::optional(get_const_field(derivs_ymin2)),
            std::optional(get_const_field(derivs_ymax2)),
            std::optional(get_const_field(cross_derivs_min1_min2_alloc2)),
            std::optional(get_const_field(cross_derivs_max1_min2_alloc2)),
            std::optional(get_const_field(cross_derivs_min1_max2_alloc2)),
            std::optional(get_const_field(cross_derivs_max1_max2_alloc2)));

    check_if_equal_to_expected(function_coef, function_1_coef_expected, function_2_coef_expected);
}


TEST_F(InterpolationBuilder2DCollectionTest, TwoPatches2DHermiteWithDerivField)
{
    ddc::init_discrete_space<GridX<1>>(
            SplineInterpPointsX<1, ddc::SplineBuilderClosure::HERMITE>::get_sampling<GridX<1>>());
    ddc::init_discrete_space<GridY<1>>(
            SplineInterpPointsY<1, ddc::SplineBuilderClosure::HERMITE>::get_sampling<GridY<1>>());

    ddc::init_discrete_space<GridX<2>>(
            SplineInterpPointsX<2, ddc::SplineBuilderClosure::HERMITE>::get_sampling<GridX<2>>());
    ddc::init_discrete_space<GridY<2>>(
            SplineInterpPointsY<2, ddc::SplineBuilderClosure::HERMITE>::get_sampling<GridY<2>>());

    IdxRange<GridX<1>> const idx_range_x1
            = SplineInterpPointsX<1, ddc::SplineBuilderClosure::HERMITE>::get_domain<GridX<1>>();
    IdxRange<GridY<1>> const idx_range_y1
            = SplineInterpPointsY<1, ddc::SplineBuilderClosure::HERMITE>::get_domain<GridY<1>>();

    IdxRange<GridX<2>> const idx_range_x2
            = SplineInterpPointsX<2, ddc::SplineBuilderClosure::HERMITE>::get_domain<GridX<2>>();
    IdxRange<GridY<2>> const idx_range_y2
            = SplineInterpPointsY<2, ddc::SplineBuilderClosure::HERMITE>::get_domain<GridY<2>>();

    IdxRange<GridX<1>, GridY<1>> const idx_range_xy1(idx_range_x1, idx_range_y1);
    IdxRange<GridX<2>, GridY<2>> const idx_range_xy2(idx_range_x2, idx_range_y2);

    // List of spline builders
    SplineXYBuilder<1, ddc::SplineBuilderClosure::HERMITE> builder1(idx_range_xy1);
    SplineXYBuilder<2, ddc::SplineBuilderClosure::HERMITE> builder2(idx_range_xy2);

    // Collection of builders for each patch
    SplineBuilderCollectionXY<ddc::SplineBuilderClosure::HERMITE> builder(builder1, builder2);


    // Function tests
    // --- patch 1
    DerivFieldMem<double, IdxRangeDerivOnPatch<Patch1>, 1> function_and_derivs_1_alloc(
            idx_range_xy1);
    DerivField<double, IdxRangeDerivOnPatch<Patch1>> function_and_derivs_1
            = get_field(function_and_derivs_1_alloc);

    // --- patch 2
    DerivFieldMem<double, IdxRangeDerivOnPatch<Patch2>, 1> function_and_derivs_2_alloc(
            idx_range_xy2);
    DerivField<double, IdxRangeDerivOnPatch<Patch2>> function_and_derivs_2
            = get_field(function_and_derivs_2_alloc);

    initialise_2D_functions(
            function_and_derivs_1.get_values_field(),
            function_and_derivs_2.get_values_field());

    // Initialise first derivatives on Patch1
    const Idx<ddc::Deriv<X<1>>> i_dx1(1);
    const Idx<ddc::Deriv<Y<1>>> i_dy1(1);
    const Idx<GridX<1>> idx_xmin1 = idx_range_x1.front();
    const Idx<GridX<1>> idx_xmax1 = idx_range_x1.back();
    const Idx<GridY<1>> idx_ymin1 = idx_range_y1.front();
    const Idx<GridY<1>> idx_ymax1 = idx_range_y1.back();
    const Idx<ddc::Deriv<X<1>>, GridX<1>> idx_slice_dx1_min(i_dx1, idx_xmin1);
    const Idx<ddc::Deriv<X<1>>, GridX<1>> idx_slice_dx1_max(i_dx1, idx_xmax1);
    const Idx<GridY<1>, ddc::Deriv<Y<1>>> idx_slice_dy1_min(idx_ymin1, i_dy1);
    const Idx<GridY<1>, ddc::Deriv<Y<1>>> idx_slice_dy1_max(idx_ymax1, i_dy1);
    double const xmin1 = ddc::coordinate(idx_xmin1);
    double const xmax1 = ddc::coordinate(idx_xmax1);
    double const ymin1 = ddc::coordinate(idx_ymin1);
    double const ymax1 = ddc::coordinate(idx_ymax1);
    ddc::parallel_fill(function_and_derivs_1[idx_slice_dx1_min], Kokkos::cos(xmin1));
    ddc::parallel_fill(function_and_derivs_1[idx_slice_dx1_max], Kokkos::cos(xmax1));
    ddc::parallel_fill(function_and_derivs_1[idx_slice_dy1_min], -Kokkos::sin(ymin1));
    ddc::parallel_fill(function_and_derivs_1[idx_slice_dy1_max], -Kokkos::sin(ymax1));

    // Initialise first derivatives on Patch2
    Idx<ddc::Deriv<X<2>>> i_dx2(1);
    Idx<ddc::Deriv<Y<2>>> i_dy2(1);
    const Idx<GridX<2>> idx_xmin2 = idx_range_x2.front();
    const Idx<GridX<2>> idx_xmax2 = idx_range_x2.back();
    const Idx<GridY<2>> idx_ymin2 = idx_range_y2.front();
    const Idx<GridY<2>> idx_ymax2 = idx_range_y2.back();
    const Idx<ddc::Deriv<X<2>>, GridX<2>> idx_slice_dx2_min(i_dx2, idx_xmin2);
    const Idx<ddc::Deriv<X<2>>, GridX<2>> idx_slice_dx2_max(i_dx2, idx_xmax2);
    const Idx<GridY<2>, ddc::Deriv<Y<2>>> idx_slice_dy2_min(idx_ymin2, i_dy2);
    const Idx<GridY<2>, ddc::Deriv<Y<2>>> idx_slice_dy2_max(idx_ymax2, i_dy2);
    initialise_2D_derivatives_2(
            function_and_derivs_2[idx_slice_dx2_min],
            function_and_derivs_2[idx_slice_dx2_max],
            function_and_derivs_2[idx_slice_dy2_min],
            function_and_derivs_2[idx_slice_dy2_max]);

    // Initialise cross-derivatives on Patch1
    const Idx<ddc::Deriv<X<1>>, ddc::Deriv<Y<1>>, GridX<1>, GridY<1>>
            idx_slice_dxy1_min_min(i_dx1, i_dy1, idx_xmin1, idx_ymin1);
    const Idx<ddc::Deriv<X<1>>, ddc::Deriv<Y<1>>, GridX<1>, GridY<1>>
            idx_slice_dxy1_min_max(i_dx1, i_dy1, idx_xmin1, idx_ymax1);
    const Idx<ddc::Deriv<X<1>>, ddc::Deriv<Y<1>>, GridX<1>, GridY<1>>
            idx_slice_dxy1_max_min(i_dx1, i_dy1, idx_xmax1, idx_ymin1);
    const Idx<ddc::Deriv<X<1>>, ddc::Deriv<Y<1>>, GridX<1>, GridY<1>>
            idx_slice_dxy1_max_max(i_dx1, i_dy1, idx_xmax1, idx_ymax1);
    ddc::parallel_fill(function_and_derivs_1[idx_slice_dxy1_min_min], 0.0);
    ddc::parallel_fill(function_and_derivs_1[idx_slice_dxy1_min_max], 0.0);
    ddc::parallel_fill(function_and_derivs_1[idx_slice_dxy1_max_min], 0.0);
    ddc::parallel_fill(function_and_derivs_1[idx_slice_dxy1_max_max], 0.0);

    // Initialise cross-derivatives on Patch12
    const Idx<ddc::Deriv<X<2>>, ddc::Deriv<Y<2>>, GridX<2>, GridY<2>>
            idx_slice_dxy2_min_min(i_dx2, i_dy2, idx_xmin2, idx_ymin2);
    const Idx<ddc::Deriv<X<2>>, ddc::Deriv<Y<2>>, GridX<2>, GridY<2>>
            idx_slice_dxy2_min_max(i_dx2, i_dy2, idx_xmin2, idx_ymax2);
    const Idx<ddc::Deriv<X<2>>, ddc::Deriv<Y<2>>, GridX<2>, GridY<2>>
            idx_slice_dxy2_max_min(i_dx2, i_dy2, idx_xmax2, idx_ymin2);
    const Idx<ddc::Deriv<X<2>>, ddc::Deriv<Y<2>>, GridX<2>, GridY<2>>
            idx_slice_dxy2_max_max(i_dx2, i_dy2, idx_xmax2, idx_ymax2);
    double const xmin2 = ddc::coordinate(idx_range_x2.front());
    double const xmax2 = ddc::coordinate(idx_range_x2.back());
    double const ymin2 = ddc::coordinate(idx_range_y2.front());
    double const ymax2 = ddc::coordinate(idx_range_y2.back());
    ddc::parallel_fill(
            function_and_derivs_2[idx_slice_dxy2_min_min],
            2.
                    * (Kokkos::cos(2. * xmin2 * ymin2)
                       - 2. * xmin2 * ymin2 * Kokkos::sin(2. * xmin2 * ymin2)));
    ddc::parallel_fill(
            function_and_derivs_2[idx_slice_dxy2_max_min],
            2.
                    * (Kokkos::cos(2. * xmax2 * ymin2)
                       - 2. * xmax2 * ymin2 * Kokkos::sin(2. * xmax2 * ymin2)));
    ddc::parallel_fill(
            function_and_derivs_2[idx_slice_dxy2_min_max],
            2.
                    * (Kokkos::cos(2. * xmin2 * ymax2)
                       - 2. * xmin2 * ymax2 * Kokkos::sin(2. * xmin2 * ymax2)));
    ddc::parallel_fill(
            function_and_derivs_2[idx_slice_dxy2_max_max],
            2.
                    * (Kokkos::cos(2. * xmax2 * ymax2)
                       - 2. * xmax2 * ymax2 * Kokkos::sin(2. * xmax2 * ymax2)));

    // --- collection of function and its derivatives on each patch
    MultipatchDDerivField<MultipatchIdxRangeDeriv>
            functions_and_derivs(function_and_derivs_1, function_and_derivs_2);

    // Spline representations
    // --- patch 1
    DFieldMem<typename Patch1::IdxRangeBS12> function_1_coef_expected_alloc(
            batched_basis_idx_range(builder1, idx_range_xy1));
    DField<typename Patch1::IdxRangeBS12> function_1_coef_expected
            = get_field(function_1_coef_expected_alloc);

    // --- patch 2
    DFieldMem<typename Patch2::IdxRangeBS12> function_2_coef_expected_alloc(
            batched_basis_idx_range(builder2, idx_range_xy2));
    DField<typename Patch2::IdxRangeBS12> function_2_coef_expected
            = get_field(function_2_coef_expected_alloc);

    // --- collection
    MultipatchIdxRange12 idx_ranges(idx_range_xy1, idx_range_xy2);
    MultipatchDFieldMem<MultipatchIdxRangeSplineCoeff> function_coef_alloc(
            batched_basis_idx_range(builder, idx_ranges));
    MultipatchDField<MultipatchIdxRangeSplineCoeff> function_coef(function_coef_alloc);


    // Build the spline representations on each patch
    builder(function_coef, get_const_field(functions_and_derivs));

    // Check the results are the same than with one by one spline building
    SplineBuilderDerivField2D<
            Kokkos::DefaultExecutionSpace,
            BSplinesX<1>,
            BSplinesY<1>,
            GridX<1>,
            GridY<1>,
            ddc::SplineBuilderClosure::HERMITE,
            ddc::SplineBuilderClosure::HERMITE,
            ddc::SplineBuilderClosure::HERMITE,
            ddc::SplineBuilderClosure::HERMITE>
            apply_builder_1(builder1);
    apply_builder_1(function_1_coef_expected, function_and_derivs_1);

    SplineBuilderDerivField2D<
            Kokkos::DefaultExecutionSpace,
            BSplinesX<2>,
            BSplinesY<2>,
            GridX<2>,
            GridY<2>,
            ddc::SplineBuilderClosure::HERMITE,
            ddc::SplineBuilderClosure::HERMITE,
            ddc::SplineBuilderClosure::HERMITE,
            ddc::SplineBuilderClosure::HERMITE>
            apply_builder_2(builder2);
    apply_builder_2(function_2_coef_expected, function_and_derivs_2);

    check_if_equal_to_expected(function_coef, function_1_coef_expected, function_2_coef_expected);
}


/*
    The collection is used with builders which are not spline builders.
 */
TEST_F(InterpolationBuilder2DCollectionTest, TwoPatches2DNonSplineBuilder)
{
    typename Patch1::IdxRange12 const idx_range_xy1 = init_lagrange_patch<Patch1>(
            Coord<X<1>>(0.0),
            Coord<X<1>>(2 * M_PI),
            10,
            Coord<Y<1>>(0.0),
            Coord<Y<1>>(1.0),
            12);
    typename Patch2::IdxRange12 const idx_range_xy2 = init_lagrange_patch<Patch2>(
            Coord<X<2>>(2 * M_PI),
            Coord<X<2>>(4 * M_PI),
            6,
            Coord<Y<2>>(0.0),
            Coord<Y<2>>(1.0),
            8);

    // List of builders
    IdentityXYBuilder<Patch1> const builder1;
    IdentityXYBuilder<Patch2> const builder2;

    // Collection of builders for each patch
    IdentityBuilderCollectionXY builder(builder1, builder2);

    // Function tests
    DFieldMem<typename Patch1::IdxRange12> function_1_alloc(idx_range_xy1);
    DField<typename Patch1::IdxRange12> function_1 = get_field(function_1_alloc);
    DFieldMem<typename Patch2::IdxRange12> function_2_alloc(idx_range_xy2);
    DField<typename Patch2::IdxRange12> function_2 = get_field(function_2_alloc);

    initialise_2D_functions(function_1, function_2);

    MultipatchDConstField<MultipatchIdxRange12>
            function_values(get_const_field(function_1), get_const_field(function_2));

    // Interpolation coefficients
    MultipatchIdxRange12 idx_ranges(idx_range_xy1, idx_range_xy2);
    MultipatchDFieldMem<MultipatchIdxRangeIdentityCoeff> function_coef_alloc(
            batched_basis_idx_range(builder, idx_ranges));
    MultipatchDField<MultipatchIdxRangeIdentityCoeff> function_coef(function_coef_alloc);

    DFieldMem<IdxRangeIdentityCoeff<Patch1>> function_1_coef_expected_alloc(
            batched_basis_idx_range(builder1, idx_range_xy1));
    DFieldMem<IdxRangeIdentityCoeff<Patch2>> function_2_coef_expected_alloc(
            batched_basis_idx_range(builder2, idx_range_xy2));

    // Build the interpolation coefficients on each patch
    builder(function_coef, function_values);

    // Check the results are the same as when building one by one
    builder1(get_field(function_1_coef_expected_alloc), get_const_field(function_1));
    builder2(get_field(function_2_coef_expected_alloc), get_const_field(function_2));

    EXPECT_LE(
            max_abs_difference(
                    function_coef.get<Patch1>(),
                    get_field(function_1_coef_expected_alloc)),
            1e-15);
    EXPECT_LE(
            max_abs_difference(
                    function_coef.get<Patch2>(),
                    get_field(function_2_coef_expected_alloc)),
            1e-15);
}


/*
    The collection is used with builders which are not spline builders. The values are
    provided in DerivFields. The derivatives are ignored by the builders.
 */
TEST_F(InterpolationBuilder2DCollectionTest, TwoPatches2DNonSplineBuilderWithDerivField)
{
    typename Patch1::IdxRange12 const idx_range_xy1 = init_lagrange_patch<Patch1>(
            Coord<X<1>>(0.0),
            Coord<X<1>>(2 * M_PI),
            10,
            Coord<Y<1>>(0.0),
            Coord<Y<1>>(1.0),
            12);
    typename Patch2::IdxRange12 const idx_range_xy2 = init_lagrange_patch<Patch2>(
            Coord<X<2>>(2 * M_PI),
            Coord<X<2>>(4 * M_PI),
            6,
            Coord<Y<2>>(0.0),
            Coord<Y<2>>(1.0),
            8);

    // List of builders
    IdentityXYBuilder<Patch1> const builder1;
    IdentityXYBuilder<Patch2> const builder2;

    // Collection of builders for each patch
    IdentityBuilderCollectionXY builder(builder1, builder2);

    // Function tests (the derivatives are not initialised as they are not used)
    DerivFieldMem<double, IdxRangeDerivOnPatch<Patch1>, 1> function_and_derivs_1_alloc(
            idx_range_xy1);
    DerivField<double, IdxRangeDerivOnPatch<Patch1>> function_and_derivs_1
            = get_field(function_and_derivs_1_alloc);
    DerivFieldMem<double, IdxRangeDerivOnPatch<Patch2>, 1> function_and_derivs_2_alloc(
            idx_range_xy2);
    DerivField<double, IdxRangeDerivOnPatch<Patch2>> function_and_derivs_2
            = get_field(function_and_derivs_2_alloc);

    initialise_2D_functions(
            function_and_derivs_1.get_values_field(),
            function_and_derivs_2.get_values_field());

    MultipatchDDerivField<MultipatchIdxRangeDeriv>
            functions_and_derivs(function_and_derivs_1, function_and_derivs_2);

    // Interpolation coefficients
    MultipatchIdxRange12 idx_ranges(idx_range_xy1, idx_range_xy2);
    MultipatchDFieldMem<MultipatchIdxRangeIdentityCoeff> function_coef_alloc(
            batched_basis_idx_range(builder, idx_ranges));
    MultipatchDField<MultipatchIdxRangeIdentityCoeff> function_coef(function_coef_alloc);

    DFieldMem<IdxRangeIdentityCoeff<Patch1>> function_1_coef_expected_alloc(
            batched_basis_idx_range(builder1, idx_range_xy1));
    DFieldMem<IdxRangeIdentityCoeff<Patch2>> function_2_coef_expected_alloc(
            batched_basis_idx_range(builder2, idx_range_xy2));

    // Build the interpolation coefficients on each patch
    builder(function_coef, get_const_field(functions_and_derivs));

    // Check the results are the same as when building one by one from the values
    builder1(
            get_field(function_1_coef_expected_alloc),
            get_const_field(function_and_derivs_1.get_values_field()));
    builder2(
            get_field(function_2_coef_expected_alloc),
            get_const_field(function_and_derivs_2.get_values_field()));

    EXPECT_LE(
            max_abs_difference(
                    function_coef.get<Patch1>(),
                    get_field(function_1_coef_expected_alloc)),
            1e-15);
    EXPECT_LE(
            max_abs_difference(
                    function_coef.get<Patch2>(),
                    get_field(function_2_coef_expected_alloc)),
            1e-15);
}


/*
    The collection is used with spline builders which are periodic along the second dimension.
 */
TEST(InterpolationBuilder2DCollectionPeriodicTest, TwoPatches2DPeriodicDim2)
{
    using namespace periodic_dim2;
    using P1 = typename onion_shape_non_uniform_2d_2patches::Patch1;
    using P2 = typename onion_shape_non_uniform_2d_2patches::Patch2;

    typename P1::IdxRange12 const idx_range_1 = init_patch<P1>(0.0, 1.0, 8);
    typename P2::IdxRange12 const idx_range_2 = init_patch<P2>(1.0, 2.0, 10);

    Builder<P1> const builder1(idx_range_1);
    Builder<P2> const builder2(idx_range_2);
    InterpolationBuilder2DCollection<
            ddc::TypeSeq<P1, P2>,
            ddc::TypeSeq<Builder<P1>, Builder<P2>>> const builder(builder1, builder2);

    DFieldMem<typename P1::IdxRange12> function_1_alloc(idx_range_1);
    DFieldMem<typename P2::IdxRange12> function_2_alloc(idx_range_2);
    fill_function<P1>(get_field(function_1_alloc));
    fill_function<P2>(get_field(function_2_alloc));

    MultipatchDConstField<MultipatchType<IdxRangeOnPatch, P1, P2>>
            function_values(get_const_field(function_1_alloc), get_const_field(function_2_alloc));

    // Build with the collection
    MultipatchType<IdxRangeOnPatch, P1, P2> idx_ranges(idx_range_1, idx_range_2);
    MultipatchDFieldMem<MultipatchType<IdxRangeBSOnPatch, P1, P2>> function_coef_alloc(
            builder.batched_basis_idx_range(idx_ranges));
    MultipatchDField<MultipatchType<IdxRangeBSOnPatch, P1, P2>> function_coef(function_coef_alloc);
    builder(function_coef, function_values);

    // Build one by one
    DFieldMem<typename P1::IdxRangeBS12> function_1_coef_expected(
            builder1.batched_spline_domain(idx_range_1));
    DFieldMem<typename P2::IdxRangeBS12> function_2_coef_expected(
            builder2.batched_spline_domain(idx_range_2));
    builder1(get_field(function_1_coef_expected), get_const_field(function_1_alloc));
    builder2(get_field(function_2_coef_expected), get_const_field(function_2_alloc));

    EXPECT_LE(
            max_abs_difference(function_coef.get<P1>(), get_field(function_1_coef_expected)),
            1e-12);
    EXPECT_LE(
            max_abs_difference(function_coef.get<P2>(), get_field(function_2_coef_expected)),
            1e-12);
}
