// SPDX-License-Identifier: MIT
#include <ddc/ddc.hpp>
#include <ddc/kernels/splines.hpp>

#include <gtest/gtest.h>

#include "2patches_2d_onion_shape_non_uniform.hpp"
#include "bsl_advection_polar.hpp"
#include "constant_extrapolation_rules_onion.hpp"
#include "ddc_aliases.hpp"
#include "multipatch_field.hpp"
#include "multipatch_field_mem.hpp"
#include "multipatch_spline_interpolation.hpp"
#include "multipatch_type.hpp"
#include "onion_patch_locator.hpp"
#include "physical_geometry.hpp"
#include "spline_testing_tools.hpp"
#include "vector_index_tools.hpp"

namespace {

using Interpolation = MultipatchSplineInterpolator2D<
        PatchLocator<DeviceExecSpace>,
        ConstantExtrapolationRuleOnion<PatchLocator<DeviceExecSpace>>,
        SplineBoundaryClosure::Greville_Greville,
        SplineBoundaryClosure::Periodic>;

static_assert(is_multipatch_interpolation_v<Interpolation>);

/**
 * @brief A minimal foot finder for testing purposes. The foot of the characteristic of
 * each mesh point is the mesh point itself (i.e. the advection field is ignored).
 */
class IdentityFootFinder
{
public:
    using IdxRangeOperator = MultipatchIdxRange;
    using ExecSpace = DeviceExecSpace;
    using memory_space = typename ExecSpace::memory_space;
    using AdvDim1 = X;
    using AdvDim2 = Y;

    struct ElementwiseOperator
    {
        struct GPUCompat
        {
            template <class GridRad, class GridPol>
            KOKKOS_FUNCTION Coord<R, Theta> operator()(Idx<GridRad, GridPol> const idx) const
            {
                return ddc::coordinate(idx);
            }
        };

        GPUCompat operator()(double) const
        {
            return GPUCompat();
        }
    };

    template <class AdvectionField>
    ElementwiseOperator operator()(AdvectionField const&) const
    {
        return ElementwiseOperator();
    }
};

/**
 * @brief Initialise f(r, theta) = r^2 + (r - r_interface) sin(theta) on the grid of a patch.
 *
 * The function is constant along the interface between the patches. The points of Patch1
 * at the interface are located on Patch2 by the OnionPatchLocator so they are evaluated
 * on Patch2 at theta values which are not interpolation points of Patch2. The spline
 * representation is nevertheless exact there as the function is constant along the
 * interface.
 */
template <class Patch>
void initialise_function(DField<typename Patch::IdxRange12> values, double const r_interface)
{
    ddc::parallel_for_each(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(values),
            KOKKOS_LAMBDA(typename Patch::Idx12 const idx) {
                double const r = ddc::coordinate(typename Patch::Idx1(idx));
                double const theta = ddc::coordinate(typename Patch::Idx2(idx));
                values(idx) = r * r + (r - r_interface) * Kokkos::sin(theta);
            });
}

/// Compute the maximum absolute difference between two fields on a patch.
template <class Patch>
double max_abs_difference(
        DConstField<typename Patch::IdxRange12> values,
        DConstField<typename Patch::IdxRange12> reference)
{
    return ddc::parallel_transform_reduce(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(values),
            0.0,
            ddc::reducer::max<double>(),
            KOKKOS_LAMBDA(typename Patch::Idx12 const idx) {
                return Kokkos::abs(values(idx) - reference(idx));
            });
}

class BslAdvectionPolarMultipatchTest : public MultipatchSplineOnionShapeTest
{
protected:
    LogicalToPhysicalMapping const to_physical_mapping;
    PhysicalToLogicalMapping const to_logical_mapping;
    Interpolation const interpolation;

public:
    BslAdvectionPolarMultipatchTest()
        : to_physical_mapping()
        , to_logical_mapping()
        , interpolation(
                  all_idx_ranges,
                  PatchLocator<
                          DeviceExecSpace>(all_idx_ranges, to_physical_mapping, to_logical_mapping),
                  ConstantExtrapolationRuleOnion<PatchLocator<DeviceExecSpace>>(r1_min, r2_max))
    {
    }
};

} // namespace



TEST_F(BslAdvectionPolarMultipatchTest, IdentityFootFinder)
{
    double const r_interface = double(r1_max);

    // Initialise the function and a reference copy.
    MultipatchDFieldMem<MultipatchIdxRange> function_alloc(all_idx_ranges);
    MultipatchDFieldMem<MultipatchIdxRange> function_ref_alloc(all_idx_ranges);
    initialise_function<Patch1>(function_alloc.get<Patch1>(), r_interface);
    initialise_function<Patch2>(function_alloc.get<Patch2>(), r_interface);
    initialise_function<Patch1>(function_ref_alloc.get<Patch1>(), r_interface);
    initialise_function<Patch2>(function_ref_alloc.get<Patch2>(), r_interface);

    // The advection field is ignored by the IdentityFootFinder.
    MultipatchVectorFieldMem<double, MultipatchIdxRange, VectorIndexSet<X, Y>>
            advection_field_alloc(all_idx_ranges);

    IdentityFootFinder foot_finder;
    BslAdvectionPolar<IdentityFootFinder, LogicalToPhysicalMapping, Interpolation, false>
            advection(interpolation, foot_finder, to_physical_mapping);

    advection(get_field(function_alloc), get_const_field(advection_field_alloc), 0.1);

    // The feet are the mesh points so the function must be unchanged.
    double const err_1 = max_abs_difference<Patch1>(
            get_const_field(function_alloc.get<Patch1>()),
            get_const_field(function_ref_alloc.get<Patch1>()));
    double const err_2 = max_abs_difference<Patch2>(
            get_const_field(function_alloc.get<Patch2>()),
            get_const_field(function_ref_alloc.get<Patch2>()));
    EXPECT_LE(err_1, 1e-12);
    EXPECT_LE(err_2, 1e-12);
}
