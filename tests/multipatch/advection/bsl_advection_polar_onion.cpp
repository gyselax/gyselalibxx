// SPDX-License-Identifier: MIT
#include <type_traits>

#include <ddc/ddc.hpp>
#include <ddc/kernels/splines.hpp>

#include <gtest/gtest.h>

#include "2patches_2d_onion_shape_non_uniform.hpp"
#include "bsl_advection_polar.hpp"
#include "constant_extrapolation_rules_onion.hpp"
#include "ddc_aliases.hpp"
#include "ddc_helper.hpp"
#include "for_each_patch.hpp"
#include "l_norm_tools.hpp"
#include "multipatch_field.hpp"
#include "multipatch_field_mem.hpp"
#include "multipatch_spline_interpolation.hpp"
#include "multipatch_type.hpp"
#include "onion_patch_locator.hpp"
#include "physical_geometry.hpp"
#include "spline_testing_tools.hpp"
#include "vector_field.hpp"
#include "vector_index_tools.hpp"

namespace {

using Interpolation = MultipatchSplineInterpolator2D<
        PatchLocator<DeviceExecSpace>,
        ConstantExtrapolationRuleOnion<PatchLocator<DeviceExecSpace>>,
        SplineBoundaryClosure::Greville_Greville,
        SplineBoundaryClosure::Periodic>;

static_assert(is_multipatch_interpolation_v<Interpolation>);

/**
 * @brief A minimal foot finder for testing purposes. The foot of the characteristic is
 * computed with a single explicit Euler step in the logical (r, theta) space:
 * foot = x - dt * A(x).
 *
 * The advection field is therefore expressed on the logical (R, Theta) components.
 */
class EulerFootFinder
{
public:
    using IdxRangeOperator = MultipatchIdxRange;
    using ExecSpace = DeviceExecSpace;
    using memory_space = typename ExecSpace::memory_space;
    using AdvDim1 = R;
    using AdvDim2 = Theta;

    using AdvectionField = MultipatchDVectorConstField<
            MultipatchIdxRange,
            VectorIndexSet<AdvDim1, AdvDim2>,
            memory_space>;

    class ElementwiseOperator
    {
        AdvectionField m_advection_field;

    public:
        class GPUCompat
        {
            AdvectionField m_advection_field;
            double m_dt;

        public:
            GPUCompat(AdvectionField advection_field, double const dt)
                : m_advection_field(advection_field)
                , m_dt(dt)
            {
            }

            KOKKOS_FUNCTION Coord<R, Theta> operator()(typename Patch1::Idx12 const idx) const
            {
                return ddc::coordinate(idx) - m_dt * m_advection_field.template get<Patch1>()(idx);
            }

            KOKKOS_FUNCTION Coord<R, Theta> operator()(typename Patch2::Idx12 const idx) const
            {
                return ddc::coordinate(idx) - m_dt * m_advection_field.template get<Patch2>()(idx);
            }
        };

        explicit ElementwiseOperator(AdvectionField advection_field)
            : m_advection_field(advection_field)
        {
        }

        GPUCompat operator()(double const dt) const
        {
            return GPUCompat(m_advection_field, dt);
        }
    };

    template <class AdvectionFieldType>
    ElementwiseOperator operator()(AdvectionFieldType const& advection_field) const
    {
        return ElementwiseOperator(AdvectionField(advection_field));
    }
};

/**
 * @brief The radial velocity of the advection field v(r) = c (r - r_min) (r_max - r).
 *
 * It vanishes on the radial boundaries of the domain so the feet remain inside the domain.
 */
KOKKOS_INLINE_FUNCTION double radial_velocity(
        double const r,
        double const c,
        double const r_min,
        double const r_max)
{
    return c * (r - r_min) * (r_max - r);
}

/// Initialise the radial advection field A = (v(r), 0) on the grids of all the patches.
void initialise_radial_advection_field(
        MultipatchDVectorField<MultipatchIdxRange, VectorIndexSet<R, Theta>> advection_field,
        double const c,
        double const r_min,
        double const r_max)
{
    MultipatchDField<MultipatchIdxRange> advection_field_r = ddcHelper::get<R>(advection_field);
    MultipatchDField<MultipatchIdxRange> advection_field_theta
            = ddcHelper::get<Theta>(advection_field);
    parallel_for_each_patch(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(advection_field_r),
            KOKKOS_LAMBDA(IdxRuntimePatch<MultipatchIdxRange> const i) {
                visit_patch(i, [&]<class Patch>(typename Patch::Idx12 const idx) {
                    double const r = ddc::coordinate(typename Patch::Idx1(idx));
                    advection_field_r.template get<Patch>()(idx)
                            = radial_velocity(r, c, r_min, r_max);
                    advection_field_theta.template get<Patch>()(idx) = 0.0;
                });
            });
}

/**
 * @brief Initialise the expected advected function on the grids of all the patches:
 * f(r - dt v(r), theta), i.e. the test function evaluated at the feet computed
 * by the EulerFootFinder. With dt = 0 this is the initial function.
 */
void initialise_advected_function(
        MultipatchDField<MultipatchIdxRange> values,
        double const r_interface,
        double const dt,
        double const c,
        double const r_min,
        double const r_max)
{
    parallel_for_each_patch(
            Kokkos::DefaultExecutionSpace(),
            get_idx_range(values),
            KOKKOS_LAMBDA(IdxRuntimePatch<MultipatchIdxRange> const i) {
                visit_patch(i, [&]<class Patch>(typename Patch::Idx12 const idx) {
                    double const r = ddc::coordinate(typename Patch::Idx1(idx));
                    double const theta = ddc::coordinate(typename Patch::Idx2(idx));
                    double const r_foot = r - dt * radial_velocity(r, c, r_min, r_max);
                    values.template get<Patch>()(idx)
                            = r_foot * r_foot + (r_foot - r_interface) * Kokkos::sin(theta);
                });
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


TEST_F(BslAdvectionPolarMultipatchTest, EulerFootFinderRadialAdvection)
{
    double const r_interface = double(r1_max);
    double const r_min = double(r1_min);
    double const r_max = double(r2_max);

    // With these values the feet are displaced by up to ~0.08 towards the centre, so the
    // feet of the first rows of Patch2 are located on Patch1.
    double const c = 2.0;
    double const dt = 0.05;

    // Initialise the function and the expected result.
    MultipatchDFieldMem<MultipatchIdxRange> function_alloc(all_idx_ranges);
    MultipatchDFieldMem<MultipatchIdxRange> function_ref_alloc(all_idx_ranges);
    initialise_advected_function(get_field(function_alloc), r_interface, 0.0, c, r_min, r_max);
    initialise_advected_function(get_field(function_ref_alloc), r_interface, dt, c, r_min, r_max);

    // Radial advection field on the logical components.
    MultipatchVectorFieldMem<double, MultipatchIdxRange, VectorIndexSet<R, Theta>>
            advection_field_alloc(all_idx_ranges);
    initialise_radial_advection_field(get_field(advection_field_alloc), c, r_min, r_max);

    EulerFootFinder foot_finder;
    BslAdvectionPolar<
            EulerFootFinder,
            LogicalToPhysicalMapping,
            Interpolation,
            bsl_advection_polar::UnifyCentrePtFalse>
            advection(interpolation, foot_finder, to_physical_mapping);

    advection(get_field(function_alloc), get_const_field(advection_field_alloc), dt);

    // The feet located on the same patch as the mesh point keep the theta value of a grid
    // point of that patch, where the interpolation is exact (the function is quadratic in r).
    // The feet located on the other patch are evaluated at theta values which are not grid
    // points of that patch. The interpolation error there is bounded by
    // |r_foot - r_interface| * (interpolation error of sin(theta)) ~ 1e-4.
    double const err_1 = error_norm_inf(
            Kokkos::DefaultExecutionSpace(),
            get_const_field(function_alloc.get<Patch1>()),
            get_const_field(function_ref_alloc.get<Patch1>()));
    double const err_2 = error_norm_inf(
            Kokkos::DefaultExecutionSpace(),
            get_const_field(function_alloc.get<Patch2>()),
            get_const_field(function_ref_alloc.get<Patch2>()));
    EXPECT_LE(err_1, 1e-12);
    EXPECT_LE(err_2, 5e-4);
}
