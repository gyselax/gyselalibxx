// SPDX-License-Identifier: MIT
#pragma once

#include <Kokkos_Profiling_ScopedRegion.hpp>

#include "ddc_alias_inline_functions.hpp"
#include "ddc_aliases.hpp"
#include "ddc_helper.hpp"
#include "for_each_patch.hpp"
#include "i_interpolation.hpp"
#include "i_interpolation_builder.hpp"
#include "i_interpolation_evaluator.hpp"
#include "indexed_tensor.hpp"
#include "l_norm_tools.hpp"
#include "metric_tensor_evaluator.hpp"
#include "multipatch_field.hpp"
#include "multipatch_field_mem.hpp"
#include "multipatch_type.hpp"
#include "vector_field.hpp"
#include "vector_field_mem.hpp"

namespace bsl_advection_polar {

/**
 * @brief Value of the UnifyCentrePtPatches template parameter of BslAdvectionPolar
 * which requests that the values at the centre point be unified on a single patch geometry.
 */
using UnifyCentrePtTrue = ddc::TypeSeq<ddc::TypeSeq<>>;

/**
 * @brief Value of the UnifyCentrePtPatches template parameter of BslAdvectionPolar
 * which requests that the values at the centre point are left unchanged.
 */
using UnifyCentrePtFalse = ddc::TypeSeq<>;

} // namespace bsl_advection_polar


/**
 * @brief Define an advection operator on 2D @f$(r, \theta)@f$ domain.
 *
 * The advection operator uses a backward semi-Lagrangian method. The method is based on
 * the property that the solution is constant along the characteristics.
 *
 * For the following equation:
 * @f$\partial_t f(t,x) + A(t, x) \cdot \nabla_x f(t,x) = 0,  @f$
 *
 * we write the characteristics:
 * @f$ \partial_t X(t; s, x) = A(t, X(t; s, x)), \qquad \text{ with } X(s; s, x) = x. @f$
 *
 * Then the property gives us:
 * @f$ f(t, x) = f(0, X(t; 0, x)), \quad \forall t. @f$
 *
 *
 * So the first step of the advection operator is to compute the feet of the characteristics
 * @f$ X(t; t+\Delta t, x_i) @f$ for each mesh point @f$ x_i @f$.
 *
 * For the second step, we interpolate the function at the computed feet of the characteristics, 
 * and obtain the function at the next time step: 
 * @f$ f(t + \Delta t, x) = f(t, X(t; t+\Delta, x))@f$.
 *
 *
 * Different time integration methods are implemented to solve the equation of the characteristics.
 * They are defined in the IPolarFootFinder class.
 *
 * The feet can be advected on different domains (physical domain or pseudo-physical domain)
 * which are determined in the PolarFootFinder operator.
 *
 * The interpolation of the function is always done in the logical domain,
 * where the interpolation is defined.
 *
 * The operator can be used on a single patch or on a multipatch geometry. In the multipatch
 * case the interpolation is a multipatch interpolation (e.g. MultipatchInterpolation2D),
 * the foot finder acts on a MultipatchType of index ranges, and all the patches must be
 * defined on the same logical continuous dimensions (e.g. onion geometries). The feet
 * of the characteristics may then be located on a different patch from the mesh point.
 *
 * @tparam FootFinder The operator which computes the feet of the characteristics.
 * @tparam LogicalToPhysicalMapping The mapping from the logical domain to the physical domain.
 * @tparam Interpolator2D The interpolation used to interpolate the function at the feet.
 * @tparam UnifyCentrePtPatches A TypeSeq of the patches on which the values at the centre
 *          point (r = 0) are unified after the advection.
 *          The values on all these patches are set to the value found at the first point of
 *          the first patch in the TypeSeq. If the TypeSeq is empty then the values are not
 *          unified. Such an empty TypeSeq is provided by bsl_advection_polar::UnifyCentrePtFalse.
 *          In the single patch case use bsl_advection_polar::UnifyCentrePtTrue to activate the central unification.
 *
 * @see IPolarFootFinder
 */
template <
        class FootFinder,
        class LogicalToPhysicalMapping,
        concepts::Interpolation Interpolator2D,
        ddc::concepts::type_seq UnifyCentrePtPatches = bsl_advection_polar::UnifyCentrePtTrue>
class BslAdvectionPolar
{
    static constexpr bool is_multipatch = is_multipatch_interpolation_v<Interpolator2D>;

    using IdxRangeBatched = typename FootFinder::IdxRangeOperator;

    using MemorySpace = typename FootFinder::memory_space;
    using ExecSpace = typename FootFinder::ExecSpace;

    using Builder2D = typename Interpolator2D::BuilderType;
    using Evaluator2D = typename Interpolator2D::EvaluatorType;

    using BuilderTraits = InterpolationBuilderTraits<Builder2D>;
    using EvaluatorTraits = InterpolationEvaluatorTraits<Evaluator2D>;

    // All the patches are defined on the same continuous dimensions.
    using CoordRTheta = typename LogicalToPhysicalMapping::CoordArg;
    using R = typename CoordWithOPoint<CoordRTheta>::curvilinear_tag_r;
    using Theta = typename CoordWithOPoint<CoordRTheta>::curvilinear_tag_theta;

    using DataType = typename BuilderTraits::data_type;

    // The grids on which the function is defined on a given patch.
    template <class IdxRangeBatchedOnPatch>
    using GridR = find_grid_t<R, ddc::to_type_seq_t<IdxRangeBatchedOnPatch>>;
    template <class IdxRangeBatchedOnPatch>
    using GridTheta = find_grid_t<Theta, ddc::to_type_seq_t<IdxRangeBatchedOnPatch>>;

    // The batch dimensions (identical on all patches) of the index range on a given patch.
    template <class IdxRangeBatchedOnPatch>
    using IdxRangeBatch = ddc::remove_dims_of_t<
            IdxRangeBatchedOnPatch,
            GridR<IdxRangeBatchedOnPatch>,
            GridTheta<IdxRangeBatchedOnPatch>>;

    using IdxRangeCoeffBatched =
            typename BuilderTraits::template batched_basis_idx_range_type<IdxRangeBatched>;

    using DFieldFDistribu =
            typename EvaluatorTraits::template FieldMemEvaluation<IdxRangeBatched>::span_type;

    using DFieldMemCoeffs = typename EvaluatorTraits::template FieldMemCoeff<IdxRangeBatched>;
    using DConstFieldCoeffs = DFieldMemCoeffs::view_type;

    using DVectorConstFieldAdvection = vectorised_t<
            typename BuilderTraits::template FieldMemInterpolation<IdxRangeBatched>::view_type,
            VectorIndexSet<typename FootFinder::AdvDim1, typename FootFinder::AdvDim2>>;

private:
    Builder2D const& m_builder_2d;

    Evaluator2D const& m_evaluator_2d;

    FootFinder& m_find_feet_method;

    LogicalToPhysicalMapping const& m_logical_to_physical_mapping;

    std::optional<IdxRangeBatched> m_idx_range_advected_points;

public:
    /**
     * @brief Instantiate an advection operator.
     *
     * @param[in] interpolator_2d
     *      The interpolation object used to interpolate the function once
     *      at the feet of the characteristics.
     * @param[in] foot_finder
     *      An IFootFinder which computes the feet of the characteristics.
     * @param[in] logical_to_physical_mapping
     *      The mapping function from the logical domain to the physical
     *      domain.
     * @param[in] idx_range_advected_points
     *      The index range of the parts of the distribution function which are
     *      modified. This allows regions (e.g. boundary regions) to remain constant.
     */
    BslAdvectionPolar(
            Interpolator2D const& interpolator_2d,
            FootFinder& foot_finder,
            LogicalToPhysicalMapping const& logical_to_physical_mapping,
            std::optional<IdxRangeBatched> idx_range_advected_points = std::nullopt)
        : m_builder_2d(interpolator_2d.get_builder())
        , m_evaluator_2d(interpolator_2d.get_evaluator())
        , m_find_feet_method(foot_finder)
        , m_logical_to_physical_mapping(logical_to_physical_mapping)
        , m_idx_range_advected_points(idx_range_advected_points)
    {
    }

    ~BslAdvectionPolar() = default;


    /**
     * @brief Advect a function over a time step dt with the given advection field
     * along the physical directions. 
     *
     * @param [in, out] allfdistribu
     *      A Field containing the values of the function we want to advect.
     * @param [in] advection_field
     *      A field of vectors defined on the Cartesian basis containing the values
     *      of the advection field at each point on the logical grid.
     * @param [in] dt
     *      A time step used.
     *
     * @return A Field to allfdistribu advected on the time step given.
     */
    DFieldFDistribu operator()(
            DFieldFDistribu allfdistribu,
            DVectorConstFieldAdvection advection_field,
            double dt) const
    {
        Kokkos::Profiling::ScopedRegion region("(GSLX) BslAdvectionPolar");

        // Pre-allocate coefficient storage
        DFieldMemCoeffs coefs_alloc(
                batched_basis_idx_range(m_builder_2d, get_idx_range(allfdistribu)));

        // Compute the feet of the characteristics at tn -----------------------------------------
        typename FootFinder::ElementwiseOperator find_foot_alloc
                = m_find_feet_method(get_const_field(advection_field));
        typename FootFinder::ElementwiseOperator::GPUCompat find_foot = find_foot_alloc(dt);

        // Interpolate the function on the feet of the characteristics. --------------------------
        // The coefficients are computed on all the patches before any value is overwritten.
        m_builder_2d(get_field(coefs_alloc), get_const_field(allfdistribu));

        Evaluator2D const& evaluator_2d_proxy = m_evaluator_2d;

        DConstFieldCoeffs coefs = get_const_field(coefs_alloc);

        IdxRangeBatched const idx_range_advected_points
                = m_idx_range_advected_points.value_or(get_idx_range(allfdistribu));

        if constexpr (is_multipatch) {
            for_each_patch(typename IdxRangeBatched::PatchOrdering(), [&]<class Patch>() {
                advect_on_patch(
                        allfdistribu.template get<Patch>(),
                        idx_range_advected_points.template get<Patch>(),
                        find_foot,
                        evaluator_2d_proxy,
                        coefs);
            });
            if constexpr (!std::is_same_v<UnifyCentrePtPatches, ddc::TypeSeq<>>) {
                static_assert(
                        !is_multipatch
                        || ddc::type_seq_contains_v<
                                UnifyCentrePtPatches,
                                typename IdxRangeBatched::PatchOrdering>);
                using PatchRef = ddc::type_seq_element_t<0, UnifyCentrePtPatches>;
                using IdxRangeBatchedRef = IdxRangeBatched::template TypeOnPatch<PatchRef>;
                using IdxBatchedRef = typename IdxRangeBatchedRef::discrete_element_type;
                IdxBatchedRef front_idx = get_index_range(allfdistribu).front();
                Idx<GridR<IdxRangeBatchedRef>> r0_idx(front_idx);
                if (std::fabs(ddc::coordinate(r0_idx)) < 1e-15) {
                    DataType centre_value = ddcHelper::get_value_on_host(
                            get_const_field(allfdistribu.template get<PatchRef>()),
                            front_idx);
                    for_each_patch(UnifyCentrePtPatches(), [&]<class Patch>() {
                        unify_value_at_centre_pt_on_patch(
                                allfdistribu.template get<Patch>(),
                                centre_value);
                    });
                }
            }
        } else {
            advect_on_patch(
                    allfdistribu,
                    idx_range_advected_points,
                    find_foot,
                    evaluator_2d_proxy,
                    coefs);
            if constexpr (!std::is_same_v<UnifyCentrePtPatches, ddc::TypeSeq<>>) {
                using IdxBatched = typename IdxRangeBatched::discrete_element_type;
                IdxBatched front_idx = get_idx_range(allfdistribu).front();
                Idx<GridR<IdxRangeBatched>> r0_idx(front_idx);
                if (std::fabs(ddc::coordinate(r0_idx)) < 1e-15) {
                    DataType centre_value = ddcHelper::
                            get_value_on_host(get_const_field(allfdistribu), front_idx);
                    unify_value_at_centre_pt_on_patch(allfdistribu, centre_value);
                }
            }
        }

        return allfdistribu;
    }


    /**
     * @brief Advect the function on the points of one patch.
     *
     * The function at each point is replaced by the interpolation of the function at the
     * foot of the characteristic. The foot may be located on another patch.
     * In the single patch case, this function is called once on the whole index range.
     *
     * This function must be public to be used in a Kokkos lambda on GPU.
     *
     * @param[out] allfdistribu_on_patch The values of the function on the patch.
     * @param[in] idx_range_advected_points The batched index range of the advected points
     *      on the patch.
     * @param[in] find_foot The elementwise operator which computes the foot of the
     *      characteristic of each point.
     * @param[in] evaluator The evaluator of the interpolation.
     * @param[in] coefs The interpolation coefficients of the function (on all patches).
     */
    template <class IdxRangeBatchedOnPatch, class FindFoot>
    static void advect_on_patch(
            DField<IdxRangeBatchedOnPatch, MemorySpace> allfdistribu_on_patch,
            IdxRangeBatchedOnPatch const& idx_range_advected_points,
            FindFoot const& find_foot,
            Evaluator2D const& evaluator,
            DConstFieldCoeffs coefs)
    {
        using IdxBatched = typename IdxRangeBatchedOnPatch::discrete_element_type;
        using IdxBatch = typename IdxRangeBatch<IdxRangeBatchedOnPatch>::discrete_element_type;
        const std::source_location location = std::source_location::current();
        ddc::parallel_for_each(
                location.function_name(),
                ExecSpace(),
                idx_range_advected_points,
                KOKKOS_LAMBDA(IdxBatched const idx) {
                    IdxBatch const batch_idx(idx);
                    allfdistribu_on_patch(idx) = evaluator(find_foot(idx), coefs[batch_idx]);
                });
    }

    /**
     * @brief Replace the value at @f$  (r=0, \theta)@f$  point
     *  by the value at @f$ (r=0,0) @f$ for all @f$ \theta @f$.
     *
     *  For polar geometry, to ensure continuity at the centre point, we
     *  have to be sure that all the points for @f$ r = 0 @f$ have the same value.
     *  As the computation of the values of a table can induces machine errors,
     *  this function is useful to reset the values at the central point at
     *  the same value.
     *
     *  This function is only available on a single patch.
     *
     *  @param[in, out] values
     *      The table of values we want to unify at the central point.
     *  @param[in] centre_value
     *      The value at the central point.
     */
    template <class IdxRangeBatchedOnPatch>
    static void unify_value_at_centre_pt_on_patch(
            DField<IdxRangeBatchedOnPatch, MemorySpace> values,
            double centre_value)
    {
        using IdxRangeR = IdxRange<GridR<IdxRangeBatchedOnPatch>>;
        using IdxRangeTheta = IdxRange<GridTheta<IdxRangeBatchedOnPatch>>;
        using IdxR = Idx<GridR<IdxRangeBatchedOnPatch>>;
        using IdxTheta = Idx<GridTheta<IdxRangeBatchedOnPatch>>;
        using IdxBatch = typename IdxRangeBatch<IdxRangeBatchedOnPatch>::discrete_element_type;

        IdxRangeBatchedOnPatch full_idx_range = get_idx_range(values);
        IdxRangeBatch<IdxRangeBatched> const batched_idx_range(full_idx_range);
        IdxRangeR const r_idx_range(full_idx_range);
        IdxRangeTheta const theta_idx_range(full_idx_range);
        IdxR r0_idx = r_idx_range.front();
        IdxTheta theta0_idx = theta_idx_range.front();
        if (std::fabs(ddc::coordinate(r0_idx)) < 1e-15) {
            const std::source_location location = std::source_location::current();
            ddc::parallel_for_each(
                    location.function_name(),
                    ExecSpace(),
                    batched_idx_range,
                    KOKKOS_LAMBDA(const IdxBatch ib) {
                        for (IdxTheta itheta : theta_idx_range) {
                            values(ib, r0_idx, itheta) = centre_value;
                        }
                    });
        }
    }
};
