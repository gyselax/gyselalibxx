

# File bsl\_advection\_polar.hpp

[**File List**](files.md) **>** [**advection**](dir_b90fde0f10c67a9aef841a6e6700f1f6.md) **>** [**bsl\_advection\_polar.hpp**](bsl__advection__polar_8hpp.md)

[Go to the documentation of this file](bsl__advection__polar_8hpp.md)


```C++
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

using UnifyCentrePtTrue = ddc::TypeSeq<ddc::TypeSeq<>>;

using UnifyCentrePtFalse = ddc::TypeSeq<>;

} // namespace bsl_advection_polar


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
```


