// SPDX-License-Identifier: MIT
#pragma once
#include <ddc/ddc.hpp>

#include <Kokkos_Core.hpp>

#include "ddc_aliases.hpp"
#include "ddc_helper.hpp"
#include "multipatch_type.hpp"
#include "patch.hpp"

template <class MultipatchIdxRange>
class IdxRuntimePatch;

/**
 * @brief An index on one of several patches, where the patch is only known at run time.
 *
 * The type does not depend on the patch on which the index is found. This allows it to be
 * the argument of a non-generic KOKKOS_LAMBDA (CUDA forbids generic `__host__ __device__`
 * lambdas). The patch and the patch-specific index are recovered on device with visit_patch().
 *
 * Internally the index is stored as its position in the concatenation of the index ranges
 * of all the patches.
 *
 * E.g. `IdxRuntimePatch<MultipatchType<IdxRangeOnPatch, Patch1, Patch2>>` is the index type
 * for loops over a `MultipatchType<IdxRangeOnPatch, Patch1, Patch2>`.
 *
 * This class is designed to be used with parallel_for_each_patch.
 *
 * @tparam MultipatchIdxRange The type of the MultipatchType containing the index range on
 *          each patch.
 */
template <concepts::Patch... Patches, ddc::concepts::discrete_domain... IdxRanges>
class IdxRuntimePatch<detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>>
{
public:
    /// The type of the MultipatchType containing the index range on each patch.
    using multipatch_idx_range_type
            = detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>;

    /// The type of an index in the index range of the given patch.
    template <concepts::Patch Patch>
    using idx_on_patch =
            typename multipatch_idx_range_type::template TypeOnPatch<Patch>::discrete_element_type;

private:
    static constexpr std::size_t n_patches = sizeof...(Patches);

    multipatch_idx_range_type m_idx_ranges;
    /// The rank of the patch on which the index is found (in the order of Patches).
    std::size_t m_patch_rank;
    /// The position of the ND index in the ND index range of that patch. (0 <= linear_idx < idx_range.size())
    std::size_t m_linear_idx_on_patch;

public:
    /**
     * @brief Build the index.
     *
     * This class is designed to be used with parallel_for_each_patch. The function wraps a Kokkos loop
     * which provides a linear index. To avoid bad initialisation this class should not usually be
     * initialised directly.
     *
     * @param idx_ranges The index range on each patch.
     * @param linear_idx The position of the index in the concatenation of the index ranges,
     *          where the patches are ordered as in Patches and each index range is traversed
     *          in layout_right order. (0 <= linear_idx < (idx_range_1.size() + idx_range_2.size() + ...))
     */
    KOKKOS_FUNCTION IdxRuntimePatch(
            multipatch_idx_range_type const& idx_ranges,
            std::size_t linear_idx)
        : m_idx_ranges(idx_ranges)
        , m_patch_rank(0)
        , m_linear_idx_on_patch(linear_idx)
    {
        Kokkos::Array<std::size_t, n_patches> const n_points_on_patch {
                idx_ranges.template get<Patches>().size()...};
        while (m_patch_rank < n_patches
               && m_linear_idx_on_patch >= n_points_on_patch[m_patch_rank]) {
            m_linear_idx_on_patch -= n_points_on_patch[m_patch_rank];
            ++m_patch_rank;
        }
        KOKKOS_ASSERT(m_patch_rank < n_patches);
    }

    /**
     * @brief Check whether the index is found on the given patch.
     * @tparam Patch The patch.
     * @return True if the index is found on the patch.
     */
    template <class Patch>
    KOKKOS_FUNCTION bool on_patch() const
    {
        return m_patch_rank == ddc::type_seq_rank_v<Patch, ddc::TypeSeq<Patches...>>;
    }

    /**
     * @brief Get the index on the given patch. The index must be found on this patch
     * (see on_patch).
     * @tparam Patch The patch.
     * @return The index on the patch.
     */
    template <class Patch>
    KOKKOS_FUNCTION idx_on_patch<Patch> get() const
    {
        KOKKOS_ASSERT(on_patch<Patch>());
        return ddcHelper::get_idx_from_linear_index(
                m_idx_ranges.template get<Patch>(),
                m_linear_idx_on_patch);
    }
};

/**
 * @brief Call a function with the patch and the patch-specific index of an IdxRuntimePatch.
 *
 * The function is called as `func.template operator()<Patch>(idx)` for the patch on which
 * the index is found. If it is defined inline on device, it may be a lambda templated on the patch:
 * @code
 * visit_patch(i, [&]<class Patch>(typename Patch::Idx12 const idx) {...});
 * @endcode
 *
 * @param runtime_patch_idx The index.
 * @param func The function to be called.
 */
template <concepts::Patch... Patches, ddc::concepts::discrete_domain... IdxRanges, class Func>
KOKKOS_FUNCTION void visit_patch(
        IdxRuntimePatch<
                detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>> const&
                runtime_patch_idx,
        Func&& func)
{
    // The index is found on exactly one patch so the function is called once.
    ((runtime_patch_idx.template on_patch<Patches>() ? static_cast<void>(
              func.template operator()<Patches>(runtime_patch_idx.template get<Patches>()))
                                                     : void()),
     ...);
}

namespace detail {

/**
 * @brief The functor run in the kernel of parallel_for_each_patch.
 *
 * This is a named class (rather than a KOKKOS_LAMBDA) so that the library does not depend on
 * the restrictions on extended lambdas.
 *
 * @tparam IdxRuntimePatchType The type of the IdxRuntimePatch passed to the functor.
 * @tparam Functor The type of the user's functor.
 */
template <class IdxRuntimePatchType, class Functor>
class ParallelForEachPatchKernel
{
    using multipatch_idx_range_type = typename IdxRuntimePatchType::multipatch_idx_range_type;
    multipatch_idx_range_type m_idx_ranges;
    Functor m_functor;

public:
    /**
     * @brief Build the kernel.
     * @param idx_ranges The index range on each patch.
     * @param functor The user's functor.
     */
    ParallelForEachPatchKernel(multipatch_idx_range_type const& idx_ranges, Functor const& functor)
        : m_idx_ranges(idx_ranges)
        , m_functor(functor)
    {
    }

    /**
     * @brief Call the user's functor at a position in the concatenation of the index ranges.
     * @param linear_idx The position in the concatenation of the index ranges.
     */
    KOKKOS_FUNCTION void operator()(std::size_t linear_idx) const
    {
        m_functor(IdxRuntimePatchType(m_idx_ranges, linear_idx));
    }
};

} // namespace detail

/**
 * @brief Call a host function once for each patch.
 *
 * The function is called as `func.template operator()<Patch>()` for each patch in the order
 * in which they appear in the ddc::TypeSeq.
 *
 * Example:
 * @code
 * for_each_patch(PatchOrdering(), [&]<class Patch>() {
 *     auto field_host = ddc::create_mirror_view(potential.template get<Patch>());
 *     ...
 * });
 * @endcode
 *
 * @warning When compiling with CUDA, a KOKKOS_LAMBDA cannot be defined inside a lambda
 * passed to this function (an extended lambda may not be defined inside another lambda),
 * so a ddc::parallel_for_each cannot be used in this call, without a functor.
 * Use parallel_for_each_patch to run a kernel on every patch.
 *
 * @param func The function to be called for each patch.
 */
template <class Func, concepts::Patch... Patches>
void for_each_patch(ddc::TypeSeq<Patches...>, Func&& func)
{
    (func.template operator()<Patches>(), ...);
}

/**
 * @brief Run a parallel loop over the index ranges of all patches.
 *
 * A single kernel is launched over the concatenation of the index ranges. The functor is
 * called with an IdxRuntimePatch. As this type does not depend on the patch, the functor can
 * be a (non-generic) KOKKOS_LAMBDA. Inside the lambda, visit_patch is used to
 * recover the patch and the patch-specific index. The function passed to visit_patch is created on
 * device so it can be a lambda templated on the patch:
 * @code
 * parallel_for_each_patch(
 *         Kokkos::DefaultExecutionSpace(),
 *         get_idx_range(potential),
 *         KOKKOS_LAMBDA(IdxRuntimePatch<MultipatchType<IdxRangeOnPatch, Patch1, Patch2>> const i) {
 *             visit_patch(i, [&]<class Patch>(IdxOnPatch<Patch> const idx) {
 *                 ...
 *             });
 *         });
 * @endcode
 *
 * Each thread finds its patch by comparing its position with the size of each patch, then
 * converts the position to an index with ddcHelper::get_idx_from_linear_index.
 *
 * @param exec_space The execution space on which the loop is run.
 * @param idx_ranges A MultipatchType containing the index range to iterate over on each patch.
 * @param functor The functor to be called with an IdxRuntimePatch at each index of each patch.
 */
template <
        class ExecSpace,
        concepts::Patch... Patches,
        ddc::concepts::discrete_domain... IdxRanges,
        class Functor>
void parallel_for_each_patch(
        ExecSpace const& exec_space,
        detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>> const&
                idx_ranges,
        Functor const& functor)
{
    static_assert(Kokkos::is_execution_space_v<ExecSpace>);
    using IdxRuntimePatchType = IdxRuntimePatch<
            detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>>;
    std::size_t const n_points = (idx_ranges.template get<Patches>().size() + ...);
    Kokkos::parallel_for(
            "parallel_for_each_patch",
            Kokkos::RangePolicy<ExecSpace, Kokkos::IndexType<std::size_t>>(exec_space, 0, n_points),
            detail::ParallelForEachPatchKernel<IdxRuntimePatchType, Functor>(idx_ranges, functor));
}

/**
 * @brief Run a parallel loop over the index ranges of all patches on the default
 * execution space.
 *
 * See the overload which takes an execution space for more details.
 *
 * @param idx_ranges A MultipatchType containing the index range to iterate over on each patch.
 * @param functor The functor to be called with an IdxRuntimePatch at each index of each patch.
 */
template <concepts::Patch... Patches, ddc::concepts::discrete_domain... IdxRanges, class Functor>
void parallel_for_each_patch(
        detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>> const&
                idx_ranges,
        Functor const& functor)
{
    parallel_for_each_patch(Kokkos::DefaultExecutionSpace(), idx_ranges, functor);
}
