// SPDX-License-Identifier: MIT
#pragma once
#include <ddc/ddc.hpp>

#include <Kokkos_Core.hpp>

#include "ddc_aliases.hpp"
#include "ddc_helper.hpp"
#include "multipatch_type.hpp"
#include "patch.hpp"

template <class MultipatchIdxRange>
class RuntimePatchIdx;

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
 * E.g. `RuntimePatchIdx<MultipatchType<IdxRangeOnPatch, Patch1, Patch2>>` is the index type
 * for loops over a `MultipatchType<IdxRangeOnPatch, Patch1, Patch2>`.
 *
 * @tparam MultipatchIdxRange The type of the MultipatchType containing the index range on
 *          each patch.
 */
template <concepts::Patch... Patches, ddc::concepts::discrete_domain... IdxRanges>
class RuntimePatchIdx<detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>>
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
    /// The position of the index in the index range of that patch.
    std::size_t m_linear_idx_on_patch;

public:
    /**
     * @brief Build the index.
     * @param idx_ranges The index range on each patch.
     * @param linear_idx The position of the index in the concatenation of the index ranges,
     *          where the patches are ordered as in Patches and each index range is traversed
     *          in layout_right order.
     */
    KOKKOS_FUNCTION RuntimePatchIdx(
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
 * @brief Call a function with the patch and the patch-specific index of a RuntimePatchIdx.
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
        RuntimePatchIdx<
                detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>> const&
                runtime_patch_idx,
        Func&& func)
{
    // The index is found on exactly one patch so the function is called once.
    ((runtime_patch_idx.template on_patch<Patches>()
              ? static_cast<void>(func.template operator()<Patches>(
                      runtime_patch_idx.template get<Patches>()))
              : void()),
     ...);
}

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
 *
 * @param func The function to be called for each patch.
 */
template <class Func, concepts::Patch... Patches>
void for_each_patch(ddc::TypeSeq<Patches...>, Func&& func)
{
    (func.template operator()<Patches>(), ...);
}
