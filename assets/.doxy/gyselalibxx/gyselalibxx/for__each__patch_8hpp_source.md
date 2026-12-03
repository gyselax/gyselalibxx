

# File for\_each\_patch.hpp

[**File List**](files.md) **>** [**multipatch**](dir_7740c6927b2da0a836b00bedb040a06d.md) **>** [**utils**](dir_573def5310cd01d120c251a7885d602c.md) **>** [**for\_each\_patch.hpp**](for__each__patch_8hpp.md)

[Go to the documentation of this file](for__each__patch_8hpp.md)


```C++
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

template <concepts::Patch... Patches, ddc::concepts::discrete_domain... IdxRanges>
class IdxRuntimePatch<detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>>
{
public:
    using multipatch_idx_range_type
            = detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>;

    template <concepts::Patch Patch>
    using idx_on_patch =
            typename multipatch_idx_range_type::template TypeOnPatch<Patch>::discrete_element_type;

private:
    static constexpr std::size_t n_patches = sizeof...(Patches);

    multipatch_idx_range_type m_idx_ranges;
    std::size_t m_patch_rank;
    std::size_t m_linear_idx_on_patch;

public:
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

    template <class Patch>
    KOKKOS_FUNCTION bool on_patch() const
    {
        return m_patch_rank == ddc::type_seq_rank_v<Patch, ddc::TypeSeq<Patches...>>;
    }

    template <class Patch>
    KOKKOS_FUNCTION idx_on_patch<Patch> get() const
    {
        KOKKOS_ASSERT(on_patch<Patch>());
        return ddcHelper::get_idx_from_linear_index(
                m_idx_ranges.template get<Patch>(),
                m_linear_idx_on_patch);
    }
};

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

template <class IdxRuntimePatchType, class Functor>
class ParallelForEachPatchKernel
{
    using multipatch_idx_range_type = typename IdxRuntimePatchType::multipatch_idx_range_type;
    multipatch_idx_range_type m_idx_ranges;
    Functor m_functor;

public:
    ParallelForEachPatchKernel(multipatch_idx_range_type const& idx_ranges, Functor const& functor)
        : m_idx_ranges(idx_ranges)
        , m_functor(functor)
    {
    }

    KOKKOS_FUNCTION void operator()(std::size_t linear_idx) const
    {
        m_functor(IdxRuntimePatchType(m_idx_ranges, linear_idx));
    }
};

} // namespace detail

template <class Func, concepts::Patch... Patches>
void for_each_patch(ddc::TypeSeq<Patches...>, Func&& func)
{
    (func.template operator()<Patches>(), ...);
}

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

template <concepts::Patch... Patches, ddc::concepts::discrete_domain... IdxRanges, class Functor>
void parallel_for_each_patch(
        detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>> const&
                idx_ranges,
        Functor const& functor)
{
    parallel_for_each_patch(Kokkos::DefaultExecutionSpace(), idx_ranges, functor);
}
```


