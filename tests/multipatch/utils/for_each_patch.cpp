// SPDX-License-Identifier: MIT
#include <vector>

#include <ddc/ddc.hpp>

#include <gtest/gtest.h>

#include "2patches_2d_non_periodic_uniform.hpp"
#include "ddc_aliases.hpp"
#include "for_each_patch.hpp"
#include "multipatch_type.hpp"
#include "types.hpp"

using namespace non_periodic_uniform_2d_2patches;

using MultipatchIdxRange = MultipatchType<IdxRangeOnPatch, Patch1, Patch2>;

/// Check that for_each_patch visits each patch once, in the order of the TypeSeq.
TEST(ForEachPatch, PatchOrder)
{
    std::vector<std::size_t> patch_ids;
    for_each_patch(PatchOrdering(), [&]<class Patch>() { patch_ids.push_back(Patch::id); });
    EXPECT_EQ(patch_ids, (std::vector<std::size_t> {1, 2}));

    std::vector<std::size_t> reversed_patch_ids;
    for_each_patch(ddc::TypeSeq<Patch2, Patch1>(), [&]<class Patch>() {
        reversed_patch_ids.push_back(Patch::id);
    });
    EXPECT_EQ(reversed_patch_ids, (std::vector<std::size_t> {2, 1}));
}

/**
 * Call visit_patch on device at every position in the concatenation of the index ranges.
 * visit_patch is called on device as the function passed to it must be defined inside a
 * KOKKOS_LAMBDA to be callable from a host-device function.
 *
 * @return For each position: the number of calls to the visiting function, the id of the
 *          visited patch, and the uids of the visited index along the two dimensions.
 */
Kokkos::View<std::size_t* [4], Kokkos::LayoutRight, Kokkos::HostSpace> visit_all_positions(
        MultipatchIdxRange const& idx_ranges) {
    std::size_t const n_points = idx_ranges.get<Patch1>().size() + idx_ranges.get<Patch2>().size();
    Kokkos::View<std::size_t* [4], Kokkos::LayoutRight> const visited("visited", n_points);
    Kokkos::parallel_for(
            "visit_all_positions",
            Kokkos::RangePolicy<Kokkos::IndexType<std::size_t>>(0, n_points),
            KOKKOS_LAMBDA(std::size_t const linear_idx) {
                RuntimePatchIdx<MultipatchIdxRange> const runtime_patch_idx(idx_ranges, linear_idx);
                std::size_t n_calls = 0;
                visit_patch(runtime_patch_idx, [&]<class Patch>(typename Patch::Idx12 const idx) {
                    ++n_calls;
                    visited(linear_idx, 1) = Patch::id;
                    visited(linear_idx, 2) = typename Patch::Idx1(idx).uid();
                    visited(linear_idx, 3) = typename Patch::Idx2(idx).uid();
                });
                visited(linear_idx, 0) = n_calls;
            });
    return Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), visited);
}

/**
 * Check that the position in the concatenation of the index ranges is mapped to the patch
 * and the index found at that position when iterating over each patch in turn. Every position
 * is checked, including those at the boundaries between patches.
 */
TEST(RuntimePatchIdx, MatchesIterationOrder)
{
    // Index ranges which do not start at the first index, with different sizes on each patch.
    Patch1::IdxRange12 const idx_range_1(Patch1::Idx12(2, 1), Patch1::IdxStep12(3, 4));
    Patch2::IdxRange12 const idx_range_2(Patch2::Idx12(0, 3), Patch2::IdxStep12(2, 5));
    MultipatchIdxRange const idx_ranges(idx_range_1, idx_range_2);

    Kokkos::View<std::size_t* [4], Kokkos::LayoutRight, Kokkos::HostSpace> const visited
            = visit_all_positions(idx_ranges);

    std::size_t linear_idx = 0;
    for_each_patch(PatchOrdering(), [&]<class Patch>() {
        ddc::host_for_each(
                idx_ranges.template get<Patch>(),
                [&](typename Patch::Idx12 const idx) {
                    RuntimePatchIdx<MultipatchIdxRange> const runtime_patch_idx(
                            idx_ranges,
                            linear_idx);
                    EXPECT_TRUE(runtime_patch_idx.template on_patch<Patch>());
                    EXPECT_EQ(runtime_patch_idx.template get<Patch>(), idx);

            EXPECT_EQ(visited(linear_idx, 0), std::size_t(1));
            EXPECT_EQ(visited(linear_idx, 1), Patch::id);
            EXPECT_EQ(visited(linear_idx, 2), typename Patch::Idx1(idx).uid());
            EXPECT_EQ(visited(linear_idx, 3), typename Patch::Idx2(idx).uid());
            ++linear_idx;
        });
    });
    EXPECT_EQ(linear_idx, idx_range_1.size() + idx_range_2.size());
}
