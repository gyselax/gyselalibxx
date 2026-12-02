// SPDX-License-Identifier: MIT
#include <vector>

#include <ddc/ddc.hpp>

#include <gtest/gtest.h>

#include "2patches_2d_non_periodic_uniform.hpp"
#include "ddc_aliases.hpp"
#include "for_each_patch.hpp"
#include "multipatch_field.hpp"
#include "multipatch_field_mem.hpp"
#include "multipatch_type.hpp"
#include "types.hpp"

using namespace non_periodic_uniform_2d_2patches;

using MultipatchIdxRange = MultipatchType<IdxRangeOnPatch, Patch1, Patch2>;
using MultipatchDFieldMemType = MultipatchDFieldMem<MultipatchIdxRange>;
using MultipatchDFieldType = MultipatchDField<MultipatchIdxRange>;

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
 *          visited patch, and the offsets of the visited index from the front of the index
 *          range of that patch along the two dimensions.
 */
Kokkos::View<std::size_t* [4], Kokkos::LayoutRight, Kokkos::HostSpace> visit_all_positions(
        MultipatchIdxRange const& idx_ranges) {
    std::size_t const n_points = idx_ranges.get<Patch1>().size() + idx_ranges.get<Patch2>().size();
    Kokkos::View<std::size_t* [4], Kokkos::LayoutRight> const visited("visited", n_points);
    Kokkos::parallel_for(
            "visit_all_positions",
            Kokkos::RangePolicy<Kokkos::IndexType<std::size_t>>(0, n_points),
            KOKKOS_LAMBDA(std::size_t const linear_idx) {
                IdxRuntimePatch<MultipatchIdxRange> const runtime_patch_idx(idx_ranges, linear_idx);
                std::size_t n_calls = 0;
                visit_patch(runtime_patch_idx, [&]<class Patch>(typename Patch::Idx12 const idx) {
                    typename Patch::IdxStep12 const offset
                            = idx - idx_ranges.template get<Patch>().front();
                    ++n_calls;
                    visited(linear_idx, 1) = Patch::id;
                    visited(linear_idx, 2) = typename Patch::IdxStep1(offset).value();
                    visited(linear_idx, 3) = typename Patch::IdxStep2(offset).value();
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
TEST(IdxRuntimePatch, MatchesIterationOrder)
{
    // Index ranges which do not start at the first index, with different sizes on each patch.
    Patch1::IdxRange12 const idx_range_1(Patch1::Idx12(2, 1), Patch1::IdxStep12(3, 4));
    Patch2::IdxRange12 const idx_range_2(Patch2::Idx12(0, 3), Patch2::IdxStep12(2, 5));
    MultipatchIdxRange const idx_ranges(idx_range_1, idx_range_2);

    Kokkos::View<std::size_t* [4], Kokkos::LayoutRight, Kokkos::HostSpace> const visited
            = visit_all_positions(idx_ranges);

    std::size_t linear_idx = 0;
    for_each_patch(PatchOrdering(), [&]<class Patch>() {
        typename Patch::IdxRange12 const idx_range = idx_ranges.template get<Patch>();
        ddc::host_for_each(idx_range, [&](typename Patch::Idx12 const idx) {
            IdxRuntimePatch<MultipatchIdxRange> const runtime_patch_idx(idx_ranges, linear_idx);
            EXPECT_TRUE(runtime_patch_idx.template on_patch<Patch>());
            EXPECT_EQ(runtime_patch_idx.template get<Patch>(), idx);

            EXPECT_EQ(visited(linear_idx, 0), std::size_t(1));
            EXPECT_EQ(visited(linear_idx, 1), Patch::id);
            typename Patch::IdxStep12 const
                    visited_offset(visited(linear_idx, 2), visited(linear_idx, 3));
            EXPECT_EQ(idx_range.front() + visited_offset, idx);
            ++linear_idx;
        });
    });
    EXPECT_EQ(linear_idx, idx_range_1.size() + idx_range_2.size());
}

/// The value expected at an index on a given patch.
template <class Patch>
KOKKOS_FUNCTION double expected_value(typename Patch::Idx12 idx)
{
    double const x = ddc::coordinate(typename Patch::Idx1(idx));
    double const y = ddc::coordinate(typename Patch::Idx2(idx));
    return x + 2.0 * y + 10.0 * Patch::id;
}

/// Fill a field with a value which is never expected, so that missed points are detected.
void reset_field(MultipatchDFieldType field)
{
    for_each_patch(PatchOrdering(), [&]<class Patch>() {
        ddc::parallel_fill(Kokkos::DefaultExecutionSpace(), field.template get<Patch>(), -1.0);
    });
}

/*
 * The KOKKOS_LAMBDAs are defined in free functions (not in the TEST body) as the enclosing
 * function of an extended lambda must be public.
 */

/// Fill a field on the given index ranges.
void fill_field(MultipatchIdxRange const& idx_ranges, MultipatchDFieldType field)
{
    parallel_for_each_patch(
            Kokkos::DefaultExecutionSpace(),
            idx_ranges,
            KOKKOS_LAMBDA(IdxRuntimePatch<MultipatchIdxRange> const i) {
                visit_patch(i, [&]<class Patch>(typename Patch::Idx12 const idx) {
                    DFieldOnPatch<Patch> field_on_patch = field.template get<Patch>();
                    field_on_patch(idx) = expected_value<Patch>(idx);
                });
            });
}

/**
 * Check the values of the field on host on every patch. Points inside filled_idx_ranges must
 * have the expected value. Points outside it must not have been modified by reset_field.
 */
void check_field(MultipatchDFieldType field, MultipatchIdxRange const& filled_idx_ranges)
{
    for_each_patch(PatchOrdering(), [&]<class Patch>() {
        auto field_host = ddc::create_mirror_view_and_copy(field.template get<Patch>());
        typename Patch::IdxRange12 const filled_idx_range = filled_idx_ranges.template get<Patch>();
        ddc::host_for_each(get_idx_range(field_host), [&](typename Patch::Idx12 const idx) {
            if (filled_idx_range.contains(idx)) {
                EXPECT_NEAR(field_host(idx), expected_value<Patch>(idx), 1e-14);
            } else {
                EXPECT_EQ(field_host(idx), -1.0);
            }
        });
    });
}

MultipatchIdxRange setup_patch_grids()
{
    Patch1::IdxStep1 x1_size(5);
    Patch1::IdxStep2 y1_size(7);
    Patch2::IdxStep1 x2_size(9);
    Patch2::IdxStep2 y2_size(11);

    ddc::init_discrete_space<Patch1::Grid1>(
            Patch1::Grid1::init(Patch1::Coord1(0.0), Patch1::Coord1(1.0), x1_size));
    ddc::init_discrete_space<Patch1::Grid2>(
            Patch1::Grid2::init(Patch1::Coord2(0.0), Patch1::Coord2(1.0), y1_size));
    ddc::init_discrete_space<Patch2::Grid1>(
            Patch2::Grid1::init(Patch2::Coord1(1.0), Patch2::Coord1(2.0), x2_size));
    ddc::init_discrete_space<Patch2::Grid2>(
            Patch2::Grid2::init(Patch2::Coord2(0.0), Patch2::Coord2(1.0), y2_size));
    return MultipatchIdxRange(
            Patch1::IdxRange12(
                    Patch1::IdxRange1(Patch1::Idx1(0), x1_size),
                    Patch1::IdxRange2(Patch1::Idx2(0), y1_size)),
            Patch2::IdxRange12(
                    Patch2::IdxRange1(Patch2::Idx1(0), x2_size),
                    Patch2::IdxRange2(Patch2::Idx2(0), y2_size)));
}

TEST(ParallelForEachPatchTest, FullIdxRanges)
{
    MultipatchIdxRange idx_ranges = setup_patch_grids();
    MultipatchDFieldMemType field_alloc(idx_ranges);
    MultipatchDFieldType field(field_alloc);
    reset_field(field);
    fill_field(idx_ranges, field);
    check_field(field, idx_ranges);
}

TEST(ParallelForEachPatchTest, SubIdxRanges)
{
    MultipatchIdxRange idx_ranges = setup_patch_grids();
    MultipatchDFieldMemType field_alloc(idx_ranges);
    MultipatchDFieldType field(field_alloc);
    reset_field(field);
    // Loop over index ranges which do not start at the first index of the field.
    MultipatchIdxRange const sub_idx_ranges(
            idx_ranges.template get<Patch1>()
                    .remove(Patch1::IdxStep12(1, 2), Patch1::IdxStep12(1, 1)),
            idx_ranges.template get<Patch2>()
                    .remove(Patch2::IdxStep12(3, 1), Patch2::IdxStep12(2, 4)));
    fill_field(sub_idx_ranges, field);
    check_field(field, sub_idx_ranges);
}
