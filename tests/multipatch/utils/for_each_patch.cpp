// SPDX-License-Identifier: MIT
#include <vector>

#include <ddc/ddc.hpp>

#include <gtest/gtest.h>

#include "2patches_2d_non_periodic_uniform.hpp"
#include "for_each_patch.hpp"

using namespace non_periodic_uniform_2d_2patches;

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
