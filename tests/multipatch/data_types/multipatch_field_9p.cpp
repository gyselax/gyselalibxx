// SPDX-License-Identifier: MIT

/**
 * Test the MultipatchType class by choosing three patches of a 9 patch domain
 * and defining a field on each.
 */


#include <ddc/ddc.hpp>

#include <gtest/gtest.h>

#include "9patches_2d_periodic_strips_uniform.hpp"
#include "ddc_alias_inline_functions.hpp"
#include "ddc_aliases.hpp"
#include "ddc_helper.hpp"
#include "multipatch_field.hpp"
#include "multipatch_field_mem.hpp"
#include "multipatch_type.hpp"
#include "types.hpp"

// Namespace of the multipatch geometry where the patches are defined
using namespace periodic_strips_uniform_2d_9patches;


namespace {
using DFieldMem_P3 = DFieldMem<Patch3::IdxRange12>;
using DFieldMem_P5 = DFieldMem<Patch5::IdxRange12>;
using DFieldMem_P7 = DFieldMem<Patch7::IdxRange12>;

using DField_P3 = DField<Patch3::IdxRange12>;
using DField_P5 = DField<Patch5::IdxRange12>;
using DField_P7 = DField<Patch7::IdxRange12>;

using MultipatchIdxRange_P357 = MultipatchType<IdxRangeOnPatch, Patch3, Patch5, Patch7>;
using MultipatchIdxRange_P37 = MultipatchType<IdxRangeOnPatch, Patch3, Patch7>;

} // namespace


TEST(MultipatchFieldMorePatches, ConstantOnEveryOne)
{
    // Arrange

    // Grid sizes of the three patches where we define fields
    static constexpr Patch3::IdxStep1 x3_size = Patch3::IdxStep1(5);
    static constexpr Patch3::IdxStep2 y3_size = Patch3::IdxStep2(7);

    static constexpr Patch5::IdxStep1 x5_size = Patch5::IdxStep1(9);
    static constexpr Patch5::IdxStep2 y5_size = Patch5::IdxStep2(11);

    static constexpr Patch7::IdxStep1 x7_size = Patch7::IdxStep1(4);
    static constexpr Patch7::IdxStep2 y7_size = Patch7::IdxStep2(8);
    Patch3::Coord1 const x3_min(0.0);
    Patch3::Coord1 const x3_max(1.0);
    Patch3::Coord2 const y3_min(0.0);
    Patch3::Coord2 const y3_max(1.0);

    Patch5::Coord1 const x5_min(0.0);
    Patch5::Coord1 const x5_max(1.0);
    Patch5::Coord2 y5_min(0.0);
    Patch5::Coord2 y5_max(1.0);

    Patch7::Coord1 const x7_min(0.0);
    Patch7::Coord1 const x7_max(1.0);
    Patch7::Coord2 y7_min(0.0);
    Patch7::Coord2 y7_max(1.0);

    ddc::init_discrete_space<Patch3::Grid1>(Patch3::Grid1::init(x3_min, x3_max, x3_size));
    ddc::init_discrete_space<Patch3::Grid2>(Patch3::Grid2::init(y3_min, y3_max, y3_size));
    ddc::init_discrete_space<Patch5::Grid1>(Patch5::Grid1::init(x5_min, x5_max, x5_size));
    ddc::init_discrete_space<Patch5::Grid2>(Patch5::Grid2::init(y5_min, y5_max, y5_size));
    ddc::init_discrete_space<Patch7::Grid1>(Patch7::Grid1::init(x7_min, x7_max, x7_size));
    ddc::init_discrete_space<Patch7::Grid2>(Patch7::Grid2::init(y7_min, y7_max, y7_size));

    Patch3::IdxRange12 const index_range_xy3(
            Patch3::IdxRange1(Patch3::Idx1(0), x3_size),
            Patch3::IdxRange2(Patch3::Idx2(0), y3_size));
    Patch5::IdxRange12 const index_range_xy5(
            Patch5::IdxRange1(Patch5::Idx1(0), x5_size),
            Patch5::IdxRange2(Patch5::Idx2(0), y5_size));
    Patch7::IdxRange12 const index_range_xy7(
            Patch7::IdxRange1(Patch7::Idx1(0), x7_size),
            Patch7::IdxRange2(Patch7::Idx2(0), y7_size));
    DFieldMem_P3 field_mem_p3(index_range_xy3);
    DFieldMem_P5 field_mem_p5(index_range_xy5);
    DFieldMem_P7 field_mem_p7(index_range_xy7);

    DField_P3 const field_p3 = get_field(field_mem_p3);
    DField_P5 const field_p5 = get_field(field_mem_p5);
    DField_P7 const field_p7 = get_field(field_mem_p7);

    // Set the value of field on patch k to constant k.
    ddc::parallel_fill(Kokkos::DefaultExecutionSpace(), field_p3, 3.0);
    ddc::parallel_fill(Kokkos::DefaultExecutionSpace(), field_p5, 5.0);
    ddc::parallel_fill(Kokkos::DefaultExecutionSpace(), field_p7, 7.0);

    MultipatchDField<MultipatchIdxRange_P357> global_field(field_p3, field_p5, field_p7);

    // Act
    DField_P3 field_p3_from_multipatch = global_field.get<Patch3>();
    DField_P5 field_p5_from_multipatch = global_field.get<Patch5>();
    DField_P7 field_p7_from_multipatch = global_field.get<Patch7>();

    // Assert
    EXPECT_NEAR(
            ddcHelper::get_value_on_host(
                    get_const_field(field_p3_from_multipatch),
                    Patch3::Idx12(4, 5)),
            3.0,
            1e-14);
    EXPECT_NEAR(
            ddcHelper::get_value_on_host(
                    get_const_field(field_p5_from_multipatch),
                    Patch5::Idx12(7, 2)),
            5.0,
            1e-14);
    EXPECT_NEAR(
            ddcHelper::get_value_on_host(
                    get_const_field(field_p7_from_multipatch),
                    Patch7::Idx12(2, 6)),
            7.0,
            1e-14);
}

TEST(MultipatchFieldMorePatches, Subpatches)
{
    Patch1::Idx1 idx1(0);
    Patch2::Idx1 idx2(1);
    Patch3::Idx1 idx3(2);
    Patch4::Idx1 idx4(3);
    Patch5::Idx1 idx5(4);
    Patch6::Idx1 idx6(5);
    MultipatchType<Idx1OnPatch, Patch1, Patch2, Patch3, Patch4, Patch5, Patch6>
            idx_list(idx1, idx2, idx3, idx4, idx5, idx6);
    MultipatchType<Idx1OnPatch, Patch1, Patch2, Patch3> sub_idx_list(idx_list);
    EXPECT_EQ(sub_idx_list.get<Patch1>(), idx1);
    EXPECT_EQ(sub_idx_list.get<Patch2>(), idx2);
    EXPECT_EQ(sub_idx_list.get<Patch3>(), idx3);
}

TEST(MultipatchFieldMorePatches, SubpatchesField)
{
    // Grid sizes of the three patches where we define fields
    static constexpr Patch3::IdxStep1 x3_size = Patch3::IdxStep1(5);
    static constexpr Patch3::IdxStep2 y3_size = Patch3::IdxStep2(7);

    static constexpr Patch5::IdxStep1 x5_size = Patch5::IdxStep1(2);
    static constexpr Patch5::IdxStep2 y5_size = Patch5::IdxStep2(2);

    static constexpr Patch7::IdxStep1 x7_size = Patch7::IdxStep1(4);
    static constexpr Patch7::IdxStep2 y7_size = Patch7::IdxStep2(8);
    Patch3::Coord1 const x3_min(0.0);
    Patch3::Coord1 const x3_max(1.0);
    Patch3::Coord2 const y3_min(0.0);
    Patch3::Coord2 const y3_max(1.0);

    Patch5::Coord1 const x5_min(0.0);
    Patch5::Coord1 const x5_max(1.0);
    Patch5::Coord2 y5_min(0.0);
    Patch5::Coord2 y5_max(1.0);

    Patch7::Coord1 const x7_min(0.0);
    Patch7::Coord1 const x7_max(1.0);
    Patch7::Coord2 y7_min(0.0);
    Patch7::Coord2 y7_max(1.0);

    ddc::init_discrete_space<Patch3::Grid1>(Patch3::Grid1::init(x3_min, x3_max, x3_size));
    ddc::init_discrete_space<Patch3::Grid2>(Patch3::Grid2::init(y3_min, y3_max, y3_size));
    ddc::init_discrete_space<Patch5::Grid1>(Patch5::Grid1::init(x5_min, x5_max, x5_size));
    ddc::init_discrete_space<Patch5::Grid2>(Patch5::Grid2::init(y5_min, y5_max, y5_size));
    ddc::init_discrete_space<Patch7::Grid1>(Patch7::Grid1::init(x7_min, x7_max, x7_size));
    ddc::init_discrete_space<Patch7::Grid2>(Patch7::Grid2::init(y7_min, y7_max, y7_size));

    Patch3::IdxRange12 const index_range_xy3(
            Patch3::IdxRange1(Patch3::Idx1(0), x3_size),
            Patch3::IdxRange2(Patch3::Idx2(0), y3_size));
    Patch5::IdxRange12 const index_range_xy5(
            Patch5::IdxRange1(Patch5::Idx1(0), x5_size),
            Patch5::IdxRange2(Patch5::Idx2(0), y5_size));
    Patch7::IdxRange12 const index_range_xy7(
            Patch7::IdxRange1(Patch7::Idx1(0), x7_size),
            Patch7::IdxRange2(Patch7::Idx2(0), y7_size));

    MultipatchIdxRange_P357 idx_ranges(index_range_xy3, index_range_xy5, index_range_xy7);
    MultipatchDFieldMem<MultipatchIdxRange_P357> fields_alloc(idx_ranges);
    MultipatchDField<MultipatchIdxRange_P357> fields(fields_alloc);

    MultipatchDField<MultipatchIdxRange_P37> subset_fields(fields);

    // Set the value of field on patch k to constant k.
    ddc::parallel_fill(Kokkos::DefaultExecutionSpace(), fields.template get<Patch3>(), 3.0);
    ddc::parallel_fill(Kokkos::DefaultExecutionSpace(), fields.template get<Patch7>(), 7.0);

    auto field_p3_from_multipatch_host = ddc::create_mirror_and_copy(fields.template get<Patch3>());
    auto field_p7_from_multipatch_host = ddc::create_mirror_and_copy(fields.template get<Patch7>());
    auto field_p3_from_subset_multipatch_host
            = ddc::create_mirror_and_copy(subset_fields.template get<Patch3>());
    auto field_p7_from_subset_multipatch_host
            = ddc::create_mirror_and_copy(subset_fields.template get<Patch7>());

    Patch3::Idx12 idx_p3(4, 5);
    Patch7::Idx12 idx_p7(2, 6);

    EXPECT_NEAR(
            field_p3_from_multipatch_host(idx_p3),
            field_p3_from_subset_multipatch_host(idx_p3),
            1e-14);
    EXPECT_NEAR(
            field_p7_from_multipatch_host(idx_p7),
            field_p7_from_subset_multipatch_host(idx_p7),
            1e-14);
}
