// SPDX-License-Identifier: MIT

/**
 * Test the MultipatchField class on two patches.
 */


#include <type_traits>

#include <ddc/ddc.hpp>
#include <ddc/kernels/splines.hpp>

#include <gtest/gtest.h>

#include "2patches_2d_non_periodic_uniform.hpp"
#include "ddc_alias_inline_functions.hpp"
#include "ddc_aliases.hpp"
#include "ddc_helper.hpp"
#include "multipatch_field.hpp"
#include "multipatch_field_mem.hpp"
#include "multipatch_type.hpp"
#include "patch.hpp"
#include "types.hpp"

// Namespace of the multipatch geometry where the patches are defined
using namespace non_periodic_uniform_2d_2patches;

namespace {
using DFieldMem1 = DFieldMem<Patch1::IdxRange12>;
using DFieldMem2 = DFieldMem<Patch2::IdxRange12>;

using Field1 = DField<Patch1::IdxRange12>;
using Field2 = DField<Patch2::IdxRange12>;

using ConstField1 = DConstField<Patch1::IdxRange12>;
using ConstField2 = DConstField<Patch2::IdxRange12>;

using MultipatchIdxRange = MultipatchType<IdxRangeOnPatch, Patch1, Patch2>;
using MultipatchIdxRangeDeriv = MultipatchType<IdxRangeDerivOnPatch, Patch1, Patch2>;

struct VecDimA
{
};
struct VecDimB
{
};
using VecIndexSet = VectorIndexSet<VecDimA, VecDimB>;

static_assert(std::is_same_v<
              vectorised_t<MultipatchDFieldMem<MultipatchIdxRange>, VecIndexSet>,
              MultipatchDVectorFieldMem<MultipatchIdxRange, VecIndexSet>>);
static_assert(std::is_same_v<
              vectorised_t<MultipatchDField<MultipatchIdxRange>, VecIndexSet>,
              MultipatchDVectorField<MultipatchIdxRange, VecIndexSet>>);
static_assert(std::is_same_v<
              vectorised_t<MultipatchDConstField<MultipatchIdxRange>, VecIndexSet>,
              MultipatchVectorConstField<double, MultipatchIdxRange, VecIndexSet>>);

// A batch dimension, shared by all the patches.
struct GridBatch
{
};

template <class Patch>
using IdxRangeBatchedOnPatch = IdxRange<GridBatch, typename Patch::Grid1, typename Patch::Grid2>;

using MultipatchIdxRangeBatched = MultipatchType<IdxRangeBatchedOnPatch, Patch1, Patch2>;

} // namespace

class MultiPatchField2Patches : public ::testing::Test
{
protected:
    // Grid sizes and intervals of the two patches
    static constexpr Patch1::IdxStep1 x1_size = Patch1::IdxStep1(5);
    static constexpr Patch1::IdxStep2 y1_size = Patch1::IdxStep2(7);

    static constexpr Patch2::IdxStep1 x2_size = Patch2::IdxStep1(9);
    static constexpr Patch2::IdxStep2 y2_size = Patch2::IdxStep2(11);

    static constexpr Patch1::Coord1 x1_min = Patch1::Coord1(0.0);
    static constexpr Patch1::Coord1 x1_max = Patch1::Coord1(1.0);

    static constexpr Patch1::Coord2 y1_min = Patch1::Coord2(0.0);
    static constexpr Patch1::Coord2 y1_max = Patch1::Coord2(1.0);

    static constexpr Patch2::Coord1 x2_min = Patch2::Coord1(0.0);
    static constexpr Patch2::Coord1 x2_max = Patch2::Coord1(1.0);

    static constexpr Patch2::Coord2 y2_min = Patch2::Coord2(0.0);
    static constexpr Patch2::Coord2 y2_max = Patch2::Coord2(1.0);


    // Index ranges of the grids on the two patches
    Patch1::IdxRange12 const index_range_xy1;
    Patch2::IdxRange12 const index_range_xy2;

    // // Memory allocations for the a field on each patch.
    DFieldMem1 field_mem1;
    DFieldMem2 field_mem2;


public:
    static void SetUpTestSuite()
    {
        // Initialising the grid on each patch

        ddc::init_discrete_space<Patch1::Grid1>(Patch1::Grid1::init(x1_min, x1_max, x1_size));
        ddc::init_discrete_space<Patch1::Grid2>(Patch1::Grid2::init(y1_min, y1_max, y1_size));

        ddc::init_discrete_space<Patch2::Grid1>(Patch2::Grid1::init(x2_min, x2_max, x2_size));
        ddc::init_discrete_space<Patch2::Grid2>(Patch2::Grid2::init(y2_min, y2_max, y2_size));
    }

    /// Fill field1 with function x^2 + y^2 and field2 with x^2 - y^2
    template <class Layout1, class Layout2>
    void initialise_non_const_fields(
            DField<typename Patch1::IdxRange12,
                   Kokkos::DefaultExecutionSpace::memory_space,
                   Layout1> field1,
            DField<typename Patch2::IdxRange12,
                   Kokkos::DefaultExecutionSpace::memory_space,
                   Layout2> field2)
    {
        ddc::parallel_for_each(
                Kokkos::DefaultExecutionSpace(),
                get_idx_range(field1),
                KOKKOS_LAMBDA(Patch1::Idx12 const idx) {
                    Patch1::Coord12 const xy1 = ddc::coordinate(idx);
                    double const x1 = ddc::get<X<1>>(xy1);
                    double const y1 = ddc::get<Y<1>>(xy1);
                    field1(idx) = x1 * x1 + y1 * y1;
                });
        ddc::parallel_for_each(
                Kokkos::DefaultExecutionSpace(),
                get_idx_range(field2),
                KOKKOS_LAMBDA(Patch2::Idx12 const idx) {
                    Patch2::Coord12 const xy2 = ddc::coordinate(idx);
                    double const x2 = ddc::get<X<2>>(xy2);
                    double const y2 = ddc::get<Y<2>>(xy2);
                    field2(idx) = x2 * x2 - y2 * y2;
                });
    }

    MultiPatchField2Patches()
        : index_range_xy1(
                Patch1::IdxRange1(Patch1::Idx1(0), x1_size),
                Patch1::IdxRange2(Patch1::Idx2(0), y1_size))
        , index_range_xy2(
                  Patch2::IdxRange1(Patch2::Idx1(0), x2_size),
                  Patch2::IdxRange2(Patch2::Idx2(0), y2_size))
        , field_mem1(index_range_xy1)
        , field_mem2(index_range_xy2) {};
};


/**
 * Set the field on the first patch to constant zero and the field on the 
 * second patch to constant one.
 */
TEST_F(MultiPatchField2Patches, ZeroOnFirstPatchOneOnSecond)
{
    // Arrange
    Field1 const field1 = get_field(field_mem1);
    Field2 const field2 = get_field(field_mem2);

    ddc::parallel_fill(Kokkos::DefaultExecutionSpace(), field1, 0.0);
    ddc::parallel_fill(Kokkos::DefaultExecutionSpace(), field2, 1.0);

    MultipatchDField<MultipatchIdxRange> global_field(field1, field2);

    // Act
    Field1 field1_from_multipatch = global_field.get<Patch1>();
    Field2 field2_from_multipatch = global_field.get<Patch2>();

    // Assert
    EXPECT_NEAR(
            ddcHelper::
                    get_value_on_host(get_const_field(field1_from_multipatch), Patch1::Idx12(4, 5)),
            0.0,
            1e-14);
    EXPECT_NEAR(
            ddcHelper::
                    get_value_on_host(get_const_field(field2_from_multipatch), Patch2::Idx12(7, 2)),
            1.0,
            1e-14);
}

/**
 * Take the scalar field x^2 + y^2 on the first patch and x^2 - y^2 on the 
 * second.
 */
TEST_F(MultiPatchField2Patches, Polynomials)
{
    // Arrange
    Field1 const field1 = get_field(field_mem1);
    Field2 const field2 = get_field(field_mem2);

    initialise_non_const_fields(field1, field2);

    MultipatchDField<MultipatchIdxRange> global_field(field1, field2);

    // Act
    Field1 field1_from_multipatch = global_field.get<Patch1>();
    Field2 field2_from_multipatch = global_field.get<Patch2>();

    // Assert
    auto field1_from_multipatch_host = ddc::create_mirror_and_copy(field1_from_multipatch);
    auto field2_from_multipatch_host = ddc::create_mirror_and_copy(field2_from_multipatch);

    Patch1::Idx12 idx_1(3, 5);
    Patch2::Idx12 idx_2(7, 2);

    const double x1 = ddc::get<Patch1::Dim1>(ddc::coordinate(idx_1));
    const double y1 = ddc::get<Patch1::Dim2>(ddc::coordinate(idx_1));
    const double x2 = ddc::get<Patch2::Dim1>(ddc::coordinate(idx_2));
    const double y2 = ddc::get<Patch2::Dim2>(ddc::coordinate(idx_2));

    EXPECT_NEAR(field1_from_multipatch_host(idx_1), x1 * x1 + y1 * y1, 1e-14);
    EXPECT_NEAR(field2_from_multipatch_host(idx_2), x2 * x2 - y2 * y2, 1e-14);
}

TEST_F(MultiPatchField2Patches, GetIdxRange)
{
    // Arrange
    Field1 const field1 = get_field(field_mem1);
    Field2 const field2 = get_field(field_mem2);

    initialise_non_const_fields(field1, field2);

    MultipatchDField<MultipatchIdxRange> global_field(field1, field2);

    MultipatchIdxRange all_idx_ranges(get_idx_range(global_field));

    ASSERT_EQ(get_idx_range(field1), all_idx_ranges.get<Patch1>());
    ASSERT_EQ(get_idx_range(field2), all_idx_ranges.get<Patch2>());
}

TEST_F(MultiPatchField2Patches, ConstField)
{
    // Arrange
    Field1 const field1 = get_field(field_mem1);
    Field2 const field2 = get_field(field_mem2);

    initialise_non_const_fields(field1, field2);

    MultipatchDField<MultipatchIdxRange> global_field(field1, field2);

    MultipatchDConstField<MultipatchIdxRange> global_const_field(global_field.get_const_field());

    // Act
    ConstField1 field1_from_multipatch = global_const_field.get<Patch1>();
    ConstField2 field2_from_multipatch = global_const_field.get<Patch2>();

    // Assert
    auto field1_from_multipatch_host = ddc::create_mirror_and_copy(field1_from_multipatch);
    auto field2_from_multipatch_host = ddc::create_mirror_and_copy(field2_from_multipatch);

    Patch1::Idx12 idx_1(3, 5);
    Patch2::Idx12 idx_2(7, 2);

    const double x1 = ddc::get<Patch1::Dim1>(ddc::coordinate(idx_1));
    const double y1 = ddc::get<Patch1::Dim2>(ddc::coordinate(idx_1));
    const double x2 = ddc::get<Patch2::Dim1>(ddc::coordinate(idx_2));
    const double y2 = ddc::get<Patch2::Dim2>(ddc::coordinate(idx_2));

    EXPECT_NEAR(field1_from_multipatch_host(idx_1), x1 * x1 + y1 * y1, 1e-14);
    EXPECT_NEAR(field2_from_multipatch_host(idx_2), x2 * x2 - y2 * y2, 1e-14);
}

TEST_F(MultiPatchField2Patches, BatchSlice)
{
    IdxRange<GridBatch> const idx_range_batch(Idx<GridBatch>(0), IdxStep<GridBatch>(3));
    IdxRangeBatchedOnPatch<Patch1> const idx_range_batched_1(idx_range_batch, index_range_xy1);
    IdxRangeBatchedOnPatch<Patch2> const idx_range_batched_2(idx_range_batch, index_range_xy2);

    MultipatchDFieldMem<MultipatchIdxRangeBatched, Kokkos::HostSpace> batched_field_alloc(
            MultipatchIdxRangeBatched(idx_range_batched_1, idx_range_batched_2));
    MultipatchDField<MultipatchIdxRangeBatched, Kokkos::HostSpace> batched_field(
            batched_field_alloc);

    // f(b, x, y) = b + x^2 + y^2 on the first patch and b + x^2 - y^2 on the second.
    ddc::host_for_each(idx_range_batched_1, [&](Idx<GridBatch, Patch1::Grid1, Patch1::Grid2> idx) {
        Patch1::Coord12 const xy = ddc::coordinate(Patch1::Idx12(idx));
        double const x = ddc::get<Patch1::Dim1>(xy);
        double const y = ddc::get<Patch1::Dim2>(xy);
        double const b = (Idx<GridBatch>(idx) - idx_range_batch.front()).value();
        batched_field.get<Patch1>()(idx) = b + x * x + y * y;
    });
    ddc::host_for_each(idx_range_batched_2, [&](Idx<GridBatch, Patch2::Grid1, Patch2::Grid2> idx) {
        Patch2::Coord12 const xy = ddc::coordinate(Patch2::Idx12(idx));
        double const x = ddc::get<Patch2::Dim1>(xy);
        double const y = ddc::get<Patch2::Dim2>(xy);
        double const b = (Idx<GridBatch>(idx) - idx_range_batch.front()).value();
        batched_field.get<Patch2>()(idx) = b + x * x - y * y;
    });

    // Act
    Idx<GridBatch> const batch_idx(2);
    // The slice must be convertible to a (layout_right) field on the unbatched index ranges.
    MultipatchDConstField<MultipatchIdxRange, Kokkos::HostSpace> const slice(
            get_const_field(batched_field)[batch_idx]);

    // Assert
    EXPECT_EQ(get_idx_range(slice.get<Patch1>()), index_range_xy1);
    EXPECT_EQ(get_idx_range(slice.get<Patch2>()), index_range_xy2);

    ddc::host_for_each(index_range_xy1, [&](Patch1::Idx12 idx) {
        Patch1::Coord12 const xy = ddc::coordinate(idx);
        double const x = ddc::get<Patch1::Dim1>(xy);
        double const y = ddc::get<Patch1::Dim2>(xy);
        EXPECT_NEAR(slice.get<Patch1>()(idx), 2.0 + x * x + y * y, 1e-14);
    });
    ddc::host_for_each(index_range_xy2, [&](Patch2::Idx12 idx) {
        Patch2::Coord12 const xy = ddc::coordinate(idx);
        double const x = ddc::get<Patch2::Dim1>(xy);
        double const y = ddc::get<Patch2::Dim2>(xy);
        EXPECT_NEAR(slice.get<Patch2>()(idx), 2.0 + x * x - y * y, 1e-14);
    });
}

TEST_F(MultiPatchField2Patches, CreateMirrorViewAndCopy)
{
    initialise_non_const_fields(get_field(field_mem1), get_field(field_mem2));

    MultipatchDConstField<MultipatchIdxRange>
            field(get_const_field(field_mem1), get_const_field(field_mem2));

    auto field_host_alloc
            = ddcHelper::create_mirror_view_and_copy(Kokkos::DefaultHostExecutionSpace(), field);
    host_t<MultipatchDConstField<MultipatchIdxRange>> field_host
            = get_const_field(field_host_alloc);

    EXPECT_EQ(get_idx_range(field_host.get<Patch1>()), index_range_xy1);
    EXPECT_EQ(get_idx_range(field_host.get<Patch2>()), index_range_xy2);

    ddc::host_for_each(index_range_xy1, [&](Patch1::Idx12 idx) {
        Patch1::Coord12 const xy = ddc::coordinate(idx);
        double const x = ddc::get<Patch1::Dim1>(xy);
        double const y = ddc::get<Patch1::Dim2>(xy);
        EXPECT_NEAR(field_host.get<Patch1>()(idx), x * x + y * y, 1e-14);
    });
    ddc::host_for_each(index_range_xy2, [&](Patch2::Idx12 idx) {
        Patch2::Coord12 const xy = ddc::coordinate(idx);
        double const x = ddc::get<Patch2::Dim1>(xy);
        double const y = ddc::get<Patch2::Dim2>(xy);
        EXPECT_NEAR(field_host.get<Patch2>()(idx), x * x - y * y, 1e-14);
    });
}

TEST_F(MultiPatchField2Patches, DerivField)
{
    MultipatchIdxRange idx_ranges(index_range_xy1, index_range_xy2);

    MultipatchDDerivFieldMem<MultipatchIdxRangeDeriv, 1> functions_and_derivs_alloc(idx_ranges);
    MultipatchDDerivField<MultipatchIdxRangeDeriv> functions_and_derivs(functions_and_derivs_alloc);

    // f1(x,y) = x^2 + y^2; f2(x,y) = x^2 - y^2;
    initialise_non_const_fields(
            functions_and_derivs.template get<Patch1>().get_values_field(),
            functions_and_derivs.template get<Patch2>().get_values_field());

    DFieldMem1 field1_from_multipatch_alloc(index_range_xy1);
    DFieldMem2 field2_from_multipatch_alloc(index_range_xy2);
    Field1 field1_from_multipatch(field1_from_multipatch_alloc);
    Field2 field2_from_multipatch(field2_from_multipatch_alloc);

    ddc::parallel_deepcopy(
            field1_from_multipatch,
            functions_and_derivs.template get<Patch1>().get_values_field());
    ddc::parallel_deepcopy(
            field2_from_multipatch,
            functions_and_derivs.template get<Patch2>().get_values_field());

    auto field1_from_multipatch_host = ddc::create_mirror_and_copy(field1_from_multipatch);
    auto field2_from_multipatch_host = ddc::create_mirror_and_copy(field2_from_multipatch);

    Patch1::Idx12 idx_1(3, 5);
    Patch2::Idx12 idx_2(7, 2);

    const double x1 = ddc::get<Patch1::Dim1>(ddc::coordinate(idx_1));
    const double y1 = ddc::get<Patch1::Dim2>(ddc::coordinate(idx_1));
    const double x2 = ddc::get<Patch2::Dim1>(ddc::coordinate(idx_2));
    const double y2 = ddc::get<Patch2::Dim2>(ddc::coordinate(idx_2));

    EXPECT_NEAR(field1_from_multipatch_host(idx_1), x1 * x1 + y1 * y1, 1e-14);
    EXPECT_NEAR(field2_from_multipatch_host(idx_2), x2 * x2 - y2 * y2, 1e-14);
}
