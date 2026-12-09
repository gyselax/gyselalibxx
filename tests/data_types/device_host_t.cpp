// SPDX-License-Identifier: MIT
#include <type_traits>
#include <typeinfo>

#include <ddc/ddc.hpp>

#include <gtest/gtest.h>

#include "ddc_alias_inline_functions.hpp"
#include "ddc_aliases.hpp"
#include "ddc_helper.hpp"
#include "vector_field.hpp"
#include "vector_field_mem.hpp"
#include "vector_index_tools.hpp"


namespace {
class Tag1 : ddc::DiscreteDimension
{
};
class Tag2 : ddc::DiscreteDimension
{
};

using Direction = VectorIndexSet<Tag1, Tag2>;


struct GridX : ddc::DiscreteDimension
{
};
using IdxX = Idx<GridX>;
using IdxStepX = IdxStep<GridX>;
using IdxRangeX = IdxRange<GridX>;


template <class Datatype>
using FieldMemX = FieldMem<Datatype, IdxRangeX>;
template <class Datatype>
using FieldX = Field<Datatype, IdxRangeX>;


template <class Datatype>
using VectorFieldMemX = VectorFieldMem<Datatype, IdxRangeX, Direction>;
template <class Datatype>
using VectorFieldX = VectorField<Datatype, IdxRangeX, Direction>;


static IdxX constexpr lbound_x(50);
static IdxStepX constexpr nelems_x(3);
static IdxRangeX constexpr idx_range_x(lbound_x, nelems_x);

} // end namespace


// Tests on DefaultExecutionSpace ----------------------------------------------------------------
TEST(MemorySpace, FieldMemOnDeviceT)
{
    FieldMemX<double> field_test_alloc(idx_range_x);
    DFieldMem<IdxRangeX, Kokkos::DefaultExecutionSpace::memory_space> field_alloc(idx_range_x);
    EXPECT_TRUE(typeid(field_test_alloc) == typeid(field_alloc));
}


TEST(MemorySpace, FieldOnDeviceT)
{
    FieldMemX<double> field_test_alloc(idx_range_x);
    FieldX<double> field_test = get_field(field_test_alloc);
    DFieldMem<IdxRangeX, Kokkos::DefaultExecutionSpace::memory_space> field_alloc(idx_range_x);
    DField<IdxRangeX> field = get_field(field_alloc);
    EXPECT_TRUE(typeid(field_test) == typeid(field));
}


TEST(MemorySpace, VectorFieldMemOnDeviceT)
{
    device_t<VectorFieldMemX<double>> vector_field_test_alloc(idx_range_x);
    VectorFieldMem<double, IdxRangeX, Direction, Kokkos::DefaultExecutionSpace::memory_space>
            vector_field_alloc(idx_range_x);
    EXPECT_TRUE(typeid(vector_field_test_alloc) == typeid(vector_field_alloc));
}


TEST(MemorySpace, VectorFieldOnDeviceT)
{
    device_t<VectorFieldMemX<double>> vector_field_test_alloc(idx_range_x);
    device_t<VectorFieldX<double>> vector_field_test = get_field(vector_field_test_alloc);
    VectorFieldMem<double, IdxRangeX, Direction, Kokkos::DefaultExecutionSpace::memory_space>
            vector_field_alloc(idx_range_x);
    VectorField vector_field = get_field(vector_field_alloc);
    EXPECT_TRUE(typeid(vector_field_test) == typeid(vector_field));
}


// Tests on DefaultHostExecutionSpace ------------------------------------------------------------
TEST(MemorySpace, FieldMemOnHostT)
{
    host_t<FieldMemX<double>> field_test_alloc(idx_range_x);
    DFieldMem<IdxRangeX, Kokkos::HostSpace> field_alloc(idx_range_x);
    EXPECT_TRUE(typeid(field_test_alloc) == typeid(field_alloc));
}


TEST(MemorySpace, FieldOnHostT)
{
    host_t<FieldMemX<double>> field_test_alloc(idx_range_x);
    host_t<FieldX<double>> field_test = get_field(field_test_alloc);
    host_t<DFieldMem<IdxRangeX>> field_alloc(idx_range_x);
    host_t<DField<IdxRangeX>> field = get_field(field_alloc);
    EXPECT_TRUE(typeid(field_test) == typeid(field));
}


TEST(MemorySpace, VectorFieldMemOnHostT)
{
    host_t<VectorFieldMemX<double>> vector_field_test_alloc(idx_range_x);
    VectorFieldMem<double, IdxRangeX, Direction, Kokkos::HostSpace> vector_field_alloc(idx_range_x);
    EXPECT_TRUE(typeid(vector_field_test_alloc) == typeid(vector_field_alloc));
}


TEST(MemorySpace, VectorFieldOnHostT)
{
    host_t<VectorFieldMemX<double>> vector_field_test_alloc(idx_range_x);
    host_t<VectorFieldX<double>> vector_field_test = get_field(vector_field_test_alloc);
    VectorFieldMem<double, IdxRangeX, Direction, Kokkos::HostSpace> vector_field_alloc(idx_range_x);
    VectorField vector_field = get_field(vector_field_alloc);
    EXPECT_TRUE(typeid(vector_field_test) == typeid(vector_field));
}


TEST(Vectorised, FieldTypes)
{
    static_assert(
            std::is_same_v<vectorised_t<FieldMemX<double>, Direction>, VectorFieldMemX<double>>);
    static_assert(std::is_same_v<vectorised_t<FieldX<double>, Direction>, VectorFieldX<double>>);
    static_assert(std::is_same_v<
                  vectorised_t<DConstField<IdxRangeX>, Direction>,
                  VectorConstField<double, IdxRangeX, Direction>>);
    static_assert(std::is_same_v<
                  vectorised_t<host_t<FieldMemX<int>>, Direction>,
                  VectorFieldMem<int, IdxRangeX, Direction, Kokkos::HostSpace>>);
    static_assert(std::is_same_v<
                  vectorised_t<
                          Field<double, IdxRangeX, Kokkos::HostSpace, Kokkos::layout_stride>,
                          Direction>,
                  VectorField<
                          double,
                          IdxRangeX,
                          Direction,
                          Kokkos::HostSpace,
                          Kokkos::layout_stride>>);
}
