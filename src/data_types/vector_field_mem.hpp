// SPDX-License-Identifier: MIT

#pragma once
#include <ddc/ddc.hpp>

#include "ddc_alias_inline_functions.hpp"
#include "ddc_aliases.hpp"
#include "ddc_helper.hpp"
#include "vector_field_common.hpp"
#include "vector_index_tools.hpp"

/**
 * @brief Pre-declaration of VectorFieldMem.
 */
template <
        class ElementType,
        class IdxRangeType,
        class VectorIndexSetType,
        class MemSpace = Kokkos::DefaultExecutionSpace::memory_space>
class VectorFieldMem;


template <class ElementType, class IdxRangeType, class DimSeq, class MemSpace>
inline constexpr bool
        enable_vector_field<VectorFieldMem<ElementType, IdxRangeType, DimSeq, MemSpace>> = true;

template <class ElementType, class IdxRangeType, class DimSeq, class Allocator>
inline constexpr bool enable_data_access_methods<
        VectorFieldMem<ElementType, IdxRangeType, DimSeq, Allocator>> = true;

template <class ElementType, class IdxRangeType, class DimSeq, class Allocator>
inline constexpr bool
        enable_mem_type<VectorFieldMem<ElementType, IdxRangeType, DimSeq, Allocator>> = true;

/**
 * @brief Pre-declaration of VectorField.
 */
template <class, class, class, class, class>
class VectorField;

/**
 * @brief A class which describes the storage for a vector field.
 *
 * A class which describes the storage for a vector field. In other words a class which maps a position
 * on an index range to a vector (x,y,z,...). This is done by storing the values at the positions in
 * individual FieldMems.
 *
 * @tparam ElementType The data type of a scalar element of the vector field.
 * @tparam IdxRangeType
 * @tparam VectorIndexSetType A VectorIndexSet describing the dimensions described by the scalar elements of a vector field element.
 * @tparam MemSpace The type describing where the memory is allocated. See DDC.
 */
template <class ElementType, class IdxRangeType, class VectorIndexSetType, class MemSpace>
class VectorFieldMem
    : public VectorFieldCommon<FieldMem<ElementType, IdxRangeType, MemSpace>, VectorIndexSetType>
{
public:
    /**
     * @brief Type describing the object which can be extracted from this VectorFieldMem using the get<> function.
     *
     * This is a DDC keyword used to make this class interchangeable with Field.
     * In DDC FieldMem types are referred to as Chunk types and Field types are
     * referred to as ChunkSpan/ChunkView.
     */
    using chunk_type = FieldMem<ElementType, IdxRangeType, MemSpace>;

private:
    using base_type = VectorFieldCommon<chunk_type, VectorIndexSetType>;

public:
    /// The type of an element in one of the FieldMems comprising the VectorFieldMem
    using typename base_type::element_type;

    using typename base_type::NDTypeTag;

    using typename base_type::chunk_span_type;
    using typename base_type::chunk_view_type;

    /// The type of allocator that will be used to allocate the data.
    using Allocator = ddc::KokkosAllocator<ElementType, MemSpace>;

public:
    /**
     * @brief A type which can hold a reference to this VectorFieldMem.
     *
     * This is a DDC keyword used to make this class interchangeable with Field.
     */
    using span_type = VectorField<
            ElementType,
            IdxRangeType,
            VectorIndexSetType,
            MemSpace,
            Kokkos::layout_right>;

    /**
     * @brief A type which can hold a constant reference to this VectorFieldMem.
     *
     * This is a DDC keyword used to make this class interchangeable with Field.
     */
    using view_type = VectorField<
            const ElementType,
            IdxRangeType,
            VectorIndexSetType,
            MemSpace,
            Kokkos::layout_right>;

    /**
     * @brief The type of the index range on which the field is defined.
     * This is a DDC keyword used to make this class interchangeable with Field.
     * In DDC IdxRange types are referred to as DiscreteDomain types.
     */
    using discrete_domain_type = typename base_type::discrete_domain_type;
    /// @brief The IdxRange on which the fields in this object are defined.
    using index_range_type = discrete_domain_type;

    /**
     * @brief The type of the memory space where the field is saved (CPU vs GPU).
     */
    using memory_space = typename chunk_type::memory_space;

private:
    /// Construct a VectorFieldMem on an index range with uninitialized values
    template <std::size_t... Is>
    explicit VectorFieldMem(
            index_range_type const& idx_range,
            Allocator allocator,
            std::index_sequence<Is...> const&)
        : base_type(((void)Is, chunk_type(idx_range, allocator))...)
    {
    }

    /// Construct a VectorFieldMem on an index range with uninitialized values
    template <std::size_t... Is>
    explicit VectorFieldMem(
            std::string const& label,
            index_range_type const& idx_range,
            Allocator allocator,
            std::index_sequence<Is...> const&)
        : base_type(
                ((void)Is,
                 chunk_type(label + " (" + std::to_string(Is) + ")", idx_range, allocator))...)

    {
    }

    /** Element access using a multi-dimensional Idx or IdxStep
     * @param idx the index or index step which accesses the element
     * @return copy of this element
     */
    template <class IdxType, typename T, T... ints>
    element_type const operator()(IdxType const& idx, std::integer_sequence<T, ints...>)
            const noexcept
    {
        return element_type((this->m_values[ints](idx))...);
    }

public:
    /// Empty VectorFieldMem
    VectorFieldMem() = default;

    /**
     * Construct a VectorFieldMem on an index range with uninitialized values
     *
     * @param[in] idx_range The index range on which the chunk will be defined.
     * @param[in] allocator An optional allocator used to create the chunks.
     */
    explicit VectorFieldMem(index_range_type const& idx_range, Allocator allocator = Allocator())
        : VectorFieldMem(idx_range, allocator, std::make_index_sequence<base_type::NDims> {})
    {
    }

    /**
     * Construct a VectorFieldMem on an index range with uninitialized values
     *
     * @param[in] label A name that will be associated to this array when profiling.
     * @param[in] idx_range The index range on which the chunk will be defined.
     * @param[in] allocator An optional allocator used to create the chunks.
     */
    explicit VectorFieldMem(
            std::string const& label,
            index_range_type const& idx_range,
            Allocator allocator = Allocator())
        : VectorFieldMem(label, idx_range, allocator, std::make_index_sequence<base_type::NDims> {})
    {
    }

    /// Deleted: use deepcopy instead
    VectorFieldMem(VectorFieldMem const& other) = delete;

    /**
     * Constructs a new VectorFieldMem by move
     * @param other the VectorFieldMem to move
     */
    VectorFieldMem(VectorFieldMem&& other) = default;

    /// Deleted: use deepcopy instead
    VectorFieldMem& operator=(VectorFieldMem const& other) = delete;

    /**
     * Move-assigns a new value to this VectorField
     * @param other the VectorField to move
     * @return *this
     */
    VectorFieldMem& operator=(VectorFieldMem&& other) = default;

    ~VectorFieldMem() = default;

    /**
     * Get a constant reference to this vector field.
     *
     * This function is designed to match the equivalent function in DDC. In Gysela it should
     * not be called directly. Instead the global function get_const_field should be used.
     *
     * @return A constant reference to this vector field.
     */
    view_type get_const_field() const
    {
        return view_type(*this);
    }

    /**
     * Get a constant reference to this vector field.
     *
     * This function is designed to match the equivalent function in DDC. In Gysela it should
     * not be called directly. Instead the global function get_field should be used.
     *
     * @return A constant reference to this vector field.
     */
    view_type get_field() const
    {
        return view_type(*this);
    }

    /**
     * Get a modifiable reference to this vector field.
     *
     * This function is designed to match the equivalent function in DDC. In Gysela it should
     * not be called directly. Instead the global function get_field should be used.
     *
     * @return A modifiable reference to this vector field.
     */
    span_type get_field()
    {
        return span_type(*this);
    }

    /**
     * Element access using a multi-dimensional Idx or IdxStep.
     * @param idx_dim The index or index step which accesses the element.
     * @return Copy of the element accessed.
     */
    template <class... IdxType>
    element_type const operator()(IdxType const&... idx_dim) const noexcept requires(
            (ddc::is_discrete_element_v<IdxType> && ...)
            || (ddc::is_discrete_vector_v<IdxType> && ...))
    {
        if constexpr (sizeof...(IdxType) == 0) {
            return this->
            operator()(Idx<> {}, std::make_integer_sequence<int, element_type::size()> {});
        } else {
            using IdxTypeGrouped = ddc::combine_t<IdxType...>;
            IdxTypeGrouped idx(idx_dim...);
            return this->operator()(idx, std::make_integer_sequence<int, element_type::size()> {});
        }
    }

    /**
     * @brief Slice out some dimensions.
     *
     * Get the VectorFieldMem on the reduced index range which is obtained by indexing
     * the dimensions QueryDDims at the position slice_spec.
     *
     * @param[in] slice_spec The slice describing the index range of interest.
     *
     * @return A constant reference to the vector field on the sliced index range.
     */
    template <class... QueryDDims>
    auto operator[](Idx<QueryDDims...> const& slice_spec) const
    {
        return get_const_field()[slice_spec];
    }

    /**
     * @brief Slice out some dimensions.
     *
     * Get the VectorFieldMem on the reduced index range which is obtained by indexing
     * the dimensions QueryDDims at the position slice_spec.
     *
     * @param[in] slice_spec The slice describing the index range of interest.
     *
     * @return A modifiable reference to the vector field on the sliced index range.
     */
    template <class... QueryDDims>
    auto operator[](Idx<QueryDDims...> const& slice_spec)
    {
        return get_field()[slice_spec];
    }

    /**
     * @brief Slice out some dimensions.
     *
     * Get the VectorFieldMem on the reduced index range passed as an argument.
     *
     * @param[in] oidx_range The index range of interest.
     *
     * @return A modifiable reference to the vector field on the sliced index range.
     */
    template <class... QueryDDims>
    auto operator[](IdxRange<QueryDDims...> const& oidx_range) const
    {
        return get_const_field()[oidx_range];
    }

    /**
     * @brief Slice out some dimensions.
     *
     * Get the VectorFieldMem on the reduced index range passed as an argument.
     *
     * @param[in] oidx_range The index range of interest.
     *
     * @return A modifiable reference to the vector field on the sliced index range.
     */
    template <class... QueryDDims>
    auto operator[](IdxRange<QueryDDims...> const& oidx_range)
    {
        return get_field()[oidx_range];
    }

    /**
     * @brief Get the Field describing the component in the QueryTag direction.
     *
     * @return The field in the specified direction.
     */
    template <class QueryTag>
    inline constexpr chunk_span_type get() noexcept
    {
        static_assert(ddc::in_tags_v<QueryTag, NDTypeTag>, "requested Tag absent from Vector");
        return ::get_field(this->m_values[ddc::type_seq_rank_v<QueryTag, NDTypeTag>]);
    }

    /**
     * @brief Get the Field describing the component in the QueryTag direction.
     *
     * @return The constant field in the specified direction.
     */
    template <class QueryTag>
    inline constexpr chunk_view_type get() const noexcept
    {
        static_assert(ddc::in_tags_v<QueryTag, NDTypeTag>, "requested Tag absent from Vector");
        return ::get_const_field(this->m_values[ddc::type_seq_rank_v<QueryTag, NDTypeTag>]);
    }
};

template <
        class IdxRangeType,
        class VectorIndexSetType,
        class MemSpace = Kokkos::DefaultExecutionSpace::memory_space>
using DVectorFieldMem = VectorFieldMem<double, IdxRangeType, VectorIndexSetType, MemSpace>;

namespace detail {
/**
 * @brief Set a `VectorFieldMem` on a given NewMemorySpace.
 * @tparam NewMemorySpace The new memory space. 
 * @tparam ElementType Type of the elements in the ddc::Chunk of the VectorFieldMem.
 * @tparam SupportType Type of the domain of the ddc::Chunk in the VectorFieldMem.
 * @tparam VectorIndexSetType VectorIndexSet object storing the dimensions along which the VectorFieldMem is defined.
 *               The dimensions refer to the dimensions of the arrival domain of the VectorFieldMem. 
 * @tparam MemSpace The old memory space.
 * @see VectorFieldMem
 */
template <
        class NewMemorySpace,
        class ElementType,
        class SupportType,
        class VectorIndexSetType,
        class MemSpace>
struct OnMemorySpace<
        NewMemorySpace,
        VectorFieldMem<ElementType, SupportType, VectorIndexSetType, MemSpace>>
{
    using type = VectorFieldMem<ElementType, SupportType, VectorIndexSetType, NewMemorySpace>;
};

/**
 * @brief A helper to get the vectorised equivalent of a field type.
 * Specialisations are provided alongside each supported field type.
 * @tparam FieldType The scalar field type.
 * @tparam VectorIndexSetType A VectorIndexSet describing the components of the vector field.
 * @see vectorised_t
 */
template <class FieldType, class VectorIndexSetType>
struct Vectorised;

/**
 * @brief Get the `VectorFieldMem` equivalent to a `FieldMem`.
 * @tparam ElementType Type of the elements in the FieldMem.
 * @tparam SupportType Type of the index range of the FieldMem.
 * @tparam MemSpace The memory space of the FieldMem.
 * @tparam VectorIndexSetType A VectorIndexSet describing the components of the vector field.
 */
template <class ElementType, class SupportType, class MemSpace, class VectorIndexSetType>
struct Vectorised<FieldMem<ElementType, SupportType, MemSpace>, VectorIndexSetType>
{
    using type = VectorFieldMem<ElementType, SupportType, VectorIndexSetType, MemSpace>;
};
} // namespace detail

/**
 * @brief Alias template helper returning the vectorised equivalent of a field type.
 *
 * The supported mappings are:
 * - FieldMem -> VectorFieldMem
 * - Field -> VectorField (including ConstField -> VectorConstField)
 * - MultipatchFieldMem -> MultipatchVectorFieldMem
 * - MultipatchField -> MultipatchVectorField
 *
 * The element type, index range, memory space and layout are preserved.
 *
 * @tparam FieldType The scalar field type.
 * @tparam VectorIndexSetType A VectorIndexSet describing the components of the vector field.
 */
template <class FieldType, class VectorIndexSetType>
using vectorised_t = typename detail::Vectorised<FieldType, VectorIndexSetType>::type;
