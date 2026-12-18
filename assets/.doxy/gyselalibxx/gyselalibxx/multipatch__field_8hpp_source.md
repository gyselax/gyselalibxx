

# File multipatch\_field.hpp

[**File List**](files.md) **>** [**data\_types**](dir_2cbcac1ff0802c0a6551cceb4db325f2.md) **>** [**multipatch\_field.hpp**](multipatch__field_8hpp.md)

[Go to the documentation of this file](multipatch__field_8hpp.md)


```C++
// SPDX-License-Identifier: MIT

#pragma once
#include <utility>

#include "derivative_field.hpp"
#include "multipatch_type.hpp"
#include "patch.hpp"
#include "vector_field.hpp"


template <class T>
inline constexpr bool enable_multipatch_field = false;

template <class T>
inline constexpr bool is_multipatch_field_v
        = enable_multipatch_field<std::remove_const_t<std::remove_reference_t<T>>>;

namespace detail {

template <ddc::concepts::type_seq TypeSeqPatches, ddc::concepts::type_seq TypeSeqInternalTypes>
class MultipatchField;

template <ddc::concepts::type_seq TypeSeqPatches, ddc::concepts::type_seq TypeSeqInternalTypes>
class MultipatchFieldMem;

template <class... Patches, class... InternalTypes>
class MultipatchField<ddc::TypeSeq<Patches...>, ddc::TypeSeq<InternalTypes...>>
    : public MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<InternalTypes...>>
{
    static_assert(
            (has_data_access_methods_v<InternalTypes> && ...),
            "The MultipatchField type should only contain instances of objects that can be "
            "manipulated like fields.");

public:
    using base_type = MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<InternalTypes...>>;

    using typename base_type::PatchOrdering;

    template <class Patch>
    using TypeOnPatch = typename base_type::template TypeOnPatch<Patch>;

    static_assert(
            !is_mem_type_v<typename base_type::example_element>,
            "For correct GPU handling a FieldMem object must be saved in a MultipatchFieldMem "
            "type.");

public:
    using span_type
            = MultipatchField<PatchOrdering, ddc::TypeSeq<typename InternalTypes::span_type...>>;
    using view_type
            = MultipatchField<PatchOrdering, ddc::TypeSeq<typename InternalTypes::view_type...>>;
    using discrete_domain_type = MultipatchType<
            PatchOrdering,
            ddc::TypeSeq<typename InternalTypes::discrete_domain_type...>>;
    using memory_space = typename base_type::example_element::memory_space;
    using element_type = typename base_type::example_element::element_type;

public:
    explicit KOKKOS_FUNCTION MultipatchField(InternalTypes... args) : base_type(args...) {}

    template <class MultipatchObj, std::enable_if_t<!is_mem_type_v<MultipatchObj>, bool> = true>
    explicit KOKKOS_FUNCTION MultipatchField(MultipatchObj& other)
        : base_type(InternalTypes(other.template get<Patches>())...)
    {
        static_assert(is_multipatch_type_v<MultipatchObj>);
    }

    template <class MultipatchObj, std::enable_if_t<is_mem_type_v<MultipatchObj>, bool> = true>
    explicit MultipatchField(MultipatchObj& other)
        : base_type(InternalTypes(other.template get<Patches>())...)
    {
        static_assert(is_multipatch_type_v<MultipatchObj>);
    }

    template <class OPatchSeq, class OTypeSeq>
    KOKKOS_FUNCTION MultipatchField(MultipatchField<OPatchSeq, OTypeSeq> const& other)
        : base_type(InternalTypes(other.template get<Patches>())...)
    {
        static_assert(
                ddc::type_seq_contains_v<PatchOrdering, OPatchSeq>,
                "The type being copied does not contain all the required patches");
        static_assert(
                ddc::type_seq_contains_v<typename base_type::InternalTypeOrdering, OTypeSeq>,
                "MultipatchFields are not equivalent");
    }


    KOKKOS_DEFAULTED_FUNCTION MultipatchField(MultipatchField const&) noexcept = default;

    KOKKOS_DEFAULTED_FUNCTION MultipatchField(MultipatchField&&) noexcept = default;

    KOKKOS_DEFAULTED_FUNCTION ~MultipatchField() noexcept = default;

    template <class PatchType>
    KOKKOS_FUNCTION auto get() const requires(is_patch_v<PatchType>)
    {
        return std::get<ddc::type_seq_rank_v<PatchType, PatchOrdering>>(base_type::m_tuple);
    }

    KOKKOS_FUNCTION discrete_domain_type idx_range() const
    {
        return discrete_domain_type(get_idx_range(get<Patches>())...);
    }

    KOKKOS_FUNCTION span_type get_field()
    {
        return span_type(::get_field(get<Patches>())...);
    }

    KOKKOS_FUNCTION view_type get_const_field() const
    {
        return view_type(::get_const_field(get<Patches>())...);
    }

    template <class... QueryDDims>
    KOKKOS_FUNCTION auto operator[](Idx<QueryDDims...> const& slice_spec) const
    {
        static_assert(
                ((ddc::type_seq_contains_v<
                        ddc::TypeSeq<QueryDDims...>,
                        ddc::to_type_seq_t<typename InternalTypes::discrete_domain_type>>)&&...),
                "The dimensions of the slice index must be found in the index range of the field "
                "on every patch.");
        using SliceType = MultipatchField<
                PatchOrdering,
                ddc::TypeSeq<decltype(std::declval<InternalTypes const&>()[slice_spec])...>>;
        return SliceType(get<Patches>()[slice_spec]...);
    }

    template <class QueryTag>
    KOKKOS_INLINE_FUNCTION constexpr auto get() const noexcept
            requires((is_vector_field_v<InternalTypes> && ...) && !is_patch_v<QueryTag>)
    {
        static_assert((ddc::in_tags_v<QueryTag, typename InternalTypes::NDTypeTag> && ...));
        using FieldType = MultipatchField<
                PatchOrdering,
                ddc::TypeSeq<typename InternalTypes::chunk_span_type...>>;
        return FieldType(ddcHelper::get<QueryTag>(std::get<InternalTypes>(base_type::m_tuple))...);
    }
};

} // namespace detail

template <class TypeSeqPatches, class TypeSeqInternalTypes>
inline constexpr bool enable_multipatch_type<
        detail::MultipatchField<TypeSeqPatches, TypeSeqInternalTypes>> = true;

template <class TypeSeqPatches, class TypeSeqInternalTypes>
inline constexpr bool enable_data_access_methods<
        detail::MultipatchField<TypeSeqPatches, TypeSeqInternalTypes>> = true;

template <class TypeSeqPatches, class TypeSeqInternalTypes>
inline constexpr bool enable_multipatch_field<
        detail::MultipatchField<TypeSeqPatches, TypeSeqInternalTypes>> = true;

template <template <typename P> typename T, concepts::Patch... Patches>
using MultipatchFieldOf
        = detail::MultipatchField<ddc::TypeSeq<Patches...>, ddc::TypeSeq<T<Patches>...>>;

template <template <typename P> typename T, ddc::concepts::type_seq PatchSeq>
using MultipatchFieldOfFromSeq
        = detail::MultipatchField<PatchSeq, type_seq_transform_t<T, PatchSeq>>;

namespace detail {

template <class ElementType, class MultipatchIdxRange, class MemorySpace, class LayoutStridedPolicy>
struct MultipatchFieldFromIdxRange;

template <
        class ElementType,
        class... Patches,
        class... IdxRanges,
        class MemorySpace,
        class LayoutStridedPolicy>
struct MultipatchFieldFromIdxRange<
        ElementType,
        MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>,
        MemorySpace,
        LayoutStridedPolicy>
{
    static_assert(
            (ddc::is_discrete_domain_v<IdxRanges> && ...),
            "The MultipatchType must contain an index range on each patch.");
    using type = MultipatchField<
            ddc::TypeSeq<Patches...>,
            ddc::TypeSeq<Field<ElementType, IdxRanges, MemorySpace, LayoutStridedPolicy>...>>;
};

} // namespace detail

template <
        class ElementType,
        class MultipatchIdxRange,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchField = typename detail::MultipatchFieldFromIdxRange<
        ElementType,
        MultipatchIdxRange,
        MemorySpace,
        LayoutStridedPolicy>::type;

template <
        class MultipatchIdxRange,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchDField
        = MultipatchField<double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy>;

template <
        class ElementType,
        class MultipatchIdxRange,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchConstField
        = MultipatchField<ElementType const, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy>;

template <
        class MultipatchIdxRange,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchDConstField
        = MultipatchConstField<double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy>;

namespace detail {

template <
        class ElementType,
        class MultipatchIdxRange,
        class VectorIndexSetType,
        class MemorySpace,
        class LayoutStridedPolicy>
struct MultipatchVectorFieldFromIdxRange;

template <
        class ElementType,
        class... Patches,
        class... IdxRanges,
        class VectorIndexSetType,
        class MemorySpace,
        class LayoutStridedPolicy>
struct MultipatchVectorFieldFromIdxRange<
        ElementType,
        MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>,
        VectorIndexSetType,
        MemorySpace,
        LayoutStridedPolicy>
{
    static_assert(
            (ddc::is_discrete_domain_v<IdxRanges> && ...),
            "The MultipatchType must contain an index range on each patch.");
    using type = MultipatchField<
            ddc::TypeSeq<Patches...>,
            ddc::TypeSeq<VectorField<
                    ElementType,
                    IdxRanges,
                    VectorIndexSetType,
                    MemorySpace,
                    LayoutStridedPolicy>...>>;
};

template <class... Patches, class... InternalTypes, class VectorIndexSetType>
struct Vectorised<
        MultipatchField<ddc::TypeSeq<Patches...>, ddc::TypeSeq<InternalTypes...>>,
        VectorIndexSetType>
{
    using type = MultipatchField<
            ddc::TypeSeq<Patches...>,
            ddc::TypeSeq<vectorised_t<InternalTypes, VectorIndexSetType>...>>;
};

} // namespace detail

template <
        class ElementType,
        class MultipatchIdxRange,
        class VectorIndexSetType,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchVectorField = typename detail::MultipatchVectorFieldFromIdxRange<
        ElementType,
        MultipatchIdxRange,
        VectorIndexSetType,
        MemorySpace,
        LayoutStridedPolicy>::type;

template <
        class MultipatchIdxRange,
        class VectorIndexSetType,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchDVectorField = MultipatchVectorField<
        double,
        MultipatchIdxRange,
        VectorIndexSetType,
        MemorySpace,
        LayoutStridedPolicy>;

template <
        class ElementType,
        class MultipatchIdxRange,
        class VectorIndexSetType,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchVectorConstField = MultipatchVectorField<
        ElementType const,
        MultipatchIdxRange,
        VectorIndexSetType,
        MemorySpace,
        LayoutStridedPolicy>;

template <
        class MultipatchIdxRange,
        class VectorIndexSetType,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchDVectorConstField = MultipatchVectorConstField<
        double,
        MultipatchIdxRange,
        VectorIndexSetType,
        MemorySpace,
        LayoutStridedPolicy>;

namespace detail {

template <class ElementType, class MultipatchIdxRange, class MemorySpace, class LayoutStridedPolicy>
struct MultipatchDerivFieldFromIdxRange;

template <
        class ElementType,
        class... Patches,
        class... IdxRanges,
        class MemorySpace,
        class LayoutStridedPolicy>
struct MultipatchDerivFieldFromIdxRange<
        ElementType,
        MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>,
        MemorySpace,
        LayoutStridedPolicy>
{
    static_assert(
            (ddc::is_discrete_domain_v<IdxRanges> && ...),
            "The MultipatchType must contain an index range on each patch.");
    using type = MultipatchField<
            ddc::TypeSeq<Patches...>,
            ddc::TypeSeq<DerivField<ElementType, IdxRanges, MemorySpace, LayoutStridedPolicy>...>>;
};

template <concepts::Patch... Patches, class TypeSeqInternalTypes>
struct ExtractVectorIndexSet<MultipatchField<ddc::TypeSeq<Patches...>, TypeSeqInternalTypes>>
{
private:
    using Patch0 = ddc::type_seq_element_t<0, ddc::TypeSeq<Patches...>>;
    using MPVField = MultipatchField<ddc::TypeSeq<Patches...>, TypeSeqInternalTypes>;
    static_assert(is_vector_field_v<MPVField>, "The MultipatchField must contain vector fields.");

public:
    using type = typename MPVField::template TypeOnPatch<Patch0>::NDTypeTag;

    static_assert(
            (std::is_same_v<
                     typename MPVField::template TypeOnPatch<Patches>::NDTypeTag,
                     type> && ...));
};


} // namespace detail

template <
        class ElementType,
        class MultipatchIdxRange,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchDerivField = typename detail::MultipatchDerivFieldFromIdxRange<
        ElementType,
        MultipatchIdxRange,
        MemorySpace,
        LayoutStridedPolicy>::type;

template <
        class MultipatchIdxRange,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchDDerivField
        = MultipatchDerivField<double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy>;

template <
        class ElementType,
        class MultipatchIdxRange,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchDerivConstField = MultipatchDerivField<
        ElementType const,
        MultipatchIdxRange,
        MemorySpace,
        LayoutStridedPolicy>;

template <
        class MultipatchIdxRange,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space,
        class LayoutStridedPolicy = Kokkos::layout_right>
using MultipatchDDerivConstField
        = MultipatchDerivConstField<double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy>;

template <class... VectorFieldType, class PatchTypeSeq>
inline constexpr bool enable_vector_field<detail::MultipatchField<
        PatchTypeSeq,
        ddc::TypeSeq<VectorFieldType...>>> = (is_vector_field_v<VectorFieldType> && ...);

namespace ddcHelper {

template <class... Patches, class TypeSeqInternalTypes1, class TypeSeqInternalTypes2>
void deepcopy(
        detail::MultipatchField<ddc::TypeSeq<Patches...>, TypeSeqInternalTypes1> dst,
        detail::MultipatchField<ddc::TypeSeq<Patches...>, TypeSeqInternalTypes2> src)
{
    using DstType = detail::MultipatchField<ddc::TypeSeq<Patches...>, TypeSeqInternalTypes1>;
    if constexpr (ddc::is_chunk_v<typename DstType::example_element>) {
        (ddc::parallel_deepcopy(dst.template get<Patches>(), src.template get<Patches>()), ...);
    } else {
        (ddcHelper::deepcopy(dst.template get<Patches>(), src.template get<Patches>()), ...);
    }
}

template <class ExecSpace, class... Patches, class TypeSeqInternalTypes>
auto create_mirror_view_and_copy(
        [[maybe_unused]] ExecSpace exec_space,
        detail::MultipatchField<ddc::TypeSeq<Patches...>, TypeSeqInternalTypes> field)
{
    using MultipatchFieldInput
            = detail::MultipatchField<ddc::TypeSeq<Patches...>, TypeSeqInternalTypes>;
    using MemorySpace = typename MultipatchFieldInput::memory_space;
    if constexpr (Kokkos::SpaceAccessibility<ExecSpace, MemorySpace>::accessible) {
        return field;
    } else {
        detail::MultipatchFieldMem<
                ddc::TypeSeq<Patches...>,
                ddc::TypeSeq<FieldMem<
                        std::remove_const_t<typename MultipatchFieldInput::element_type>,
                        typename MultipatchFieldInput::template TypeOnPatch<
                                Patches>::discrete_domain_type,
                        typename ExecSpace::memory_space>...>>
                field_alloc(get_idx_range(field));
        deepcopy(get_field(field_alloc), get_const_field(field));
        return field_alloc;
    }
}

} // namespace ddcHelper

namespace detail {
template <class NewMemorySpace, class PatchSeq, class... InternalTypes>
struct OnMemorySpace<
        NewMemorySpace,
        detail::MultipatchField<PatchSeq, ddc::TypeSeq<InternalTypes...>>>
{
    using type = detail::MultipatchField<
            PatchSeq,
            ddc::TypeSeq<on_memory_space_t<NewMemorySpace, InternalTypes>...>>;
};
}; // namespace detail
```


