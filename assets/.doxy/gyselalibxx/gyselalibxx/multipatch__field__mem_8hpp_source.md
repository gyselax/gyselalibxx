

# File multipatch\_field\_mem.hpp

[**File List**](files.md) **>** [**data\_types**](dir_2cbcac1ff0802c0a6551cceb4db325f2.md) **>** [**multipatch\_field\_mem.hpp**](multipatch__field__mem_8hpp.md)

[Go to the documentation of this file](multipatch__field__mem_8hpp.md)


```C++
// SPDX-License-Identifier: MIT
#pragma once

#include "derivative_field_mem.hpp"
#include "multipatch_field.hpp"
#include "multipatch_type.hpp"
#include "vector_field_mem.hpp"

template <class T>
inline constexpr bool enable_multipatch_field_mem = false;

template <class T>
inline constexpr bool is_multipatch_field_mem_v
        = enable_multipatch_field_mem<std::remove_const_t<std::remove_reference_t<T>>>;

namespace detail {

template <ddc::concepts::type_seq TypeSeqPatches, ddc::concepts::type_seq TypeSeqInternalTypes>
class MultipatchFieldMem;

template <class... Patches, class... InternalTypes>
class MultipatchFieldMem<ddc::TypeSeq<Patches...>, ddc::TypeSeq<InternalTypes...>>
    : public MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<InternalTypes...>>
{
    static_assert(
            (has_data_access_methods_v<InternalTypes> && ...),
            "The MultipatchFieldMem type should only contain instances of objects that can be "
            "manipulated like fields.");
    static_assert(
            (is_mem_type_v<InternalTypes> && ...),
            "The MultipatchFieldMem type should only contain instances of objects that allocate "
            "memory.");

public:
    using base_type = MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<InternalTypes...>>;

    using typename base_type::PatchOrdering;

    template <class Patch>
    using TypeOnPatch = typename base_type::template TypeOnPatch<Patch>;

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
    explicit MultipatchFieldMem(std::string const& label, InternalTypes... args)
        : base_type(label, args...)
    {
    }

    explicit MultipatchFieldMem(InternalTypes... args) : MultipatchFieldMem("no-label", args...) {}

    template <class MultipatchObj>
    explicit MultipatchFieldMem(std::string const& label, MultipatchObj const& other)
        : base_type(InternalTypes(label, other.template get<Patches>())...)
    {
        static_assert(is_multipatch_type_v<MultipatchObj>);
    }

    template <class MultipatchObj>
    explicit MultipatchFieldMem(MultipatchObj const& other) : MultipatchFieldMem("no-label", other)
    {
    }

    ~MultipatchFieldMem() noexcept = default;

    MultipatchFieldMem(MultipatchFieldMem&&) = default;

    MultipatchFieldMem& operator=(MultipatchFieldMem&&) = default;

    template <class Patch>
    typename TypeOnPatch<Patch>::view_type get() const
    {
        return ::get_const_field(
                std::get<ddc::type_seq_rank_v<Patch, PatchOrdering>>(base_type::m_tuple));
    }

    template <class Patch>
    typename TypeOnPatch<Patch>::span_type get()
    {
        return ::get_field(
                std::get<ddc::type_seq_rank_v<Patch, PatchOrdering>>(base_type::m_tuple));
    }

    discrete_domain_type idx_range() const
    {
        return discrete_domain_type(get_idx_range(get<Patches>())...);
    }

    span_type get_field()
    {
        return span_type(::get_field(get<Patches>())...);
    }

    view_type get_const_field() const
    {
        return view_type(::get_const_field(get<Patches>())...);
    }
};

} // namespace detail

template <class TypeSeqPatches, class TypeSeqInternalTypes>
inline constexpr bool enable_multipatch_type<
        detail::MultipatchFieldMem<TypeSeqPatches, TypeSeqInternalTypes>> = true;

template <class TypeSeqPatches, class TypeSeqInternalTypes>
inline constexpr bool enable_multipatch_field_mem<
        detail::MultipatchFieldMem<TypeSeqPatches, TypeSeqInternalTypes>> = true;

template <class TypeSeqPatches, class TypeSeqInternalTypes>
inline constexpr bool
        enable_mem_type<detail::MultipatchFieldMem<TypeSeqPatches, TypeSeqInternalTypes>> = true;

template <class TypeSeqPatches, class TypeSeqInternalTypes>
inline constexpr bool enable_data_access_methods<
        detail::MultipatchFieldMem<TypeSeqPatches, TypeSeqInternalTypes>> = true;

template <template <typename P> typename T, class... Patches>
using MultipatchFieldMemOf
        = detail::MultipatchFieldMem<ddc::TypeSeq<Patches...>, ddc::TypeSeq<T<Patches>...>>;

namespace detail {

template <class ElementType, class MultipatchIdxRange, class MemorySpace>
struct MultipatchFieldMemFromIdxRange;

template <class ElementType, class... Patches, class... IdxRanges, class MemorySpace>
struct MultipatchFieldMemFromIdxRange<
        ElementType,
        MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>,
        MemorySpace>
{
    static_assert(
            (ddc::is_discrete_domain_v<IdxRanges> && ...),
            "The MultipatchType must contain an index range on each patch.");
    using type = MultipatchFieldMem<
            ddc::TypeSeq<Patches...>,
            ddc::TypeSeq<FieldMem<ElementType, IdxRanges, MemorySpace>...>>;
};

} // namespace detail

template <
        class ElementType,
        class MultipatchIdxRange,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space>
using MultipatchFieldMem = typename detail::
        MultipatchFieldMemFromIdxRange<ElementType, MultipatchIdxRange, MemorySpace>::type;

template <class MultipatchIdxRange, class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space>
using MultipatchDFieldMem = MultipatchFieldMem<double, MultipatchIdxRange, MemorySpace>;

namespace detail {

template <class ElementType, class MultipatchIdxRange, class VectorIndexSetType, class MemorySpace>
struct MultipatchVectorFieldMemFromIdxRange;

template <
        class ElementType,
        class... Patches,
        class... IdxRanges,
        class VectorIndexSetType,
        class MemorySpace>
struct MultipatchVectorFieldMemFromIdxRange<
        ElementType,
        MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>,
        VectorIndexSetType,
        MemorySpace>
{
    static_assert(
            (ddc::is_discrete_domain_v<IdxRanges> && ...),
            "The MultipatchType must contain an index range on each patch.");
    using type = MultipatchFieldMem<
            ddc::TypeSeq<Patches...>,
            ddc::TypeSeq<
                    VectorFieldMem<ElementType, IdxRanges, VectorIndexSetType, MemorySpace>...>>;
};

template <class... Patches, class... InternalTypes, class VectorIndexSetType>
struct Vectorised<
        MultipatchFieldMem<ddc::TypeSeq<Patches...>, ddc::TypeSeq<InternalTypes...>>,
        VectorIndexSetType>
{
    using type = MultipatchFieldMem<
            ddc::TypeSeq<Patches...>,
            ddc::TypeSeq<vectorised_t<InternalTypes, VectorIndexSetType>...>>;
};

} // namespace detail

template <
        class ElementType,
        class MultipatchIdxRange,
        class VectorIndexSetType,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space>
using MultipatchVectorFieldMem = typename detail::MultipatchVectorFieldMemFromIdxRange<
        ElementType,
        MultipatchIdxRange,
        VectorIndexSetType,
        MemorySpace>::type;

template <
        class MultipatchIdxRange,
        class VectorIndexSetType,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space>
using MultipatchDVectorFieldMem
        = MultipatchVectorFieldMem<double, MultipatchIdxRange, VectorIndexSetType, MemorySpace>;

namespace detail {

template <class ElementType, class MultipatchIdxRange, int NDerivs, class MemorySpace>
struct MultipatchDerivFieldMemFromIdxRange;

template <class ElementType, class... Patches, class... IdxRanges, int NDerivs, class MemorySpace>
struct MultipatchDerivFieldMemFromIdxRange<
        ElementType,
        MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<IdxRanges...>>,
        NDerivs,
        MemorySpace>
{
    static_assert(
            (ddc::is_discrete_domain_v<IdxRanges> && ...),
            "The MultipatchType must contain an index range on each patch.");
    using type = MultipatchFieldMem<
            ddc::TypeSeq<Patches...>,
            ddc::TypeSeq<DerivFieldMem<ElementType, IdxRanges, NDerivs, MemorySpace>...>>;
};

} // namespace detail

template <
        class ElementType,
        class MultipatchIdxRange,
        int NDerivs,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space>
using MultipatchDerivFieldMem = typename detail::
        MultipatchDerivFieldMemFromIdxRange<ElementType, MultipatchIdxRange, NDerivs, MemorySpace>::
                type;

template <
        class MultipatchIdxRange,
        int NDerivs,
        class MemorySpace = Kokkos::DefaultExecutionSpace::memory_space>
using MultipatchDDerivFieldMem
        = MultipatchDerivFieldMem<double, MultipatchIdxRange, NDerivs, MemorySpace>;

namespace detail {
template <class NewMemorySpace, class PatchSeq, class... InternalTypes>
struct OnMemorySpace<
        NewMemorySpace,
        detail::MultipatchFieldMem<PatchSeq, ddc::TypeSeq<InternalTypes...>>>
{
    using type = detail::MultipatchFieldMem<
            PatchSeq,
            ddc::TypeSeq<on_memory_space_t<NewMemorySpace, InternalTypes>...>>;
};
}; // namespace detail
```


