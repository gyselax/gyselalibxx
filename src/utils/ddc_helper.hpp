// SPDX-License-Identifier: MIT

#pragma once

#include <array>
#include <cassert>
#include <cmath>
#include <type_traits>
#include <utility>

#include <ddc/ddc.hpp>

#include "ddc_aliases.hpp"


namespace ddcHelper {
//TODO: this should be directly handled by ddc::Discretisation really,
//      in the meantime, we do it ourselves
/**
 * Calculate the total length of a non-periodic domain.
 *
 * @param idx_range The domain on which the length should be calculated.
 *
 * @return The length of the domain.
 */
template <class IDim>
constexpr std::enable_if_t<!IDim::continuous_dimension_type::PERIODIC, double>
total_interval_length(IdxRange<IDim> const& idx_range)
{
    return std::fabs(ddc::rlength(idx_range));
}

//TODO: this should be directly handled by ddc::Discretisation really,
//      in the meantime, we do it ourselves
/**
 * Calculate the total length of a uniform periodic domain.
 *
 * @param idx_range The domain on which the length should be calculated.
 *
 * @return The length of the domain.
 */
template <class IDim>
constexpr std::enable_if_t<
        IDim::continuous_dimension_type::PERIODIC && ddc::is_uniform_point_sampling_v<IDim>,
        double>
total_interval_length(IdxRange<IDim> const& idx_range)
{
    return std::fabs(ddc::rlength(idx_range) + ddc::step<IDim>());
}

//TODO: this should be directly handled by ddc::Discretisation really,
//      in the meantime, we do it ourselves
/**
 * Calculate the total length of a non-uniform periodic domain.
 *
 * @param idx_range The domain on which the length should be calculated.
 *
 * @return The length of the domain.
 */
template <class IDim>
constexpr std::enable_if_t<
        IDim::continuous_dimension_type::PERIODIC && ddc::is_non_uniform_point_sampling_v<IDim>,
        double>
total_interval_length(IdxRange<IDim> const& idx_range)
{
    IdxRange<IDim> dom_periodic(idx_range.front(), idx_range.extents() + 1);
    return std::fabs(ddc::rlength(dom_periodic));
}

//TODO: this should be directly handled by ddc::Discretisation really,
//      in the meantime, we do it ourselves
/**
 * @brief Calculate the Coordinate inside the domain.
 *
 * In the case of a periodic domain, a Coordinate can sometimes be found
 * outside the domain. In this case it is useful to be able to find the
 * equivalent coordinate inside the domain. This function makes that
 * possible.
 *
 * @param[in] coord
 *      The 1D coordinate we want to compute inside the domain.
 * @param[in] idx_range
 *      The domain where the coordinate is defined.
 *
 * @return The equivalent coordinate inside the domain.
 */
template <class IDim>
KOKKOS_INLINE_FUNCTION std::enable_if_t<
        IDim::continuous_dimension_type::PERIODIC,
        Coord<typename IDim::continuous_dimension_type>>
restrict_to_idx_range(
        Coord<typename IDim::continuous_dimension_type> coord,
        IdxRange<IDim> const& idx_range)
{
    using Coord1D = Coord<typename IDim::continuous_dimension_type>;
    double const x_min = ddc::rmin(idx_range);
    double const length = total_interval_length(idx_range);

    KOKKOS_ASSERT(length > 0);
    coord -= x_min;
    coord = Coord1D(Kokkos::fmod((double)coord, length));
    coord += x_min;
    if (coord < x_min)
        coord += length;
    return coord;
}

/**
 * @brief Calculate the Coordinate inside the domain.
 *
 * In the case of a periodic domain, a Coordinate can sometimes be found
 * outside the domain. In this case it is useful to be able to find the
 * equivalent coordinate inside the domain. This function makes that
 * possible.
 *
 * @param[inout] coord
 *      The 1D coordinate we want to compute inside the domain.
 *
 * @return The equivalent coordinate inside the domain.
 */
template <class BSpline>
KOKKOS_INLINE_FUNCTION void restrict_to_bspline_domain(
        Coord<typename BSpline::continuous_dimension_type>& coord)
{
    if constexpr (BSpline::is_periodic()) {
        if (coord < ddc::discrete_space<BSpline>().rmin()
            || coord > ddc::discrete_space<BSpline>().rmax()) {
            coord -= Kokkos::floor(
                             (coord - ddc::discrete_space<BSpline>().rmin())
                             / ddc::discrete_space<BSpline>().length())
                     * ddc::discrete_space<BSpline>().length();
        }
    }
}

/**
 * @brief Dump the coordinates of a field into the field.
 *
 * @param[in] exec_space The execution space on which the code will run.
 * @param[out] dump_coord The field which will contain the coordinates.
 */
template <class ExecSpace, class Grid1D, class Layout, class MemorySpace>
inline void dump_coordinates(
        ExecSpace exec_space,
        DField<IdxRange<Grid1D>, Layout, MemorySpace> dump_coord)
{
    const std::source_location location = std::source_location::current();
    ddc::parallel_for_each(
            location.function_name(),
            exec_space,
            dump_coord.domain(),
            KOKKOS_LAMBDA(Idx<Grid1D> i) { dump_coord(i) = ddc::coordinate(i); });
}

/**
 * @brief Dump the coordinates of a field into the field.
 *
 * @param[in] exec_space The execution space on which the code will run.
 * @param[out] dump_coord The field which will contain the coordinates.
 */
template <class ExecSpace, class Grid1D, class Layout, class MemorySpace>
inline void dump_coordinates(
        ExecSpace exec_space,
        Field<Coord<typename Grid1D::continuous_dimension_type>,
              IdxRange<Grid1D>,
              Layout,
              MemorySpace> dump_coord)
{
    const std::source_location location = std::source_location::current();
    ddc::parallel_for_each(
            location.function_name(),
            exec_space,
            dump_coord.domain(),
            KOKKOS_LAMBDA(Idx<Grid1D> i) { dump_coord(i) = ddc::coordinate(i); });
}

/**
 * @brief Computes the maximum distance between two adjacent points 
 * within an IdxRange.
 *
 * @param idx_range The domain on which the distance should be calculated.
 *
 * @return The maximum distance between two adjacent points.
 */
template <class GridDim>
double maximum_distance_between_adjacent_points(IdxRange<GridDim> const& idx_range)
{
    using IdxStep = IdxStep<GridDim>;
    using IdxDim = Idx<GridDim>;

    IdxStep const step(1);
    IdxRange<GridDim> idx_range_chopped = idx_range.remove_first(step);

    const std::source_location location = std::source_location::current();
    double const max_dist = ddc::parallel_transform_reduce(
            location.function_name(),
            Kokkos::DefaultExecutionSpace(),
            idx_range_chopped,
            0.,
            ddc::reducer::max<double>(),
            KOKKOS_LAMBDA(IdxDim const ix) {
                return ddc::coordinate(ix) - ddc::coordinate(ix - step);
            });

    return max_dist;
}

template <typename GridSubSet, typename GridSuperSet>
Idx<GridSubSet> find_first_point_not_in_superset(
        IdxRange<GridSubSet> const& idx_range_subset,
        IdxRange<GridSuperSet> const& idx_range_superset,
        ddc::Real tol = std::numeric_limits<ddc::Real>::epsilon())
{
    // Grids are ordered so a serial loop allows iterating over both sets simultaneously
    Idx<GridSuperSet> idx_superset = idx_range_superset.front();
    for (Idx<GridSubSet> idx_subset = idx_range_subset.front();
         idx_subset <= idx_range_subset.back();
         idx_subset++, idx_superset++) {
        // If points don't match check next point
        while (std::abs(ddc::coordinate(idx_subset) - ddc::coordinate(idx_superset)) > tol
               && idx_superset <= idx_range_superset.back())
            [[unlikely]]
            {
                idx_superset++;
            }
        // If point was not found in superset then points are not a subset
        if (idx_superset > idx_range_superset.back()) {
            return idx_subset;
        }
    }
    return idx_range_subset.back() + 1;
}

template <typename GridSubSet, typename GridSuperSet>
bool points_are_subset(
        IdxRange<GridSubSet> const& idx_range_subset,
        IdxRange<GridSuperSet> const& idx_range_superset,
        ddc::Real tol = std::numeric_limits<ddc::Real>::epsilon())
{
    if (idx_range_subset.size() > idx_range_superset.size()) {
        return false;
    } else {
        return find_first_point_not_in_superset(idx_range_subset, idx_range_superset, tol)
               == (idx_range_subset.back() + 1);
    }
}


/**
 * @brief Get the multi-dimensional index found at a given position in an index range.
 *
 * The index range is traversed in layout_right order (the last dimension varies fastest).
 * This is the inverse of the linearisation used to store a contiguous layout_right Field
 * defined on the index range.
 *
 * @param idx_range The index range.
 * @param linear_idx The position of the index in the index range (0 <= linear_idx < idx_range.size()).
 *
 * @return The index found at the position linear_idx.
 */
template <class... Dims>
KOKKOS_INLINE_FUNCTION Idx<Dims...> get_idx_from_linear_index(
        IdxRange<Dims...> const& idx_range,
        std::size_t linear_idx)
{
    if constexpr (sizeof...(Dims) == 0) {
        KOKKOS_ASSERT(linear_idx == 0);
        return Idx<>();
    } else {
        KOKKOS_ASSERT(linear_idx < idx_range.size());
        std::array<ddc::DiscreteVectorElement, sizeof...(Dims)> const extents
                = ddc::detail::array(idx_range.extents());
        IdxStep<Dims...> offset;
        std::array<ddc::DiscreteVectorElement, sizeof...(Dims)>& offsets
                = ddc::detail::array(offset);
        for (std::size_t i = sizeof...(Dims); i > 0; --i) {
            offsets[i - 1] = linear_idx % extents[i - 1];
            linear_idx /= extents[i - 1];
        }
        return idx_range.front() + offset;
    }
}

/**
 * @brief Get the position of a multi-dimensional index in an index range.
 *
 * The index range is traversed in layout_right order (the last dimension varies fastest).
 * This is the linearisation used to store a contiguous layout_right Field defined on the
 * index range. It is the inverse of get_idx_from_linear_index.
 *
 * @param idx_range The index range.
 * @param idx The index whose position is calculated (idx_range.contains(idx) must be true).
 *
 * @return The position of the index in the index range.
 */
template <class... Dims>
KOKKOS_INLINE_FUNCTION std::size_t get_linear_index_from_idx(
        IdxRange<Dims...> const& idx_range,
        Idx<Dims...> const& idx)
{
    if constexpr (sizeof...(Dims) == 0) {
        return 0;
    } else {
        KOKKOS_ASSERT(idx_range.contains(idx));
        std::array<ddc::DiscreteVectorElement, sizeof...(Dims)> const extents
                = ddc::detail::array(idx_range.extents());
        std::array<ddc::DiscreteVectorElement, sizeof...(Dims)> const offsets
                = ddc::detail::array(idx - idx_range.front());
        std::size_t linear_idx = 0;
        for (std::size_t i = 0; i < sizeof...(Dims); ++i) {
            linear_idx = linear_idx * extents[i] + offsets[i];
        }
        return linear_idx;
    }
}

/**
 * @brief Convert an IdxRange to an IdxRangeSlice (with stride 1).
 *
 * Convert an IdxRange to an IdxRangeSlice. The stride is set to 1. This
 * conversion is useful to assemble a multi-dimensional IdxRangeSlice but
 * iterating over an IdxRangeSlice is more costly than iterating over an
 * IdxRange.
 *
 * @param[in] idx_range The original index range.
 * @return The equivalent index range slice.
 */
template <ddc::concepts::discrete_dimension... Dims>
IdxRangeSlice<Dims...> to_strided_idx_range(IdxRange<Dims...> idx_range)
{
    return IdxRangeSlice<Dims...>(
            idx_range.front(),
            idx_range.extents(),
            IdxStep<Dims...> {IdxStep<Dims> {1}...});
}
  
/**
 * @brief Get the value of an element of a Field from the CPU.
 *
 * If the Field is stored in a memory space which is not accessible from the host
 * (e.g. on GPU) then the element is copied to the host. Only the requested element
 * is copied. This function should not be called in a loop; it is designed for
 * occasional access (e.g. to read a single value for diagnostics or tests).
 *
 * @param field The field containing the element.
 * @param idx The index of the element in the field.
 *
 * @return A copy of the element on the host.
 */
template <class ElementType, class... Dims, class Layout, class MemorySpace>
ElementType get_value_on_host(
        ConstField<ElementType, IdxRange<Dims...>, MemorySpace, Layout> field,
        std::type_identity_t<Idx<Dims...>> const& idx)
{
    assert(field.domain().contains(idx));
    if constexpr (Kokkos::SpaceAccessibility<Kokkos::HostSpace, MemorySpace>::accessible) {
        return field(idx);
    } else {
        ElementType value;
        Kokkos::deep_copy(value, field[idx].allocation_kokkos_view());
        return value;
    }
}
} // namespace ddcHelper

//-----------------------------------------------------------------------------

namespace detail {
template <class, class>
struct OnMemorySpace
{
};

/**
 * @brief Set a `ddc::Chunk` on a given NewMemorySpace.
 * @tparam NewMemorySpace The new memory space. 
 * @tparam ElementType Type of the elements in the ddc::Chunk.
 * @tparam SupportType Type of the domain of the ddc::Chunk.
 * @tparam Allocator Allocator type (see ddc::KokkosAllocator).
 * @see ddc::Chunk
 */
template <class NewMemorySpace, class ElementType, class SupportType, class Allocator>
struct OnMemorySpace<NewMemorySpace, ddc::Chunk<ElementType, SupportType, Allocator>>
{
    using type = typename ddc::
            Chunk<ElementType, SupportType, ddc::KokkosAllocator<ElementType, NewMemorySpace>>;
};

/**
 * @brief Get a new `ddc::ChunkSpan` type with the same parametrisation
 * except in the memory space which is set to NewMemorySpace.
 * @tparam NewMemorySpace The new memory space. 
 * @tparam ElementType Type of the elements in the ddc::Chunk.
 * @tparam SupportType Type of the domain of the ddc::Chunk.
 * @tparam Layout Layout tag (see Kokkos).
 * @tparam MemorySpace The original memory space of the chunk.
 * @see ddc::ChunkSpan
 */
template <
        class NewMemorySpace,
        class ElementType,
        class SupportType,
        class Layout,
        class MemorySpace>
struct OnMemorySpace<NewMemorySpace, ddc::ChunkSpan<ElementType, SupportType, Layout, MemorySpace>>
{
    using type = typename ddc::ChunkSpan<ElementType, SupportType, Layout, NewMemorySpace>;
};

template <template <class Tag> class Templ, class TypeSeq>
struct ApplyTemplateToTypeSeq;

template <template <class Tag> class Templ, class... Tags>
struct ApplyTemplateToTypeSeq<Templ, ddc::TypeSeq<Tags...>>
{
    using type = ddc::TypeSeq<Templ<Tags>...>;
};

/// R contains all elements that are in A and B.
/// Remark 1: This operation preserves the order from B.
/// Remark 2: It is similar to the set intersection in the set theory.
/// Example: A = [a, b, c], B = [z, c, y], R = [c]
template <class TagSeqA, class TagSeqB, class TagSeqR>
struct TypeSeqIntersection;

template <class TypeSeqA, class TypeSeqR>
struct TypeSeqIntersection<TypeSeqA, ddc::TypeSeq<>, TypeSeqR>
{
    using type = TypeSeqR;
};

template <class TypeSeqA, class HeadTagsB, class... TailTagsB, class... TagsR>
struct TypeSeqIntersection<TypeSeqA, ddc::TypeSeq<HeadTagsB, TailTagsB...>, ddc::TypeSeq<TagsR...>>
{
    using type = std::conditional_t<
            ddc::in_tags_v<HeadTagsB, TypeSeqA>,
            typename TypeSeqIntersection<
                    TypeSeqA,
                    ddc::TypeSeq<TailTagsB...>,
                    ddc::TypeSeq<TagsR..., HeadTagsB>>::type,
            typename TypeSeqIntersection<
                    TypeSeqA,
                    ddc::TypeSeq<TailTagsB...>,
                    ddc::TypeSeq<TagsR...>>::type>;
};


template <class ValidIndexSet>
struct ToCoord;

template <class... Dims>
struct ToCoord<ddc::TypeSeq<Dims...>>
{
    using type = Coord<Dims...>;
};


} // namespace detail

/**
 * @brief Alias template helper returning the type of a `ddc::Chunk`, a `ddc::ChunkSpan`, a `VectorFieldMem`
 * or a `VectorField` on a MemorySpace.
 */
template <class MemorySpace, class C>
using on_memory_space_t = typename detail::OnMemorySpace<MemorySpace, C>::type;

/**
 * @brief Alias template helper returning the "host" version of a `ddc::Chunk`, a `ddc::ChunkSpan`,
 * a `VectorFieldMem` or a `VectorField`.
 */
template <class C>
using host_t = on_memory_space_t<Kokkos::HostSpace, C>;

/**
 * @brief Alias template helper returning the "device" version of a `ddc::Chunk`, a `ddc::ChunkSpan`,
 * a `VectorFieldMem` or a `VectorField`.
 */
template <class C>
using device_t = on_memory_space_t<Kokkos::DefaultExecutionSpace::memory_space, C>;



namespace ddcHelper {
/// A helper to get a type sequence by applying a template to a sequence of type tags.
template <template <class Tag> class Templ, class TypeSeq>
using apply_template_to_type_seq_t = typename detail::ApplyTemplateToTypeSeq<Templ, TypeSeq>::type;

/// A helper to find all types which are found in both TypeSeq1 and TypeSeq2
template <class TypeSeq1, class TypeSeq2>
using type_seq_intersection_t =
        typename detail::TypeSeqIntersection<TypeSeq1, TypeSeq2, ddc::TypeSeq<>>::type;

/// Get a coordinate from a TypeSeq
template <class ValidIndexSet>
using to_coord_t = typename detail::ToCoord<ValidIndexSet>::type;

template <class T>
bool constexpr is_coordinate_v = ddc::detail::is_tagged_vector_v<T>;
} // namespace ddcHelper
