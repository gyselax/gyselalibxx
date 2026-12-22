// SPDX-License-Identifier: MIT
#pragma once

#include <array>

#include <ddc/ddc.hpp>

#include "ddc_aliases.hpp"
#include "edge.hpp"
#include "interface.hpp"
#include "patch.hpp"
#include "type_seq_tools.hpp"

namespace connectivity_details {

/**
 * Helper local to connectivity_details to ensure the Interface type from the
 * global namespace is initialised with edges passed in the correct order.
 */
template <concepts::Edge Edge, concepts::Edge OEdge, bool Orientations>
using Interface = std::conditional_t<
        (get_edge_patch_id<Edge>() < get_edge_patch_id<OEdge>()),
        ::Interface<Edge, OEdge, Orientations>,
        ::Interface<OEdge, Edge, Orientations>>;

/**
 * @brief A class which finds all interfaces connected to a given patch.
 *
 * @tparam Patch The patch whose connections are being searched for.
 * @tparam InterfaceTypeSeq A DDC type sequence containing all the possible Interfaces.
 */
template <concepts::Patch Patch, ddc::concepts::type_seq InterfaceTypeSeq>
struct PatchConnection;

/// Specialisation of PatchConnection for an empty interface list.
template <concepts::Patch Patch>
struct PatchConnection<Patch, ddc::TypeSeq<>>
{
    /// The type found by the class.
    using type = ddc::TypeSeq<>;
};

/// Specialisation of PatchConnection for an interface list with one element.
template <concepts::Patch Patch, class InterfaceType>
struct PatchConnection<Patch, ddc::TypeSeq<InterfaceType>>
{
    /// The type found by the class.
    using type = std::conditional_t<
            InterfaceType::template connected_to_patch<Patch>(),
            ddc::TypeSeq<InterfaceType>,
            ddc::TypeSeq<>>;
};

/// Specialisation of PatchConnection to iterate recursively over the interface type sequence.
template <concepts::Patch Patch, class InterfaceType1, class... RemainingInterfaceTypes>
struct PatchConnection<Patch, ddc::TypeSeq<InterfaceType1, RemainingInterfaceTypes...>>
{
    /// The type found by the class.
    using type = ddc::type_seq_merge_t<
            typename PatchConnection<Patch, ddc::TypeSeq<InterfaceType1>>::type,
            typename PatchConnection<Patch, ddc::TypeSeq<RemainingInterfaceTypes...>>::type>;
};

/**
 * @brief A class which finds all edges which are not OutsideEdge types.
 *
 * @tparam A DDC type sequence containing all the possible Edges.
 */
template <ddc::concepts::type_seq TypeSeq>
struct StripOutsideEdges;

/// Specialisation of StripOutsideEdges for an empty list of edges.
template <>
struct StripOutsideEdges<ddc::TypeSeq<>>
{
    /// The type found by the class.
    using type = ddc::TypeSeq<>;
};

/// Specialisation of StripOutsideEdges to iterate recursively over the edge type sequence.
template <concepts::Edge EdgeType1, class... RemainingEdgeTypes>
struct StripOutsideEdges<ddc::TypeSeq<EdgeType1, RemainingEdgeTypes...>>
{
    /// The type found by the class.
    using type = ddc::type_seq_merge_t<
            std::conditional_t<
                    std::is_same_v<EdgeType1, OutsideEdge>,
                    ddc::TypeSeq<>,
                    ddc::TypeSeq<EdgeType1>>,
            typename StripOutsideEdges<ddc::TypeSeq<RemainingEdgeTypes...>>::type>;
};

/**
 * @brief A class to convert a type sequence to a tuple type.
 * @tparam The type sequence.
 */
template <ddc::concepts::type_seq TypeSeq>
struct ToTuple;

/// Specialisation of ToTuple for type sequences.
template <class... I>
struct ToTuple<ddc::TypeSeq<I...>>
{
    /// The type found by the class.
    using type = std::tuple<I...>;
};

/**
 * @brief A class to find all the patches used by the various edges.
 * @tparam A DDC type sequence containing all the Edges.
 */
template <ddc::concepts::type_seq TypeSeq>
struct ExtractPatches;

/// Specialisation of ExtractPatches for an empty patch list.
template <>
struct ExtractPatches<ddc::TypeSeq<>>
{
    /// The type found by the class.
    using type = ddc::TypeSeq<>;
};

/// Specialisation of ExtractPatches to iterate recursively over the edge type sequence.
template <concepts::Edge EdgeType1, concepts::Edge... EdgeTypes>
struct ExtractPatches<ddc::TypeSeq<EdgeType1, EdgeTypes...>>
{
    /// The type found by the class.
    using type = ddc::type_seq_merge_t<
            ddc::TypeSeq<typename EdgeType1::associated_patch>,
            typename ExtractPatches<ddc::TypeSeq<EdgeTypes...>>::type>;
};

/**
 * @brief A class to locate a patch which contains the specified grid.
 * @tparam The identifying grid.
 * @tparam A DDC type sequence containing all possible patches.
 */
template <ddc::concepts::discrete_dimension Grid1D, ddc::concepts::type_seq PatchTypeSeq>
struct FindPatch;

/// Specialisation of FindPatch for an empty patch list.
template <ddc::concepts::discrete_dimension Grid1D>
struct FindPatch<Grid1D, ddc::TypeSeq<>>
{
    // This class should not be reached in the recursion. Raise a readable error (based on the
    // template arguments) if it is instantiated.
    static_assert(!std::is_same_v<Grid1D, Grid1D>, "No patches found using dimension.");
};

/**
 * @brief Helper for FindPatch which either returns the first patch in the type sequence
 * (if it contains the grid) or continues the search over the remaining patches.
 * @tparam Grid1D The identifying grid.
 * @tparam PatchTypeSeq A DDC type sequence containing all remaining possible patches.
 * @tparam FirstPatchMatches Indicates whether the first patch in PatchTypeSeq contains Grid1D.
 */
template <class Grid1D, class PatchTypeSeq, bool FirstPatchMatches>
struct FindPatchImpl;

/// Specialisation of FindPatchImpl for the case where the first patch contains the grid.
template <class Grid1D, class Patch1, class... RemainingPatchTypes>
struct FindPatchImpl<Grid1D, ddc::TypeSeq<Patch1, RemainingPatchTypes...>, true>
{
    /// The type found by the class.
    using type = Patch1;
};

/// Specialisation of FindPatchImpl to iterate recursively over the patch type sequence.
template <class Grid1D, class Patch1, class... RemainingPatchTypes>
struct FindPatchImpl<Grid1D, ddc::TypeSeq<Patch1, RemainingPatchTypes...>, false>
{
    /// The type found by the class.
    using type = typename FindPatch<Grid1D, ddc::TypeSeq<RemainingPatchTypes...>>::type;
};

/**
 * Specialisation of FindPatch which checks whether Grid1 or Grid2 of the first patch in
 * the type sequence matches Grid1D, and otherwise iterates recursively over the patch
 * type sequence.
 */
template <
        ddc::concepts::discrete_dimension Grid1D,
        concepts::Patch Patch1,
        concepts::Patch... RemainingPatchTypes>
struct FindPatch<Grid1D, ddc::TypeSeq<Patch1, RemainingPatchTypes...>>
{
    /// The type found by the class.
    using type = typename FindPatchImpl<
            Grid1D,
            ddc::TypeSeq<Patch1, RemainingPatchTypes...>,
            ddc::in_tags_v<Grid1D, ddc::TypeSeq<typename Patch1::Grid1, typename Patch1::Grid2>>>::
            type;
};

/**
 * @brief A class to locate an interface which contains the specified edge.
 * @tparam The edge being located.
 * @tparam A DDC type sequence of possible interfaces.
 */
template <concepts::Edge Edge, ddc::concepts::type_seq InterfaceTypeSeq>
struct FindInterface;

/// Specialisation of FindInterface for an empty interface list.
template <concepts::Edge Edge>
struct FindInterface<Edge, ddc::TypeSeq<>>
{
    // This class should not be reached in the recursion. Raise a readable error (based on the
    // template arguments) if it is instantiated.
    static_assert(!std::is_same_v<Edge, Edge>, "Edge not found in collection of interfaces.");
};

/// Specialisation of FindInterface to iterate recursively over the interface type sequence.
template <concepts::Edge Edge, class Interface1, class... RemainingInterfaceTypes>
struct FindInterface<Edge, ddc::TypeSeq<Interface1, RemainingInterfaceTypes...>>
{
    // Should instantiate specialisations below instead of this specialisation
    static_assert(!std::is_same_v<Edge, typename Interface1::Edge1>);
    static_assert(!std::is_same_v<Edge, typename Interface1::Edge2>);
    /// The type found by the class.
    using type = typename FindInterface<Edge, ddc::TypeSeq<RemainingInterfaceTypes...>>::type;
};

/// Specialisation of FindInterface for the case where Edge1 from the first interface matches Edge.
template <
        concepts::Edge Edge,
        concepts::Edge OEdge,
        bool Orientations,
        class... RemainingInterfaceTypes>
struct FindInterface<
        Edge,
        ddc::TypeSeq<::Interface<Edge, OEdge, Orientations>, RemainingInterfaceTypes...>>
{
    /// The type found by the class.
    using type = Interface<Edge, OEdge, Orientations>;
};

/// Specialisation of FindInterface for the case where Edge1 from the second interface matches Edge.
template <
        concepts::Edge Edge,
        concepts::Edge OEdge,
        bool Orientations,
        class... RemainingInterfaceTypes>
struct FindInterface<
        Edge,
        ddc::TypeSeq<::Interface<OEdge, Edge, Orientations>, RemainingInterfaceTypes...>>
{
    /// The type found by the class.
    using type = Interface<OEdge, Edge, Orientations>;
};

/**
 * @brief A class to flip the edges in an interface to ensure that the correct edge comes first.
 * @tparam InterfaceType The interface being modified.
 * @tparam FirstEdge The edge which should be first in the interface.
 */
template <class InterfaceType, concepts::Edge FirstEdge>
struct EnforceFirstInterfaceEdge;

/// Specialisation of EnforceFirstInterfaceEdge for an interface which is already correctly arranged.
template <concepts::Edge FirstEdge, concepts::Edge Edge2, bool Orientations>
struct EnforceFirstInterfaceEdge<::Interface<FirstEdge, Edge2, Orientations>, FirstEdge>
{
    /// The interface type
    using type = Interface<FirstEdge, Edge2, Orientations>;
};

/// Specialisation of EnforceFirstInterfaceEdge for an interface which needs rearranging.
template <concepts::Edge FirstEdge, concepts::Edge Edge2, bool Orientations>
struct EnforceFirstInterfaceEdge<::Interface<Edge2, FirstEdge, Orientations>, FirstEdge>
{
    /// The interface type
    using type = Interface<FirstEdge, Edge2, Orientations>;
};

/// A tool to flip the edges in an interface to ensure that the correct edge comes first.
template <class InterfaceType, concepts::Edge FirstEdge>
using enforce_first_interface_edge_t =
        typename EnforceFirstInterfaceEdge<InterfaceType, FirstEdge>::type;

/**
 * @brief A class to get the opposite edge of a grid line from one of the edges.
 * @tparam EdgeType The start edge connected to a grid line.
 */
template <concepts::Edge EdgeType>
struct SwapExtremity;

/// Specialisation of SwapExtremity for an edge at the front end of a grid line.
template <concepts::Patch Patch, ddc::concepts::discrete_dimension Grid1D>
struct SwapExtremity<Edge<Patch, Grid1D, FRONT>>
{
    /// The type found by the class.
    using type = Edge<Patch, Grid1D, BACK>;
};

/// Specialisation of SwapExtremity for an edge at the back end of a grid line.
template <concepts::Patch Patch, ddc::concepts::discrete_dimension Grid1D>
struct SwapExtremity<Edge<Patch, Grid1D, BACK>>
{
    /// The type found by the class.
    using type = Edge<Patch, Grid1D, FRONT>;
};

} // namespace connectivity_details

/**
 * @brief A utility to get the other edge in an interface.
 * @tparam StartEdge The edge whose equivalent we are looking for.
 * @tparam InterfaceTypeSeq The DDC type sequence describing all possible interfaces which might
 *                  contain the start edge.
 */
template <concepts::Edge StartEdge, ddc::concepts::type_seq InterfaceTypeSeq>
using equivalent_edge_t = typename connectivity_details::
        FindInterface<StartEdge, InterfaceTypeSeq>::type::template OtherEdge<StartEdge>;

namespace connectivity_details {
/**
 * @brief An enumerate to help when inserting elements into a type sequence.
 */
enum InsertPosition { FrontInsert, BackInsert };

/**
 * @brief A class which helps insert an element into a type sequence.
 * @tparam ToInsert The element to be inserted into the type sequence.
 * @tparam TypeSeq A type sequence into which elements will be inserted.
 * @tparam insert_pos The position where the element should be inserted (back/front).
 */
template <class ToInsert, ddc::concepts::type_seq TypeSeq, InsertPosition insert_pos>
struct AddToTypeSeq;

/// Specialisation of AddToTypeSeq to add an element at the front of the type sequence.
template <class ToInsert, ddc::concepts::type_seq TypeSeq>
struct AddToTypeSeq<ToInsert, TypeSeq, FrontInsert>
{
    /// The type found by the class.
    using type = ddc::type_seq_merge_t<TypeSeq, ddc::TypeSeq<ToInsert>>;
};

/// Specialisation of AddToTypeSeq to add an element at the back of the type sequence.
template <class ToInsert, ddc::concepts::type_seq TypeSeq>
struct AddToTypeSeq<ToInsert, TypeSeq, BackInsert>
{
    /// The type found by the class.
    using type = ddc::type_seq_merge_t<ddc::TypeSeq<ToInsert>, TypeSeq>;
};

/**
 * @brief A class which collects interfaces along a given dimension on a specified direction
 *          from a starting edge.
 *
 * @tparam StartEdge The edge from which the collection should begin.
 * @tparam InterfaceTypeSeq A DDC type sequence containing all the possible Interfaces.
 * @tparam insert_pos The position where the element should be inserted (back/front).
 * @tparam FoundInterfaces The interfaces that have been discovered so far along the given
 *                      dimension and direction.
 */
template <
        concepts::Edge StartEdge,
        ddc::concepts::type_seq InterfaceTypeSeq,
        InsertPosition insert_pos,
        class FoundInterfaces = ddc::TypeSeq<>,
        concepts::Edge MatchingEdge = equivalent_edge_t<StartEdge, InterfaceTypeSeq>,
        bool interface_already_found // Periodic case
        = ddc::in_tags_v<
                enforce_first_interface_edge_t<
                        typename FindInterface<StartEdge, InterfaceTypeSeq>::type,
                        std::conditional_t<StartEdge::extremity == FRONT, MatchingEdge, StartEdge>>,
                FoundInterfaces>>
struct CollectInterfacesAlongDim;

/// Specialisation of CollectInterfacesAlongDim to iterate recursively over the interfaces on the dimension.
template <
        concepts::Edge StartEdge,
        ddc::concepts::type_seq InterfaceTypeSeq,
        InsertPosition insert_pos,
        class FoundInterfaces,
        concepts::Edge MatchingEdge>
struct CollectInterfacesAlongDim<
        StartEdge,
        InterfaceTypeSeq,
        insert_pos,
        FoundInterfaces,
        MatchingEdge,
        false>
{
    /// The new list of interfaces that have been found including the interface from the current patch.
    using NewInterfaceList = typename AddToTypeSeq<
            enforce_first_interface_edge_t<
                    typename FindInterface<StartEdge, InterfaceTypeSeq>::type,
                    std::conditional_t<StartEdge::extremity == FRONT, MatchingEdge, StartEdge>>,
            FoundInterfaces,
            insert_pos>::type;
    /// The type found by the class.
    using type = typename CollectInterfacesAlongDim<
            typename SwapExtremity<MatchingEdge>::type,
            InterfaceTypeSeq,
            insert_pos,
            NewInterfaceList>::type;
};

/// Specialisation of CollectInterfacesAlongDim to stop when the interface has already been identified (due to periodicity).
template <
        concepts::Edge StartEdge,
        ddc::concepts::type_seq InterfaceTypeSeq,
        InsertPosition insert_pos,
        class FoundInterfaces,
        concepts::Edge MatchingEdge>
struct CollectInterfacesAlongDim<
        StartEdge,
        InterfaceTypeSeq,
        insert_pos,
        FoundInterfaces,
        MatchingEdge,
        true>
{
    /// The type found by the class.
    using type = FoundInterfaces;
};

/// Specialisation of CollectInterfacesAlongDim to stop when there are no more interfaces.
template <
        concepts::Edge StartEdge,
        ddc::concepts::type_seq InterfaceTypeSeq,
        InsertPosition insert_pos,
        class FoundInterfaces>
struct CollectInterfacesAlongDim<
        StartEdge,
        InterfaceTypeSeq,
        insert_pos,
        FoundInterfaces,
        OutsideEdge,
        false>
{
    /// The type found by the class.
    using type = typename AddToTypeSeq<
            enforce_first_interface_edge_t<
                    typename FindInterface<StartEdge, InterfaceTypeSeq>::type,
                    std::conditional_t<StartEdge::extremity == FRONT, OutsideEdge, StartEdge>>,
            FoundInterfaces,
            insert_pos>::type;
};

/**
 * @brief A class which collects grids along a given dimension on a specified direction
 *          from a starting edge.
 *
 * @tparam StartEdge The edge from which the collection should begin.
 * @tparam InterfaceTypeSeq A DDC type sequence containing all the possible Interfaces.
 * @tparam insert_pos The position where the element should be inserted (back/front).
 * @tparam FoundGrids The grids that have been discovered so far along the given
 *                      dimension and direction.
 */
template <
        concepts::Edge StartEdge,
        ddc::concepts::type_seq InterfaceTypeSeq,
        InsertPosition insert_pos,
        ddc::concepts::type_seq FoundGrids = ddc::TypeSeq<>,
        concepts::Edge MatchingEdge = equivalent_edge_t<StartEdge, InterfaceTypeSeq>,
        bool grid_already_found // Periodic case
        = ddc::in_tags_v<typename StartEdge::perpendicular_grid, FoundGrids>>
struct CollectGridsAlongDim;

/// Specialisation of CollectGridsAlongDim to iterate recursively over the grids on the dimension.
template <
        concepts::Edge StartEdge,
        ddc::concepts::type_seq InterfaceTypeSeq,
        InsertPosition insert_pos,
        ddc::concepts::type_seq FoundGrids,
        concepts::Edge MatchingEdge>
struct CollectGridsAlongDim<
        StartEdge,
        InterfaceTypeSeq,
        insert_pos,
        FoundGrids,
        MatchingEdge,
        false>
{
    /// The new list of grids that have been found including the grid from the current patch.
    using NewGridList =
            typename AddToTypeSeq<typename StartEdge::perpendicular_grid, FoundGrids, insert_pos>::
                    type;
    /// The type found by the class.
    using type = typename CollectGridsAlongDim<
            typename SwapExtremity<MatchingEdge>::type,
            InterfaceTypeSeq,
            insert_pos,
            NewGridList>::type;
};

/// Specialisation of CollectGridsAlongDim to stop when the grid has already been identified (due to periodicity).
template <
        concepts::Edge StartEdge,
        ddc::concepts::type_seq InterfaceTypeSeq,
        InsertPosition insert_pos,
        ddc::concepts::type_seq FoundGrids,
        concepts::Edge MatchingEdge>
struct CollectGridsAlongDim<StartEdge, InterfaceTypeSeq, insert_pos, FoundGrids, MatchingEdge, true>
{
    /// The type found by the class.
    using type = FoundGrids;
};

/// Specialisation of CollectGridsAlongDim to stop when there are no more grids.
template <
        concepts::Edge StartEdge,
        ddc::concepts::type_seq InterfaceTypeSeq,
        InsertPosition insert_pos,
        ddc::concepts::type_seq FoundGrids>
struct CollectGridsAlongDim<StartEdge, InterfaceTypeSeq, insert_pos, FoundGrids, OutsideEdge, false>
{
    /// The type found by the class.
    using type =
            typename AddToTypeSeq<typename StartEdge::perpendicular_grid, FoundGrids, insert_pos>::
                    type;
};

/**
 * @brief A class which collects all grids along a given dimension in both directions.
 *
 * @tparam StartPatch The patch from which the collection should begin.
 * @tparam Grid1D The first grid to be included (this describes the dimension along which
 *                  grids are collected).
 * @tparam InterfaceTypeSeq A DDC type sequence containing all the possible Interfaces.
 */
template <
        concepts::Patch StartPatch,
        ddc::concepts::discrete_dimension Grid1D,
        ddc::concepts::type_seq InterfaceTypeSeq>
struct CollectAllGridsOnDim
{
private:
    /**
     * @brief The type sequence describing all grids found by iterating along this
     * dimension in the backwards direction.
     *
     * This is found by working backward from front (start) of grid inserting each
     * new grid at the start of the sequence.
     */
    using BackwardTypeSeq = typename CollectGridsAlongDim<
            Edge<StartPatch, Grid1D, FRONT>,
            InterfaceTypeSeq,
            BackInsert>::type;
    // Remove the final element so ForwardTypeSeq doesn't find these elements again in the
    // periodic case and doesn't stop upon encountering Grid1D.
    using NonOverlappingBackwardTypeSeq
            = type_seq_range_t<BackwardTypeSeq, 0, ddc::type_seq_size_v<BackwardTypeSeq> - 1>;
    // Work forward from back (end) of grid inserting each new grid at the end of the sequence
    using ForwardTypeSeq = typename CollectGridsAlongDim<
            Edge<StartPatch, Grid1D, BACK>,
            InterfaceTypeSeq,
            FrontInsert,
            NonOverlappingBackwardTypeSeq>::type;

public:
    /// The type found by the class.
    using type = ddc::type_seq_merge_t<BackwardTypeSeq, ForwardTypeSeq>;
};

/**
 * @brief A class which collects all grids along a given dimension in both directions.
 *
 * @tparam StartPatch The patch from which the collection should begin.
 * @tparam Grid1D The first grid to be included (this describes the dimension along which
 *                  grids are collected).
 * @tparam InterfaceTypeSeq A DDC type sequence containing all the possible Interfaces.
 */
template <
        concepts::Patch StartPatch,
        ddc::concepts::discrete_dimension Grid1D,
        ddc::concepts::type_seq InterfaceTypeSeq>
struct CollectAllInterfacesOnDim
{
    /**
     * @brief The type sequence describing all grids found by iterating along this
     * dimension in the backwards direction.
     *
     * This is found by working backward from front (start) of grid inserting each
     * new grid at the start of the sequence.
     */
    using BackwardTypeSeq = typename CollectInterfacesAlongDim<
            Edge<StartPatch, Grid1D, FRONT>,
            InterfaceTypeSeq,
            BackInsert>::type;
    /// The type found by the class.
    using type = ddc::type_seq_merge_t<
            BackwardTypeSeq,
            // Work forward from back (end) of grid inserting each new grid at the end of the sequence
            typename CollectInterfacesAlongDim<
                    Edge<StartPatch, Grid1D, BACK>,
                    InterfaceTypeSeq,
                    FrontInsert,
                    BackwardTypeSeq>::type>;
};

/**
 * @brief A class to create a type sequence which contains the index range if it can be used to index the grid.
 * @tparam QueryGrid1D The grid which may or may not be present in the index range.
 * @tparam IdxRangeType The index range type being checked.
 */
template <
        ddc::concepts::discrete_dimension QueryGrid1D,
        ddc::concepts::discrete_domain IdxRangeType>
struct SelectRelevantIdxRangeType;

/// Specialisation of SelectRelevantIdxRangeType to get access to the grids in the index range.
template <
        ddc::concepts::discrete_dimension QueryGrid1D,
        ddc::concepts::discrete_dimension... IdxRangeGrids>
struct SelectRelevantIdxRangeType<QueryGrid1D, IdxRange<IdxRangeGrids...>>
{
    /// The type found by the class.
    using type = std::conditional_t<
            ddc::in_tags_v<QueryGrid1D, ddc::TypeSeq<IdxRangeGrids...>>,
            ddc::TypeSeq<IdxRange<IdxRangeGrids...>>,
            ddc::TypeSeq<>>;
};

/**
 * @brief A class to find any index range types which contain an index range defined on the
 *      provided grid.
 *      E.g. Grid1, std::tuple<IdxRange<Grid1, Grid2>, IdxRange<Grid3,Grid4>> will
 *      find: ddc::TypeSeq<IdxRange<Grid1, Grid2>>
 *
 * @tparam QueryGrid1D The grid being searched for.
 * @tparam A tuple of index ranges which may contain the relevant grid.
 */
template <ddc::concepts::discrete_dimension QueryGrid1D, class IdxRangeTuple>
struct FindRelevantIdxRangeType;

/// Specialisation of FindRelevantIdxRangeType for an empty list of index range types.
template <ddc::concepts::discrete_dimension QueryGrid1D>
struct FindRelevantIdxRangeType<QueryGrid1D, std::tuple<>>
{
    /// The type found by the class.
    using type = ddc::TypeSeq<>;
};

/// Specialisation of FindRelevantIdxRangeType to iterate recursively over the possible index range types.
template <
        ddc::concepts::discrete_dimension QueryGrid1D,
        ddc::concepts::discrete_domain IdxRangeHead,
        class... IdxRangeTypes>
struct FindRelevantIdxRangeType<QueryGrid1D, std::tuple<IdxRangeHead, IdxRangeTypes...>>
{
    /// The type found by the class.
    using type = ddc::type_seq_merge_t<
            typename SelectRelevantIdxRangeType<QueryGrid1D, IdxRangeHead>::type,
            typename FindRelevantIdxRangeType<QueryGrid1D, std::tuple<IdxRangeTypes...>>::type>;
};

/**
 * @brief A class to check that all the patches in a type sequence have different ids.
 * @tparam PatchTypeSeq A DDC type sequence of patches.
 */
template <ddc::concepts::type_seq PatchTypeSeq>
struct PatchIdsAreUnique;

/// Specialisation of PatchIdsAreUnique to unpack the patches.
template <concepts::Patch... Patches>
struct PatchIdsAreUnique<ddc::TypeSeq<Patches...>>
{
    /// True if all the patch ids are different, false otherwise.
    static constexpr bool value = []() {
        std::array<std::size_t, sizeof...(Patches)> const ids {Patches::id...};
        for (std::size_t i = 0; i < ids.size(); ++i) {
            for (std::size_t j = i + 1; j < ids.size(); ++j) {
                if (ids[i] == ids[j]) {
                    return false;
                }
            }
        }
        return true;
    }();
};

/**
 * @brief A class to locate the patches which contain the specified grids.
 * @tparam GridTypeSeq A DDC type sequence of the identifying grids.
 * @tparam PatchTypeSeq A DDC type sequence containing all possible patches.
 */
template <ddc::concepts::type_seq GridTypeSeq, ddc::concepts::type_seq PatchTypeSeq>
struct FindPatches;

/// Specialisation of FindPatches to unpack the grids.
template <ddc::concepts::discrete_dimension... Grids, ddc::concepts::type_seq PatchTypeSeq>
struct FindPatches<ddc::TypeSeq<Grids...>, PatchTypeSeq>
{
    /// The type found by the class.
    using type = ddc::TypeSeq<typename FindPatch<Grids, PatchTypeSeq>::type...>;
};


/// @brief Struct to identify if all the patches are on the same continuous dimensions.
template <ddc::concepts::type_seq PatchSeq>
struct PatchesShareDims;

/// @brief Struct to identify if all the patches are on the same continuous dimensions.
template <class Patch0, class... Patches>
struct PatchesShareDims<ddc::TypeSeq<Patch0, Patches...>>
{
    /// True if the patches are on the same continuous dimensions.
    static constexpr bool value
            = (((std::is_same_v<typename Patch0::Dim1, typename Patches::Dim1>)&&(
                       std::is_same_v<typename Patch0::Dim2, typename Patches::Dim2>))
               && ...);
};

/// @brief Struct to extract all the edges of a sequence of interfaces.
template <ddc::concepts::type_seq InterfaceSeq>
struct ExtractEdges;

/// @brief Struct to extract all the edges of a sequence of interfaces.
template <class... Interfaces>
struct ExtractEdges<ddc::TypeSeq<Interfaces...>>
{
    /// @brief A type sequence of edges from the interfaces.
    using type = ddc::TypeSeq<typename Interfaces::Edge1..., typename Interfaces::Edge2...>;
};

} // end namespace connectivity_details

/// A tool to check that all the patches in a type sequence have different ids.
template <ddc::concepts::type_seq PatchTypeSeq>
inline constexpr bool patch_ids_are_unique_v
        = connectivity_details::PatchIdsAreUnique<PatchTypeSeq>::value;

/// A tool for converting a DDC type sequence to a tuple type.
template <ddc::concepts::type_seq TypeSeq>
using to_tuple_t = typename connectivity_details::ToTuple<TypeSeq>::type;

/// A tool to find all edges which are not OutsideEdge types.
template <concepts::Edge... EdgeType>
using strip_outside_edges_t =
        typename connectivity_details::StripOutsideEdges<ddc::TypeSeq<EdgeType...>>::type;

/// A tool to find all the patches used by the various edges.
template <ddc::concepts::type_seq EdgeTypeSeq>
using extract_patches_t = typename connectivity_details::ExtractPatches<EdgeTypeSeq>::type;

/// A tool to find all interfaces directly connected to the start patch.
template <concepts::Patch StartPatch, ddc::concepts::type_seq InterfaceTypeSeq>
using interfaces_of_patch_t =
        typename connectivity_details::PatchConnection<StartPatch, InterfaceTypeSeq>::type;

/// A tool to find a patch which contains the specified grid.
template <ddc::concepts::discrete_dimension Grid1D, ddc::concepts::type_seq PatchTypeSeq>
using find_patch_t = typename connectivity_details::FindPatch<Grid1D, PatchTypeSeq>::type;

/// A tool to find the patches which contain the specified grids (in the same order as the grids).
template <ddc::concepts::type_seq GridTypeSeq, ddc::concepts::type_seq PatchTypeSeq>
using find_patches_t = typename connectivity_details::FindPatches<GridTypeSeq, PatchTypeSeq>::type;

/// A tool to find the interface which contains a specified edge.
template <concepts::Edge EdgeType, ddc::concepts::type_seq InterfaceTypeSeq>
using find_associated_interface_t =
        typename connectivity_details::FindInterface<EdgeType, InterfaceTypeSeq>::type;

/// A tool to collect all grids along a given line including the specified grid.
template <
        concepts::Patch StartPatch,
        ddc::concepts::discrete_dimension Grid1D,
        ddc::concepts::type_seq InterfaceTypeSeq>
using collect_grids_on_dim_t = typename connectivity_details::
        CollectAllGridsOnDim<StartPatch, Grid1D, InterfaceTypeSeq>::type;

/// A tool to collect all interfaces along a given line including the specified grid.
template <
        concepts::Patch StartPatch,
        ddc::concepts::discrete_dimension Grid1D,
        ddc::concepts::type_seq InterfaceTypeSeq>
using collect_interfaces_on_dim_t = typename connectivity_details::
        CollectAllInterfacesOnDim<StartPatch, Grid1D, InterfaceTypeSeq>::type;

/// A tool to find the first multi-D index range which contains a specific grid.
template <ddc::concepts::discrete_dimension QueryGrid1D, class IdxRangeTuple>
using find_relevant_idx_range_t = ddc::type_seq_element_t<
        0,
        typename connectivity_details::FindRelevantIdxRangeType<QueryGrid1D, IdxRangeTuple>::type>;

/// True if all the patches are on the same continuous dimensions.
template <ddc::concepts::type_seq PatchSeq>
inline constexpr bool patches_share_dims_v
        = connectivity_details::PatchesShareDims<PatchSeq>::value;

/// A tool to find all the edges defining various interfaces.
template <ddc::concepts::type_seq InterfaceSeq>
using extract_edges_t = typename connectivity_details::ExtractEdges<InterfaceSeq>::type;
