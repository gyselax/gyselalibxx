// SPDX-License-Identifier: MIT

#pragma once
#include <cassert>
#include <tuple>
#include <utility>

#include <ddc/ddc.hpp>
#include <ddc/kernels/splines.hpp>

#include "ddc_aliases.hpp"
#include "i_interpolation_builder.hpp"
#include "interfaces_derivative_calculator.hpp"
#include "interfaces_exact_derivative_calculator.hpp"
#include "interpolation_builder_2d_collection.hpp"
#include "multipatch_type.hpp"
#include "type_seq_tools.hpp"
#include "types.hpp"


enum class DerivApproxType { APPROXIMATION, EXACT };


/**
 * @brief Tag to indicate to compute a perpendicular derivative with 
 * a derivative calculator.
 */
template <
        class Grid1D,
        ddc::SplineBuilderClosure SBC_bound_min = ddc::SplineBuilderClosure::GREVILLE,
        ddc::SplineBuilderClosure SBC_bound_max = ddc::SplineBuilderClosure::GREVILLE>
struct DerivPerp
{
    /// @brief Grid 1D given to the class indicating the direction of the mesh line along which the derivatives are computed.
    using grid_direction = Grid1D;
    /// @brief Index of the perpendicular derivative.
    template <class Calculator>
    using idx_deriv = typename Calculator::idx_deriv_perp;

    /// @brief Closure condition for the bound min on the first patch of the mesh line along Grid1D.
    static constexpr ddc::SplineBuilderClosure closure_bound_min = SBC_bound_min;
    /// @brief Closure condition for the bound max on the last patch of the mesh line along Grid1D.
    static constexpr ddc::SplineBuilderClosure closure_bound_max = SBC_bound_max;
};

/**
 * @brief Tag to indicate to compute a cross-derivative with 
 * a derivative calculator.
 */
template <
        class Grid1D,
        ddc::SplineBuilderClosure SBC_bound_min = ddc::SplineBuilderClosure::GREVILLE,
        ddc::SplineBuilderClosure SBC_bound_max = ddc::SplineBuilderClosure::GREVILLE>
struct CrossDeriv
{
    /// @brief Grid 1D given to the class indicating the direction of the mesh line along which the derivatives are computed.
    using grid_direction = Grid1D;
    /// @brief Index of the cross-derivative.
    template <class Calculator>
    using idx_deriv = typename Calculator::idx_cross_deriv;

    /// @brief Closure condition for the bound min on the first patch of the mesh line along Grid1D.
    static constexpr ddc::SplineBuilderClosure closure_bound_min = SBC_bound_min;
    /// @brief Closure condition for the bound max on the last patch of the mesh line along Grid1D.
    static constexpr ddc::SplineBuilderClosure closure_bound_max = SBC_bound_max;
};


namespace multipatch_spline_builder_details {
template <
        DerivApproxType DerivApprox,
        class Connectivity,
        ddc::concepts::type_seq DirectionDerivSeq>
struct ToDerivativeCalculatorSeq;

/**
 * @brief Struct to convert a sequence of DirectionDerivs into the associated sequence of derivative
 * interface calculator according to the chosen approximation. 
 * @tparam DerivApproxType DerivApproxType::APPROXIMATION or DerivApproxType::EXACT.
 * @tparam Connectivity Connectivity type needed for the derivative calculators.
 * @tparam DirectionDerivs DerivPerp or CrossDeriv.
 */
template <DerivApproxType DerivApprox, class Connectivity, class... DirectionDerivs>
struct ToDerivativeCalculatorSeq<DerivApprox, Connectivity, ddc::TypeSeq<DirectionDerivs...>>
{
    /// @brief Derivative calculator type associated to the given DirectionDeriv.
    template <class DirectionDeriv>
    using DerivativeCalculator = std::conditional_t<
            (DerivApprox == DerivApproxType::APPROXIMATION),
            InterfacesDerivativeCalculator<Connectivity, typename DirectionDeriv::grid_direction>,
            InterfacesExactDerivativeCalculator<
                    Connectivity,
                    typename DirectionDeriv::grid_direction,
                    DirectionDeriv::closure_bound_min,
                    DirectionDeriv::closure_bound_max>>;

    /// @brief TypeSeq of derivative calculator (no duplication).
    using type = type_seq_unique_t<ddc::TypeSeq<DerivativeCalculator<DirectionDerivs>...>>;
};

/**
 * @brief Convert a sequence of DirectionDerivs into the associated sequence of derivative
 * interface calculator according to the chosen approximation. 
 * @tparam DerivApproxType DerivApproxType::APPROXIMATION or DerivApproxType::EXACT.
 * @tparam Connectivity Connectivity type needed for the derivative calculators.
 * @tparam DirectionDerivs DerivPerp or CrossDeriv.
 */
template <DerivApproxType DerivApprox, class Connectivity, class DirectionDerivSeq>
using derivative_calculator_seq_t =
        typename ToDerivativeCalculatorSeq<DerivApprox, Connectivity, DirectionDerivSeq>::type;

} // namespace multipatch_spline_builder_details



/**
 * @brief A class to set all the needed interface derivatives and 
 * to call all the builders of all the patches once.
 * 
 * @warning The interface derivative calculators were developed for b-spline interpolation, 
 * any test was conducted on other interpolation type. 
 *
 * @tparam Connectivity A MultipatchConnectivity object describing the interfaces between patches.
 * @tparam DerivList A TypeSeq that stores the sorted DerivPerp and/or CrossDeriv.
 *                   Their order acts as an indication on the algorithm to follow to compute all the derivatives. 
 * @tparam DerivativeCalculatorSeq  A TypeSeq of DerivativeCalculator derivative calculators (non sorted).
 * @tparam PatchesSeq A TypeSeq of patches.
 */
template <
        template <class P>
        typename LocalBuilder,
        class Connectivity,
        ddc::concepts::type_seq DerivList = ddc::TypeSeq<>,
        DerivApproxType DerivApprox = DerivApproxType::APPROXIMATION,
        ddc::concepts::type_seq DerivativeCalculatorSeq = multipatch_spline_builder_details::
                derivative_calculator_seq_t<DerivApprox, Connectivity, DerivList>,
        ddc::concepts::type_seq PatchesSeq = typename Connectivity::all_patches>
class MultipatchSplineBuilder2D;

/**
 * @brief A class to set all the needed interface derivatives and 
 * to call all the builders of all the patches once.
 *
 * @tparam Connectivity A MultipatchConnectivity object describing the interfaces between patches.
 * @tparam DirectionDerivs Sorted DerivPerp and/or CrossDeriv.
 *                      Their order acts as an indication on the algorithm to follow to compute all the derivatives. 
 * @tparam DerivativeCalculators  Derivative calculators (non sorted).
 * @tparam PatchesSeq Tags for patches.
 */
template <
        template <class P>
        typename LocalBuilder,
        class Connectivity,
        class... DirectionDerivs,
        DerivApproxType DerivApprox,
        class... DerivativeCalculators,
        class... Patches>
class MultipatchSplineBuilder2D<
        LocalBuilder,
        Connectivity,
        ddc::TypeSeq<DirectionDerivs...>,
        DerivApprox,
        ddc::TypeSeq<DerivativeCalculators...>,
        ddc::TypeSeq<Patches...>>
{
    static_assert(
            sizeof...(DerivativeCalculators) <= sizeof...(DirectionDerivs),
            "Please provide enough indices for the derivative calculators.");

    static_assert(
            ((is_deriv_calculator_v<DerivativeCalculators>)&&...),
            "Please provide derivative calculators.");

    template <class Grid1D>
    static constexpr std::size_t number_of_calculators_on
            = (std::size_t(0) + ...
               + std::is_same_v<Grid1D, typename DerivativeCalculators::grid_direction>);
    static_assert(
            ((number_of_calculators_on<typename DerivativeCalculators::grid_direction> == 1)
             && ...),
            "Two derivative calculators share the same grid_direction.");

    using grid_calculator_seq = ddc::TypeSeq<typename DerivativeCalculators::grid_direction...>;

    static_assert(
            (ddc::type_seq_contains_v<
                     ddc::TypeSeq<typename DirectionDerivs::grid_direction>,
                     grid_calculator_seq> && ...),
            "No derivative calculator found for one of the DirectionDeriv grid_direction.");

public:
    /// @brief Non ordered sequence of patches.
    using PatchOrdering = ddc::TypeSeq<Patches...>;

private:
    using SplineBuilderCollection = InterpolationBuilder2DCollection<
            PatchOrdering,
            ddc::TypeSeq<LocalBuilder<Patches>...>>;

    using DerivativeCalculatorCollection = std::tuple<DerivativeCalculators&...>;

public:
    /// @brief Execution space.
    using exec_space = typename SplineBuilderCollection::exec_space;

    /// @brief Memory space.
    using memory_space = typename SplineBuilderCollection::memory_space;

    /// @brief The data type that the data is saved on.
    using data_type = typename SplineBuilderCollection::data_type;


private:
    /// A structure to get the index range of the function values stored in a field.
    template <class FieldType>
    struct IdxRangeOfValues
    {
        using type = typename FieldType::discrete_domain_type;
    };

    /// Specialisation of IdxRangeOfValues for a field with derivatives.
    template <class FieldType>
    requires(is_deriv_field_v<FieldType>) struct IdxRangeOfValues<FieldType>
    {
        using type = typename FieldType::physical_idx_range_type;
    };

    /// A type alias to get the batched interpolation coefficients on a specific patch.
    template <class Patch, class ValuesType>
    using CoeffsOnPatch
            = Field<data_type,
                    typename InterpolationBuilderTraits<LocalBuilder<Patch>>::
                            template batched_basis_idx_range_type<
                                    typename IdxRangeOfValues<ValuesType>::type>,
                    memory_space>;

    /// The type of the batched interpolation coefficients.
    template <class MultipatchValues>
    using MultipatchCoeffs = detail::MultipatchField<
            PatchOrdering,
            ddc::TypeSeq<CoeffsOnPatch<
                    Patches,
                    typename MultipatchValues::template TypeOnPatch<Patches>>...>>;

    template <class P>
    using DerivFieldOnPatch = DerivField<
            data_type,
            IdxRange<
                    ddc::Deriv<typename P::Dim1>,
                    typename P::Grid1,
                    ddc::Deriv<typename P::Dim2>,
                    typename P::Grid2>,
            memory_space>;

    using MultipatchDerivField = MultipatchFieldOf<DerivFieldOnPatch, Patches...>;

    using MultipatchIdxRangeBS = typename SplineBuilderCollection::coeff_idx_range_type;

    template <class Patch, class BatchedIdxRange>
    using batched_spline_domain_type_on_patch
            = ddc::detail::convert_type_seq_to_discrete_domain_t<ddc::type_seq_replace_t<
                    ddc::to_type_seq_t<BatchedIdxRange>,
                    ddc::TypeSeq<typename Patch::Grid1, typename Patch::Grid2>,
                    ddc::TypeSeq<typename Patch::BSplines1, typename Patch::BSplines2>>>;

    template <class MultipatchIdxRangeBatched>
    using MultipatchIdxRangeBatchedBS = detail::MultipatchType<
            typename MultipatchIdxRangeBatched::PatchOrdering,
            ddc::TypeSeq<batched_spline_domain_type_on_patch<
                    Patches,
                    typename MultipatchIdxRangeBatched::template TypeOnPatch<Patches>>...>>;

public:
    /// @brief The ND index range for the interpolation mesh.
    using interpolation_idx_range_type =
            typename SplineBuilderCollection::interpolation_idx_range_type;

    /// @brief The index range for the interpolation coefficients.
    using coeff_idx_range_type = typename SplineBuilderCollection::coeff_idx_range_type;

    /// @brief The number of interpolation dimensions.
    static constexpr std::size_t rank()
    {
        return SplineBuilderCollection::rank;
    }

    /// @brief Multi-patch batched domain with the interpolation grids replaced by the basis grids.
    template <class MultipatchIdxRangeBatched>
    using batched_basis_idx_range_type =
            typename SplineBuilderCollection::template batched_basis_idx_range_type<
                    MultipatchIdxRangeBatched>;

    /// @brief Multi-patch batched domain with the interpolation grids replaced by deriv types.
    template <class MultipatchIdxRangeBatched>
    using batched_derivs_idx_range_type =
            typename SplineBuilderCollection::template batched_derivs_idx_range_type<
                    MultipatchIdxRangeBatched>;

private:
    /// @brief Sorted list of DerivPerp and/or CrossDeriv.
    using direction_deriv_list = ddc::TypeSeq<DirectionDerivs...>;

    /// @brief Type sequence of DerivPerp and/or CrossDeriv.
    using direction_deriv_seq = ddc::TypeSeq<DirectionDerivs...>;

    /// @brief Number of steps in the algorithm (i.e. of given derivative indices).
    static constexpr std::size_t size = sizeof...(DirectionDerivs);

    /// @brief Type sequence of derivative calculators.
    using derivative_calculator_seq = ddc::TypeSeq<DerivativeCalculators...>;

    /// @brief 1D grid indicating the direction to follow at the step IOpth.
    template <std::size_t IOp>
    using grid_direction =
            typename ddc::type_seq_element_t<IOp, direction_deriv_seq>::grid_direction;

    /// @brief Derivative calculator to use at the step IOpth.
    template <std::size_t IOp>
    using derivative_calculator_type = ddc::type_seq_element_t<
            ddc::type_seq_rank_v<grid_direction<IOp>, grid_calculator_seq>,
            derivative_calculator_seq>;

    /// @brief Derivative index to apply at the step IOpth.
    template <std::size_t IOp>
    using index_type =
            typename ddc::type_seq_element_t<IOp, direction_deriv_seq>::template idx_deriv<
                    derivative_calculator_type<IOp>>;

private:
    SplineBuilderCollection const m_builders_collection;

    DerivativeCalculatorCollection m_deriv_calculator_collection;

public:
    /**
     * @brief Instantiate a MultipatchSplineBuilder2D.
     * 
     * @param builders_collection A InterpolationBuilder2DCollection type that collects the spline builders.
     * @param deriv_calculators DerivativeCalculatorCommon types that compute the interface derivatives 
     *      in a given direction.
     */
    MultipatchSplineBuilder2D(
            SplineBuilderCollection const& builders_collection,
            DerivativeCalculators&... deriv_calculators)
        : m_builders_collection(builders_collection)
        , m_deriv_calculator_collection(deriv_calculators...)
    {
    }

    /**
     * @brief Instantiate a MultipatchSplineBuilder2D.
     * 
     * @param builders Builder types that will be stored in an InterpolationBuilder2DCollection. 
     * @param deriv_calculators DerivativeCalculatorCommon types that compute the interface derivatives 
     *      in a given direction.
     */
    MultipatchSplineBuilder2D(
            LocalBuilder<Patches> const&... builders,
            DerivativeCalculators&... deriv_calculators)
        : m_builders_collection(builders...)
        , m_deriv_calculator_collection(deriv_calculators...) {};

    /**
     * @brief Get the spline coefficients of the given function. 
     * The interface derivatives in the given DerivFields are computed using the derivative calculators
     * of the class and the builders are called to build the splines. 
     * @param[out] splines A MultipatchField of splines on each patch.
     * @param[in, out] functions_and_derivs A MultipatchField of DerivFields on each patch.
     *      The interface derivatives are modified. 
     */
    template <class MultipatchValueField>
    void operator()(
            MultipatchCoeffs<MultipatchValueField> splines,
            MultipatchValueField functions_and_derivs)
    {
        set_all_interface_derivatives(std::make_index_sequence<size> {}, functions_and_derivs);
        m_builders_collection(splines, get_const_field(functions_and_derivs));
    }

    /**
     * @brief Get a MultipatchType collecting the index ranges typed on the B-splines dimensions
     * of the patches. 
     * These index ranges are adapted to allocate splines on the multi-patch domain. 
     * @return a MultipatchType collecting the index ranges typed on the B-splines dimensions
     * of the patches. 
     */
    MultipatchIdxRangeBS const spline_idx_ranges() const
    {
        return m_builders_collection.spline_idx_ranges();
    }

    /**
     * @brief Get a MultipatchType collecting the index ranges typed on the whole B-splines dimensions.
     * These index ranges are adapted to allocate splines on the multi-patch domain. 
     * @param[in] idx_ranges MultipatchType collecting the index ranges on the grids of the patches. 
     * @return a MultipatchType collecting the index ranges typed on the whole B-splines dimensions.
     */
    template <class MultipatchIdxRangeBatched>
    MultipatchIdxRangeBatchedBS<MultipatchIdxRangeBatched> const batched_basis_idx_ranges(
            MultipatchIdxRangeBatched idx_ranges) const
    {
        return m_builders_collection.batched_basis_idx_ranges(idx_ranges);
    }

private:
    /// Loop over all the algorithm steps to set the derivatives.
    template <
            std::size_t... IOp,
            class MultipatchValueField,
            std::enable_if_t<
                    std::is_same_v<MultipatchValueField, MultipatchDerivField>,
                    bool> = true>
    void set_all_interface_derivatives(
            std::integer_sequence<std::size_t, IOp...>,
            MultipatchValueField functions_and_derivs)
    {
        (set_interface_derivatives<IOp>(functions_and_derivs), ...);
    }

    /// Case where there are not derivatives in the fields.
    template <
            std::size_t... IOp,
            class MultipatchValueField,
            std::enable_if_t<
                    !std::is_same_v<MultipatchValueField, MultipatchDerivField>,
                    bool> = true>
    static void set_all_interface_derivatives(
            std::integer_sequence<std::size_t, IOp...>,
            MultipatchValueField functions_and_derivs)
    {
    }

    /**
     * @brief Apply the correct derivative calculator 
     * to set the correct derivatives of the given MultipatchDerivField
     * at the step IOpth of the algorithm. 
     */
    template <std::size_t IOp>
    void set_interface_derivatives(MultipatchDerivField functions_and_derivs)
    {
        get<IOp>()(get_index<IOp>(), functions_and_derivs);
    }

    /**
     * @brief Get the derivative index at the step IOpth of the algorithm. 
     */
    template <std::size_t IOp>
    static index_type<IOp> get_index()
    {
        static_assert((IOp < size), "Index outside of the range.");
        return order_one<index_type<IOp>>::value;
    }

    /**
     * @brief Get a reference to the derivative calculator needed
     * at the step IOpth of the algorithm. 
     */
    template <std::size_t IOp>
    derivative_calculator_type<IOp>& get()
    {
        static_assert((IOp < size), "Index outside of the range.");
        return std::get<derivative_calculator_type<IOp>&>(m_deriv_calculator_collection);
    }

    template <class IdxDeriv>
    struct order_one;

    template <class... DerivDims>
    struct order_one<Idx<DerivDims...>>
    {
        static constexpr Idx<DerivDims...> value = Idx<DerivDims...>(Idx<DerivDims>(1)...);
    };
};
