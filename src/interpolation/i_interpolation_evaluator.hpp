// SPDX-License-Identifier: MIT
#pragma once

#include <type_traits>
#include <utility>

#include "ddc_aliases.hpp"

namespace detail {

/**
 * @brief Convert an index type over grids to the matching index type over derivative dimensions.
 *
 * Given @c Idx<Grid1, Grid2, ...>, produces
 * @c Idx<ddc::Deriv<Grid1::continuous_dimension_type>, ddc::Deriv<Grid2::continuous_dimension_type>, ...>.
 *
 * @tparam IdxElem An @c Idx<Grids...> type.
 */
template <class IdxElem>
struct ToDerivIdx;

template <class... Grids>
struct ToDerivIdx<Idx<Grids...>>
{
    using type = Idx<ddc::Deriv<typename Grids::continuous_dimension_type>...>;
};

} // namespace detail

/**
 * @brief A traits struct for accessing type aliases of an interpolation evaluator.
 *
 * The primary template delegates to the evaluator's own type aliases. It handles
 * the common case where an evaluator already uses the convention names (e.g.
 * LagrangeEvaluator exposes @c evaluation_idx_range_type and
 * @c batched_coeff_idx_range_type directly).
 *
 * Specialise this struct to adapt external evaluators whose alias names differ
 * (e.g. ddc::SplineEvaluatorND).
 *
 * Defines:
 *   Type aliases:
 *   - data_type
 *   - evaluation_idx_range_type
 *   - coord_type
 *   - coeff_idx_range_type
 *   - basis_idx_range_type
 *   - deriv_idx_type
 *   Static functions
 *   - rank()
 *   Type calculators
 *   - batched_evaluation_idx_range_type
 *   - batched_coeff_idx_range_type
 *   - FieldMemEvaluation<IdxRangeType>
 *   - FieldMemCoeff<IdxRangeType>
 *   - FieldMemCoordEvaluation<IdxRangeType>
 *
 * The field type calculators give the types of the fields passed to the evaluator
 * (e.g. Field for an evaluator on a single index range, MultipatchField for an evaluator
 * acting on several patches). Their template parameter IdxRangeType is the (possibly
 * batched) index range on which the evaluation is carried out.
 *
 * @tparam Evaluator The interpolation evaluator type.
 */
template <class Evaluator>
struct InterpolationEvaluatorTraits
{
    /// @brief The data type that the data is saved on.
    using data_type = typename Evaluator::data_type;

    /// @brief The ND index range for the evaluation mesh.
    using evaluation_idx_range_type = typename Evaluator::evaluation_idx_range_type;

    /// @brief The ND coordinate type corresponding to the evaluation mesh.
    using coord_type
            = ddc::coordinate_of_t<typename evaluation_idx_range_type::discrete_element_type>;

    /// @brief The type of the index describing the order of the derivatives in each dimension.
    using deriv_idx_type = typename detail::ToDerivIdx<
            typename evaluation_idx_range_type::discrete_element_type>::type;

    /// @brief The type of the ND index range on which the interpolation coefficients are defined.
    using coeff_idx_range_type = typename Evaluator::coeff_idx_range_type;

    /// @brief The type of the ND index range of the basis (e.g. B-splines, Lagrange basis)
    /// used to define the interpolation.
    using basis_idx_range_type = typename Evaluator::basis_idx_range_type;

    /// @brief The number of interpolation dimensions.
    static constexpr std::size_t rank()
    {
        return evaluation_idx_range_type::rank();
    }

    /// @brief Batched index range for the evaluation
    template <class BatchedInterpolationIdxRange>
    using batched_evaluation_idx_range_type =
            typename Evaluator::template batched_evaluation_idx_range_type<
                    BatchedInterpolationIdxRange>;

    /// @brief Batched domain with the evaluation grid replaced by the coefficient grid(s).
    template <class D>
    using batched_coeff_idx_range_type =
            typename Evaluator::template batched_coeff_idx_range_type<D>;

    /// @brief The type of the field where the evaluated values are saved.
    template <class IdxRangeType>
    using FieldMemEvaluation = FieldMem<data_type, IdxRangeType, typename Evaluator::memory_space>;

    /// @brief The type of the field containing the interpolation coefficients.
    template <class IdxRangeType>
    using FieldMemCoeff = FieldMem<
            data_type,
            batched_coeff_idx_range_type<IdxRangeType>,
            typename Evaluator::memory_space>;

    /// @brief The type of the field containing the coordinates where the interpolation is evaluated.
    template <class IdxRangeType>
    using FieldMemCoordEvaluation
            = FieldMem<coord_type, IdxRangeType, typename Evaluator::memory_space>;
};

/**
 * @brief Specialisation of InterpolationEvaluatorTraits for ddc::SplineEvaluatorND.
 *
 * ddc::SplineEvaluatorND uses different alias names from the InterpolationEvaluator
 * convention. This specialisation provides the mapping so that ddc::SplineEvaluatorND
 * can be used directly as an InterpolationEvaluator.
 *
 * Mapping:
 *   evaluation_domain_type<0, ...>     -> evaluation_idx_range_type
 *   spline_domain_type<0, ...>         -> coeff_idx_range_type
 *   batched_spline_domain_type<D>      -> batched_coeff_idx_range_type<D>
 */
template <
        class ExecSpace,
        class MemorySpace,
        class... BSplines,
        class... EvaluationDDim,
        class... ExtrapolationRule>
struct InterpolationEvaluatorTraits<ddc::SplineEvaluatorND<
        ExecSpace,
        MemorySpace,
        ddc::TypeSeq<BSplines...>,
        ddc::TypeSeq<EvaluationDDim...>,
        ddc::TypeSeq<ExtrapolationRule...>>>
{
private:
    using Evaluator = ddc::SplineEvaluatorND<
            ExecSpace,
            MemorySpace,
            ddc::TypeSeq<BSplines...>,
            ddc::TypeSeq<EvaluationDDim...>,
            ddc::TypeSeq<ExtrapolationRule...>>;

    template <std::size_t... Is>
    static auto make_evaluation_idx_range_type(std::index_sequence<Is...>) ->
            typename Evaluator::template evaluation_domain_type<Is...>;

    template <std::size_t... Is>
    static auto make_coeff_idx_range_type(std::index_sequence<Is...>) ->
            typename Evaluator::template spline_domain_type<Is...>;

public:
    /// @brief The data type that the data is saved on.
    using data_type = double;

    /// @brief The ND index range for the evaluation mesh.
    using evaluation_idx_range_type = decltype(make_evaluation_idx_range_type(
            std::make_index_sequence<sizeof...(BSplines)>()));

    /// @brief The ND coordinate type corresponding to the evaluation mesh.
    using coord_type = Coord<typename EvaluationDDim::continuous_dimension_type...>;

    /// @brief The type of the index describing the order of the derivatives in each dimension.
    using deriv_idx_type = Idx<ddc::Deriv<typename EvaluationDDim::continuous_dimension_type>...>;

    /// @brief The type of the ND index range on which the interpolation coefficients are defined.
    using coeff_idx_range_type
            = decltype(make_coeff_idx_range_type(std::make_index_sequence<sizeof...(BSplines)>()));

    /// @brief The type of the ND index range of the B-splines used to define the interpolation.
    using basis_idx_range_type = IdxRange<BSplines...>;

    /// @brief The number of interpolation dimensions.
    static constexpr std::size_t rank()
    {
        return sizeof...(BSplines);
    }

    /// @brief Batched index range for the evaluation
    template <class BatchedInterpolationIdxRange>
    using batched_evaluation_idx_range_type =
            typename Evaluator::template batched_evaluation_domain_type<
                    BatchedInterpolationIdxRange>;

    /// @brief Batched domain with the evaluation grid replaced by BSplines.
    template <class BatchedInterpolationIdxRange>
    using batched_coeff_idx_range_type =
            typename Evaluator::template batched_spline_domain_type<BatchedInterpolationIdxRange>;

    /// @brief The type of the field where the evaluated values are saved.
    template <class IdxRangeType>
    using FieldMemEvaluation = FieldMem<data_type, IdxRangeType, MemorySpace>;

    /// @brief The type of the field containing the spline coefficients.
    template <class IdxRangeType>
    using FieldMemCoeff
            = FieldMem<data_type, batched_coeff_idx_range_type<IdxRangeType>, MemorySpace>;

    /// @brief The type of the field containing the coordinates where the splines are evaluated.
    template <class IdxRangeType>
    using FieldMemCoordEvaluation = FieldMem<coord_type, IdxRangeType, MemorySpace>;
};


namespace concepts {

/**
 * @brief A concept describing an ND interpolation evaluator.
 *
 * An interpolation evaluator is a callable that takes a field of interpolation
 * coefficients (on a basis domain) and produces function values on an evaluation
 * mesh, optionally at user-supplied coordinates. The evaluator may operate over
 * one or more interpolation dimensions simultaneously (N ≥ 1).
 *
 * Type information is accessed through InterpolationEvaluatorTraits<Evaluator>, which
 * has a primary template delegating to the evaluator's own aliases and can be
 * specialised for external evaluators (e.g. ddc::SplineEvaluatorND).
 *
 * The template alias and method requirements are verified using evaluation_idx_range_type
 * as a representative domain. The types of the fields passed to the evaluator are found using
 * the field type calculators of the traits (FieldMemEvaluation, FieldMemCoeff and
 * FieldMemCoordEvaluation).
 */
template <class Evaluator>
concept InterpolationEvaluator = requires
{
    typename Evaluator::exec_space;
    typename Evaluator::memory_space;
    typename InterpolationEvaluatorTraits<Evaluator>::data_type;
    typename InterpolationEvaluatorTraits<Evaluator>::evaluation_idx_range_type;
    typename InterpolationEvaluatorTraits<Evaluator>::coord_type;
    typename InterpolationEvaluatorTraits<Evaluator>::deriv_idx_type;
    typename InterpolationEvaluatorTraits<Evaluator>::coeff_idx_range_type;
    typename InterpolationEvaluatorTraits<Evaluator>::basis_idx_range_type;
}
&&requires()
{
    {
        InterpolationEvaluatorTraits<Evaluator>::rank()
        } -> std::same_as<std::size_t>;
}
&&requires(
        Evaluator const& e,
        typename InterpolationEvaluatorTraits<Evaluator>::template FieldMemEvaluation<
                typename InterpolationEvaluatorTraits<Evaluator>::evaluation_idx_range_type>::
                span_type eval,
        typename InterpolationEvaluatorTraits<Evaluator>::template FieldMemCoeff<
                typename InterpolationEvaluatorTraits<Evaluator>::evaluation_idx_range_type>::
                view_type coeffs,
        typename InterpolationEvaluatorTraits<Evaluator>::template FieldMemCoordEvaluation<
                typename InterpolationEvaluatorTraits<Evaluator>::evaluation_idx_range_type>::
                view_type coords,
        typename InterpolationEvaluatorTraits<Evaluator>::deriv_idx_type deriv_order)
{
    {e(eval, coeffs)};
    {e(eval, coords, coeffs)};
    {e.deriv(deriv_order, eval, coeffs)};
    {e.deriv(deriv_order, eval, coords, coeffs)};
}
&&requires(
        Evaluator const& e,
        typename InterpolationEvaluatorTraits<Evaluator>::template FieldMemCoeff<
                typename InterpolationEvaluatorTraits<Evaluator>::evaluation_idx_range_type>::
                view_type coeffs,
        typename InterpolationEvaluatorTraits<Evaluator>::coord_type coord,
        typename InterpolationEvaluatorTraits<Evaluator>::deriv_idx_type deriv_order)
{
    {
        e(coord, coeffs)
        } -> std::same_as<typename InterpolationEvaluatorTraits<Evaluator>::data_type>;
    {
        e.deriv(deriv_order, coord, coeffs)
        } -> std::same_as<typename InterpolationEvaluatorTraits<Evaluator>::data_type>;
};

} // namespace concepts
