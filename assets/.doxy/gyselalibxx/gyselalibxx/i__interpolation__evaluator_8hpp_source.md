

# File i\_interpolation\_evaluator.hpp

[**File List**](files.md) **>** [**interpolation**](dir_264890e5c091f8c8d7fe1f842870c25e.md) **>** [**i\_interpolation\_evaluator.hpp**](i__interpolation__evaluator_8hpp.md)

[Go to the documentation of this file](i__interpolation__evaluator_8hpp.md)


```C++
// SPDX-License-Identifier: MIT
#pragma once

#include <type_traits>
#include <utility>

#include "ddc_aliases.hpp"

namespace detail {

template <class IdxElem>
struct ToDerivIdx;

template <class... Grids>
struct ToDerivIdx<Idx<Grids...>>
{
    using type = Idx<ddc::Deriv<typename Grids::continuous_dimension_type>...>;
};

} // namespace detail

template <class Evaluator>
struct InterpolationEvaluatorTraits
{
    using data_type = typename Evaluator::data_type;

    using evaluation_idx_range_type = typename Evaluator::evaluation_idx_range_type;

    using coord_type
            = ddc::coordinate_of_t<typename evaluation_idx_range_type::discrete_element_type>;

    using deriv_idx_type = typename detail::ToDerivIdx<
            typename evaluation_idx_range_type::discrete_element_type>::type;

    using coeff_idx_range_type = typename Evaluator::coeff_idx_range_type;

    using basis_idx_range_type = typename Evaluator::basis_idx_range_type;

    static constexpr std::size_t rank()
    {
        return evaluation_idx_range_type::rank();
    }

    template <class BatchedInterpolationIdxRange>
    using batched_evaluation_idx_range_type =
            typename Evaluator::template batched_evaluation_idx_range_type<
                    BatchedInterpolationIdxRange>;

    template <class D>
    using batched_coeff_idx_range_type =
            typename Evaluator::template batched_coeff_idx_range_type<D>;

    template <class IdxRangeType>
    using FieldMemEvaluation = FieldMem<data_type, IdxRangeType, typename Evaluator::memory_space>;

    template <class IdxRangeType>
    using FieldMemCoeff = FieldMem<
            data_type,
            batched_coeff_idx_range_type<IdxRangeType>,
            typename Evaluator::memory_space>;

    template <class IdxRangeType>
    using FieldMemCoordEvaluation
            = FieldMem<coord_type, IdxRangeType, typename Evaluator::memory_space>;
};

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
    using data_type = double;

    using evaluation_idx_range_type = decltype(make_evaluation_idx_range_type(
            std::make_index_sequence<sizeof...(BSplines)>()));

    using coord_type = Coord<typename EvaluationDDim::continuous_dimension_type...>;

    using deriv_idx_type = Idx<ddc::Deriv<typename EvaluationDDim::continuous_dimension_type>...>;

    using coeff_idx_range_type
            = decltype(make_coeff_idx_range_type(std::make_index_sequence<sizeof...(BSplines)>()));

    using basis_idx_range_type = IdxRange<BSplines...>;

    static constexpr std::size_t rank()
    {
        return sizeof...(BSplines);
    }

    template <class BatchedInterpolationIdxRange>
    using batched_evaluation_idx_range_type =
            typename Evaluator::template batched_evaluation_domain_type<
                    BatchedInterpolationIdxRange>;

    template <class BatchedInterpolationIdxRange>
    using batched_coeff_idx_range_type =
            typename Evaluator::template batched_spline_domain_type<BatchedInterpolationIdxRange>;

    template <class IdxRangeType>
    using FieldMemEvaluation = FieldMem<data_type, IdxRangeType, MemorySpace>;

    template <class IdxRangeType>
    using FieldMemCoeff
            = FieldMem<data_type, batched_coeff_idx_range_type<IdxRangeType>, MemorySpace>;

    template <class IdxRangeType>
    using FieldMemCoordEvaluation = FieldMem<coord_type, IdxRangeType, MemorySpace>;
};


namespace concepts {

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
```


