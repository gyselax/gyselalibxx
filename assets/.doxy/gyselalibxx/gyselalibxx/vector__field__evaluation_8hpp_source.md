

# File vector\_field\_evaluation.hpp

[**File List**](files.md) **>** [**interpolation**](dir_264890e5c091f8c8d7fe1f842870c25e.md) **>** [**vector\_field\_evaluation.hpp**](vector__field__evaluation_8hpp.md)

[Go to the documentation of this file](vector__field__evaluation_8hpp.md)


```C++
// SPDX-License-Identifier: MIT
#pragma once

#include "i_interpolation_evaluator.hpp"
#include "vector_field.hpp"

namespace ndEval {

namespace details {

template <class VectorConstFieldType, concepts::InterpolationEvaluator Evaluator>
bool constexpr is_vector_coeffs = std::is_same_v<
        vectorised_t<
                typename InterpolationEvaluatorTraits<Evaluator>::template FieldMemCoeff<
                        typename VectorConstFieldType::discrete_domain_type>::view_type,
                vector_index_set_t<VectorConstFieldType>>,
        VectorConstFieldType>;

template <class VectorFieldType, concepts::InterpolationEvaluator Evaluator>
bool constexpr is_vector_eval = std::is_same_v<
        vectorised_t<
                typename InterpolationEvaluatorTraits<Evaluator>::template FieldMemEvaluation<
                        typename VectorFieldType::discrete_domain_type>::span_type,
                vector_index_set_t<VectorFieldType>>,
        VectorFieldType>;

template <class VectorConstFieldType, concepts::InterpolationEvaluator Evaluator>
bool constexpr is_vector_coords = std::is_same_v<
        vectorised_t<
                typename InterpolationEvaluatorTraits<Evaluator>::template FieldMemCoords<
                        typename VectorConstFieldType::discrete_domain_type>::view_type,
                vector_index_set_t<VectorConstFieldType>>,
        VectorConstFieldType>;

} // namespace details

template <concepts::InterpolationEvaluator Evaluator, class CoordType, class VectorConstFieldType>
KOKKOS_FUNCTION Tensor<
        typename InterpolationEvaluatorTraits<Evaluator>::data_type,
        vector_index_set_t<VectorConstFieldType>>
evaluate(Evaluator const& evaluator, CoordType const& coord, VectorConstFieldType coeffs) requires(
        ddc::detail::is_tagged_vector_v<CoordType>&& is_vector_field_v<VectorConstFieldType>)
{
    using DataType = typename InterpolationEvaluatorTraits<Evaluator>::data_type;
    using NDDims = vector_index_set_t<VectorConstFieldType>;

    static_assert(details::is_vector_coeffs<VectorConstFieldType, Evaluator>);

    return [&]<class... VectorDims>(ddc::TypeSeq<VectorDims...>) {
        return Vector<DataType, VectorDims...>(
                evaluator(coord, ddcHelper::get<VectorDims>(coeffs))...);
    }(NDDims {});
}

template <
        concepts::InterpolationEvaluator Evaluator,
        class VectorFieldType,
        class VectorConstFieldType>
void evaluate(
        Evaluator const& evaluator,
        VectorFieldType output,
        VectorConstFieldType coeffs) requires(is_vector_field_v<VectorFieldType>&&
                                                      is_vector_field_v<VectorConstFieldType>)
{
    using NDDims = vector_index_set_t<VectorFieldType>;

    static_assert(std::is_same_v<NDDims, vector_index_set_t<VectorConstFieldType>>);
    static_assert(details::is_vector_eval<VectorFieldType, Evaluator>);
    static_assert(details::is_vector_coeffs<VectorConstFieldType, Evaluator>);

    [&]<class... VectorDims>(ddc::TypeSeq<VectorDims...>) {
        (evaluator(ddcHelper::get<VectorDims>(output), ddcHelper::get<VectorDims>(coeffs)), ...);
    }(NDDims {});
}

template <
        concepts::InterpolationEvaluator Evaluator,
        class VectorFieldType,
        class CoordFieldType,
        class VectorConstFieldType>
void evaluate(
        Evaluator const& evaluator,
        VectorFieldType output,
        CoordFieldType coords,
        VectorConstFieldType coeffs) requires(is_vector_field_v<VectorFieldType>&&
                                                      is_vector_field_v<VectorConstFieldType>)
{
    using NDDims = vector_index_set_t<VectorFieldType>;

    static_assert(std::is_same_v<NDDims, vector_index_set_t<VectorConstFieldType>>);
    static_assert(details::is_vector_eval<VectorFieldType, Evaluator>);
    static_assert(details::is_vector_coeffs<VectorConstFieldType, Evaluator>);

    [&]<class... VectorDims>(ddc::TypeSeq<VectorDims...>) {
        (evaluator(ddcHelper::get<VectorDims>(output), coords, ddcHelper::get<VectorDims>(coeffs)),
         ...);
    }(NDDims {});
}

template <concepts::InterpolationEvaluator Evaluator, class VectorFieldType, class CoeffFieldType>
void deriv(Evaluator const& evaluator, VectorFieldType output, CoeffFieldType coeffs) requires(
        is_vector_field_v<VectorFieldType>)
{
    static_assert(details::is_vector_eval<VectorFieldType, Evaluator>);
    [&]<class... VectorDims>(ddc::TypeSeq<VectorDims...>) {
        static_assert((VectorDims::IS_COVARIANT && ...));
        (evaluator
                 .deriv(Idx<ddc::Deriv<typename VectorDims::Dual>>(1),
                        ddcHelper::get<VectorDims>(output),
                        coeffs),
         ...);
    }(vector_index_set_t<VectorFieldType>());
}

template <
        concepts::InterpolationEvaluator Evaluator,
        class VectorFieldType,
        class CoordFieldType,
        class CoeffFieldType>
void deriv(
        Evaluator const& evaluator,
        VectorFieldType output,
        CoordFieldType coords,
        CoeffFieldType coeffs) requires(is_vector_field_v<VectorFieldType>)
{
    static_assert(details::is_vector_eval<VectorFieldType, Evaluator>);
    [&]<class... VectorDims>(ddc::TypeSeq<VectorDims...>) {
        static_assert((VectorDims::IS_COVARIANT && ...));
        (evaluator
                 .deriv(Idx<ddc::Deriv<typename VectorDims::Dual>>(1),
                        ddcHelper::get<VectorDims>(output),
                        coords,
                        coeffs),
         ...);
    }(vector_index_set_t<VectorFieldType>());
}

} // namespace ndEval
```


