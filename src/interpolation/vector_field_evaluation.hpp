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

/**
 * @brief Evaluate an ND interpolation at a single coordinate on each component of a VectorField.
 *
 * For each dimension @c VectorDim in the vector index set of @c VectorConstFieldType, calls
 * @code
 *   evaluator(coord, ddcHelper::get<VectorDim>(coeffs));
 * @endcode
 * and packs the results into the returned Vector.
 *
 * This is the VectorField counterpart of @c evaluator.operator()(coord, coeffs).
 *
 * @tparam Evaluator             A class satisfying @c concepts::InterpolationEvaluator.
 * @tparam CoordType             The type of the coordinate (a tagged vector).
 * @tparam VectorConstFieldType  A vector field of constant interpolation coefficients.
 *
 * @param[in]  evaluator  The ND interpolation evaluator.
 * @param[in]  coord      The coordinate at which the interpolation is evaluated.
 * @param[in]  coeffs     The interpolation coefficients for each vector component.
 *
 * @return The interpolated value of each vector component at @p coord.
 */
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

/**
 * @brief Evaluate an ND interpolation on each component of a VectorField.
 *
 * For each dimension @c VectorDim in the vector index set of @c VectorFieldType, calls
 * @code
 *   evaluator(ddcHelper::get<VectorDim>(output), ddcHelper::get<VectorDim>(coeffs));
 * @endcode
 *
 * This is the VectorField counterpart of @c evaluator.operator()(eval, coeffs).
 *
 * @tparam Evaluator             A class satisfying @c concepts::InterpolationEvaluator.
 * @tparam VectorFieldType       A vector field in which the evaluations are saved.
 * @tparam VectorConstFieldType  A vector field of constant interpolation coefficients.
 *
 * @param[in]  evaluator  The ND interpolation evaluator.
 * @param[out] output     On output, the interpolated values for each vector component.
 * @param[in]  coeffs     The interpolation coefficients for each vector component.
 */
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

/**
 * @brief Evaluate an ND interpolation at explicit coordinates on each component of a VectorField.
 *
 * For each dimension @c VectorDim in the vector index set of @c VectorFieldType, calls
 * @code
 *   evaluator(ddcHelper::get<VectorDim>(output), coords, ddcHelper::get<VectorDim>(coeffs));
 * @endcode
 *
 * This is the VectorField counterpart of @c evaluator.operator()(eval, coords, coeffs).
 *
 * @tparam Evaluator             A class satisfying @c concepts::InterpolationEvaluator.
 * @tparam VectorFieldType       A vector field in which the evaluations are saved.
 * @tparam CoordFieldType        A field of constant evaluation coordinates.
 * @tparam VectorConstFieldType  A vector field of constant interpolation coefficients.
 *
 * @param[in]  evaluator  The ND interpolation evaluator.
 * @param[out] output     On output, the interpolated values for each vector component.
 * @param[in]  coords     The evaluation coordinates.
 * @param[in]  coeffs     The interpolation coefficients for each vector component.
 */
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

/**
 * @brief Compute first-order partial derivatives of a scalar function as a VectorField.
 *
 * For each dimension @c VectorDim in the vector index set of @c VectorFieldType, evaluates
 * the first derivative of the scalar function defined by @c coeffs in the direction
 * @c VectorDim::Dual, storing the result in the corresponding component of @c output:
 * @code
 *   evaluator.deriv(Idx<ddc::Deriv<typename VectorDim::Dual>>(1),
 *                   ddcHelper::get<VectorDim>(output), coeffs);
 * @endcode
 *
 * This is the VectorField counterpart of @c evaluator.deriv(deriv_order, eval, coeffs),
 * computing partial derivatives in all directions simultaneously.
 *
 * @tparam Evaluator        A class satisfying @c concepts::InterpolationEvaluator.
 * @tparam VectorFieldType  A vector field in which the derivatives are saved. Each
 *                          dimension labelling its components must be covariant and expose
 *                          a @c Dual type identifying the continuous dimension in which the
 *                          derivative is taken.
 * @tparam CoeffFieldType   A field of constant scalar interpolation coefficients.
 *
 * @param[in]  evaluator  The ND interpolation evaluator.
 * @param[out] output     On output, each component holds the first partial derivative
 *                        of the scalar function in the direction @c VectorDim::Dual.
 * @param[in]  coeffs     The scalar interpolation coefficients.
 */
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

/**
 * @brief Compute first-order partial derivatives at explicit coordinates as a VectorField.
 *
 * For each dimension @c VectorDim in the vector index set of @c VectorFieldType, evaluates
 * the first derivative of the scalar function defined by @c coeffs in the direction
 * @c VectorDim::Dual at positions given by @c coords, storing the result in the
 * corresponding component of @c output:
 * @code
 *   evaluator.deriv(Idx<ddc::Deriv<typename VectorDim::Dual>>(1),
 *                   ddcHelper::get<VectorDim>(output), coords, coeffs);
 * @endcode
 *
 * This is the VectorField counterpart of @c evaluator.deriv(deriv_order, eval, coords, coeffs).
 *
 * @tparam Evaluator        A class satisfying @c concepts::InterpolationEvaluator.
 * @tparam VectorFieldType  A vector field in which the derivatives are saved. Each
 *                          dimension labelling its components must be covariant and expose
 *                          a @c Dual type identifying the continuous dimension in which the
 *                          derivative is taken.
 * @tparam CoordFieldType   A field of constant evaluation coordinates.
 * @tparam CoeffFieldType   A field of constant scalar interpolation coefficients.
 *
 * @param[in]  evaluator  The ND interpolation evaluator.
 * @param[out] output     On output, each component holds the first partial derivative
 *                        of the scalar function in the direction @c VectorDim::Dual.
 * @param[in]  coords     The evaluation coordinates.
 * @param[in]  coeffs     The scalar interpolation coefficients.
 */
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
