// SPDX-License-Identifier: MIT
#pragma once

#include <ddc/ddc.hpp>

#include "ddc_aliases.hpp"
#include "for_each_patch.hpp"
#include "i_interpolation_evaluator.hpp"
#include "math_tools.hpp"
#include "multipatch_field.hpp"
#include "tensor.hpp"
#include "tensor_common.hpp"
#include "vector_field.hpp"
#include "vector_field_evaluation.hpp"

namespace details {

template <
        class RowDim,
        class DataType,
        class... RDim,
        class... ADim,
        class Mapping,
        class CoordJacobian>
KOKKOS_INLINE_FUNCTION void fill_jacobian_matrix_row(
        Tensor<DataType, VectorIndexSet<RDim...>, VectorIndexSet<ADim...>>& jacobian_matrix,
        Mapping const& mapping,
        CoordJacobian const& coord)
{
    ((ddcHelper::get<RowDim, ADim>(jacobian_matrix)
      = mapping.template jacobian_component<RowDim, ADim>(coord)),
     ...);
}

template <class DataType, class... RDim, class... ADim, class Mapping, class CoordJacobian>
KOKKOS_INLINE_FUNCTION void fill_jacobian_matrix(
        Tensor<DataType, VectorIndexSet<RDim...>, VectorIndexSet<ADim...>>& jacobian_matrix,
        Mapping const& mapping,
        CoordJacobian const& coord)
{
    ((fill_jacobian_matrix_row<RDim>(jacobian_matrix, mapping, coord)), ...);
}

} // namespace details

/**
 * @brief A mapping whose values are only known at the mesh points of a grid, evaluated
 * elsewhere using an interpolating function.
 *
 * A discrete mapping is a mapping whose values are known only at the mesh points of the grid.
 * To interpolate the mapping, we use an interpolation on a basis. The DiscreteMapping is
 * initialised from the coefficients in front of the basis functions which arise when we
 * approximate the functions @f$ E(S) @f$ (with @f$ E @f$ the coordinates in the End vector
 * space and S the coordinates in the Start vector space). Then to interpolate the mapping,
 * we evaluate the decomposed functions using the chosen interpolating function
 * (see DiscreteMapping::operator()).
 *
 * @tparam StartCoord The type of the coordinates in the domain of definition of the mapping.
 * @tparam EndCoord The type of the coordinates in the image of the mapping.
 * @tparam NDEvaluator The type of the evaluator used to evaluate the interpolating function.
 */
template <class StartCoord, class EndCoord, concepts::InterpolationEvaluator NDEvaluator>
class DiscreteMapping
{
    static_assert(InterpolationEvaluatorTraits<NDEvaluator>::rank() == StartCoord::size());

public:
    /// The type of the argument of the function described by this mapping
    using CoordArg = StartCoord;
    /// The type of the result of the function described by this mapping
    using CoordResult = EndCoord;
    /// The type of the coordinate that can be used to evaluate the Jacobian of this mapping
    using CoordJacobian = StartCoord;

    /// The data type of the coefficients and the values calculated by this mapping
    using DataType = typename InterpolationEvaluatorTraits<NDEvaluator>::data_type;
    /// The type sequence of dimensions describing the argument of the function described by this mapping
    using ArgBasis = ddc::to_type_seq_t<StartCoord>;
    /// The type sequence of dimensions describing the result of the function described by this mapping
    using ResultBasis = ddc::to_type_seq_t<EndCoord>;

private:
    using EvaluatorTraits = InterpolationEvaluatorTraits<NDEvaluator>;
    using CoeffField = vectorised_t<
            typename EvaluatorTraits::template FieldMemCoeff<
                    typename EvaluatorTraits::evaluation_idx_range_type>::view_type,
            ResultBasis>;

private:
    CoeffField m_coeff_representation;
    NDEvaluator m_evaluator;

public:
    /**
     * @brief Instantiate a DiscreteMapping from the coefficients of an interpolating function which
     * approximates the mapping.
     *
     * A discrete mapping is a mapping whose values are known only at the mesh points of the grid.
     * To interpolate the mapping, we use an interpolation on a basis. The DiscreteMapping is initialised
     * from the coefficients in front of the basis functions which arise when we approximate the
     * functions @f$ E(S) @f$ (with @f$ E @f$ the coordinates in the End vector space and S the coordinates
     * in the Start vector space). Then to interpolate the mapping, we will evaluate the decomposed
     * functions on the chosen interpolating function (see DiscreteMapping::operator()).
     *
     * Here, the evaluator is given as input.
     *
     * @param[in] coeff_representation
     * 		The coefficients of the interpolating function representing the coords in the
     *      target domain.
     *
     * @param[in] evaluator
     * 		The evaluator used to evaluate the mapping.
     */
    DiscreteMapping(CoeffField coeff_representation, NDEvaluator const& evaluator)
        : m_coeff_representation(coeff_representation)
        , m_evaluator(evaluator)
    {
    }

    /**
     * @brief Copy-construct a DiscreteMapping.
     * @param other The DiscreteMapping being copied.
     */
    KOKKOS_DEFAULTED_FUNCTION DiscreteMapping(DiscreteMapping const& other) = default;

    /**
     * @brief Compute the target coordinates from the start coordinates.
     *
     * @param[in] coord
     * 			The coordinates in the start domain.
     *
     * @return The coordinates of the mapping in the end domain.
     */
    KOKKOS_FUNCTION CoordResult operator()(CoordArg const& coord) const
    {
        return CoordResult(
                ddcHelper::to_coord(ndEval::evaluate(m_evaluator, coord, m_coeff_representation)));
    }

    /**
     * @brief Compute the physical coordinates at the points on the logical grid.
     *
     * It evaluates the decomposed mapping on B-splines at the coordinate point
     * with a SplineEvaluator2D.
     *
     * @param[in] exec_space
     *          The execution space where the calculation should be carried out.
     * @param[out] coords
     *          The coordinates of the mapping in the physical domain at the grid
     *          points.
     *
     * @see SplineEvaluator2D
     */
    template <class ExecSpace, class... GridType>
    void operator()(ExecSpace exec_space, Field<CoordResult, IdxRange<GridType...>> coords)
    {
        static_assert(Kokkos::SpaceAccessibility<ExecSpace, typename NDEvaluator::memory_space>::
                              accessible);
        static_assert(((ddc::in_tags_v<
                        typename GridType::continuous_dimension_type,
                        ddc::to_type_seq_t<StartCoord>>)&&...));
        const std::source_location location = std::source_location::current();
        ddc::parallel_for_each(
                location.function_name(),
                exec_space,
                get_idx_range(coords),
                KOKKOS_CLASS_LAMBDA(Idx<GridType...> idx) {
                    coords(idx) = (*this)(ddc::coordinate(idx));
                });
    }

    /**
     * @brief Compute the physical coordinates at the points on the logical grid.
     *
     * It evaluates the decomposed mapping on B-splines at the coordinate point
     * with a SplineEvaluator2D.
     *
     * @param[in] exec_space
     *          The execution space where the calculation should be carried out.
     * @param[out] coords
     *          A MultipatchField containing the coordinates of the mapping in the physical
     *          domain at the grid points of each patch.
     *
     * @see SplineEvaluator2D
     */
    template <class ExecSpace, class MultipatchCoordField>
    void operator()(ExecSpace exec_space, MultipatchCoordField coords) requires
            is_multipatch_field_v<MultipatchCoordField>
    {
        for_each_patch(typename MultipatchCoordField::PatchOrdering(), [&]<class Patch>() {
            (*this)(exec_space, coords.template get<Patch>());
        });
    }

    /**
     * @brief Compute full Jacobian matrix.
     *
     * For some computations, we need the complete Jacobian matrix or just the
     * coefficients.
     * The coefficients can be given independently with the function jacobian_component.
     *
     * @param[in] coord
     * 				The coordinate where we evaluate the Jacobian matrix.
     * @return The Jacobian matrix.
     */
    KOKKOS_FUNCTION Tensor<DataType, ResultBasis, get_covariant_dims_t<ArgBasis>> jacobian_matrix(
            CoordJacobian const& coord) const
    {
        Tensor<DataType, ResultBasis, get_covariant_dims_t<ArgBasis>> jacobian_matrix;
        details::fill_jacobian_matrix(jacobian_matrix, *this, coord);
        return jacobian_matrix;
    }

    /**
     * @brief Compute the (i,j) coefficient of the Jacobian matrix.
     * 
     * For a mapping given by @f$ \mathcal{F} : {q_i}\mapsto {x_i} @f$,
     *  with @f${q_i}@f$ the curvilinear coordinates and @f${x_i}@f$ the Cartesian coordinates, the
     * (i,j) coefficient of the Jacobian matrix is given by @f$ J^i_j\frac{\partial x_i}{\partial q_j} @f$.
     * 
     * @param[in] coord
     * 				The coordinate where we evaluate the Jacobian matrix.
     *
     * @return A double with the value of the (i,j) coefficient of the Jacobian matrix.
     *
     * @see SplineEvaluator2D
     */
    template <class IndexTag1, class IndexTag2>
    KOKKOS_INLINE_FUNCTION double jacobian_component(CoordJacobian coord) const
    {
        static_assert(ddc::in_tags_v<IndexTag1, ddc::to_type_seq_t<EndCoord>>);
        static_assert(
                ddc::in_tags_v<IndexTag2, get_covariant_dims_t<ddc::to_type_seq_t<StartCoord>>>);

        return m_evaluator
                .deriv(Idx<ddc::Deriv<typename IndexTag2::Dual>>(1),
                       coord,
                       get_const_field(ddcHelper::get<IndexTag1>(m_coeff_representation)));
    }

    /**
     * @brief Compute the Jacobian, the determinant of the Jacobian matrix of the mapping.
     *
     * @param[in] coord
     *          The coordinate where we evaluate the Jacobian.
     *
     * @return A double with the value of the determinant of the Jacobian matrix.
     */
    KOKKOS_FUNCTION double jacobian(CoordJacobian const& coord) const
    {
        Tensor J = jacobian_matrix(coord);
        return determinant(J);
    }
};


namespace mapping_detail {
template <class StartCoord, class EndCoord, class NDEvaluator, class ExecSpace>
struct MappingAccessibility<ExecSpace, DiscreteMapping<StartCoord, EndCoord, NDEvaluator>>
{
    static constexpr bool value
            = Kokkos::SpaceAccessibility<ExecSpace, typename NDEvaluator::memory_space>::accessible;
};

} // namespace mapping_detail
