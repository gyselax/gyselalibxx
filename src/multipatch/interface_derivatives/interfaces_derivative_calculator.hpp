// SPDX-License-Identifier: MIT

#pragma once

#include <typeinfo>

#include <ddc/ddc.hpp>

#include "connectivity_details.hpp"
#include "ddc_aliases.hpp"
#include "derivative_calculator_common.hpp"
#include "edge.hpp"
#include "edge_transformation.hpp"
#include "interface.hpp"
#include "interface_derivative_coefficients.hpp"
#include "multipatch_field.hpp"
#include "multipatch_type.hpp"
#include "types.hpp"
#include "view.hpp"

/**
  * @brief Class to compute the interface derivatives along a given direction 
  * on all the interfaces with an approximation formula.
  * 
  * This operator is implemented for conforming equivalent global meshes. 
  * 
  * When we call operator(), the operator loops
  * over the interface to compute the vector C_trunc to determine all the interface derivatives 
  * and update the DerivField given in input. 
  * 
  * The vector C_trunc is given by the coefficients (see README),
  * @f$ \{\sum_{k = - N_{reduc}}^{N_{reduc}} \omega_{k, N_{reduc}, N_{reduc}}^{i_I} f_{i_I+k} \}_I @f$
  * 
  * with 
  *     * @f$ N_{reduc} @f$ the number of chosen cells for the approximation, 
  *     * @f$ i_I @f$ the index of the grid at the Ith interface, 
  *     * @f$ f_{i_I+k} @f$ the function values if we compute the first derivatives, or the first 
  * derivatives if we compute the cross-derivatives. 
  * 
  * @tparam Connectivity A MultipatchConnectivity class describing all the patch connections.
  * @tparam Grid1D A given direction.
  * @tparam ExecSpace The execution space. 
  */
template <
        class Connectivity,
        class Grid1D,
        class ExecSpace = typename Kokkos::DefaultExecutionSpace>
class InterfacesDerivativeCalculator
    : public DerivativeCalculatorCommon<Connectivity, Grid1D, ExecSpace>
{
    using base_type = DerivativeCalculatorCommon<Connectivity, Grid1D, ExecSpace>;

private:
    template <std::size_t I>
    using patch1 = typename base_type::template patch1<I>;
    template <std::size_t I>
    using patch2 = typename base_type::template patch2<I>;

    template <std::size_t I>
    using grid_perp1 = typename base_type::template grid_perp1<I>;
    template <std::size_t I>
    using grid_perp2 = typename base_type::template grid_perp2<I>;

    template <std::size_t I>
    using grid_par1 = typename base_type::template grid_par1<I>;
    template <std::size_t I>
    using grid_par2 = typename base_type::template grid_par2<I>;

    template <std::size_t I>
    using deriv_par1 = typename base_type::template deriv_par1<I>;
    template <std::size_t I>
    using deriv_par2 = typename base_type::template deriv_par2<I>;

public:
    /// @brief Execution space.
    using exec_space = typename base_type::exec_space;

    /// @brief Memory space.
    using memory_space = typename base_type::memory_space;

    /// @brief First patch of the collection of patches in the direction of the given Grid1D.
    using typename base_type::patch_first;

    /// @brief Grid 1D given to the class indicating the direction of the mesh line along which the derivatives are computed.
    using grid_direction = Grid1D;

    /// @brief Patch of the given direction grid.
    using typename base_type::patch_direction;

    /// @brief Derivative dimension of the direction patch perpendicular to the mesh line.
    using typename base_type::deriv_perp_dim;
    /// @brief Derivative dimension of the direction patch parallel to the mesh line.
    using typename base_type::deriv_par_dim;

    /// @brief Index on the derivative dimension perpendicular to the mesh line.
    using typename base_type::idx_deriv_perp;
    /// @brief Index on the two derivative dimensions of patch_direction.
    using typename base_type::idx_cross_deriv;

private:
    using base_type::m_idx_ranges;
    using typename base_type::MPDDerivField;
    using typename base_type::MultipatchIdxRange;

public:
    /**
     * @brief Instantiate InterfacesDerivativeCalculator. 
     *  
     * The InterfaceDerivCoeffs are stored by reference. They must outlive this object.
     *
     * @param idx_ranges MultipatchType collection of index ranges defined on the given list of patches.
     * @param deriv_coeffs The InterfaceDerivCoeffs for each inner interface in the given Grid1D direction
     *          (i.e. excluding interfaces with an OutsideEdge). They can be given in any order.
     */
    template <class... DerivCoeffs>
    explicit InterfacesDerivativeCalculator(
            MultipatchIdxRange const& idx_ranges,
            DerivCoeffs const&... deriv_coeffs)
        : base_type(idx_ranges, deriv_coeffs...)
    {
    }

    /**
     * @brief Compute the vector C_trunc to determine all the interface derivatives or cross-derivatives
     * in the Grid1D direction at a given index.
     * 
     * For the derivatives, it uses the function values to compute the first-derivatives perpendicular to the interfaces. 
     * For the cross-derivatives, it uses the first-derivatives to compute the cross-derivatives 
     * in a perpendicular direction to the interfaces. 
     *
     * @tparam IdxDeriv Type for the given derivative order, either on the perpendicular direction for the 
     *      first derivatives or both for the cross-derivatives. 
     * @tparam IdxPar Type for the given index. It can be on the first or the second grid of the first patch.
     * @param[in] deriv_order Indicate if we compute the first derivatives or the cross-derivatives. 
     *      Its value is not taken into account. 
     * @param[in,out] functions_and_derivs Collection fields with its first derivatives and cross-derivatives.
     * @param[in] idx_par Index of the line in the Grid1D direction where we compute all the interface derivatives.
     */
    template <class IdxDeriv, class IdxPar>
    void operator()(
            IdxDeriv const& deriv_order,
            MPDDerivField functions_and_derivs,
            IdxPar const& idx_par)
    {
        // Check the input types.
        static_assert(
                (std::is_same_v<IdxPar, typename patch_first::Idx1>)
                        || (std::is_same_v<IdxPar, typename patch_first::Idx2>),
                "The given index has to be a 1D index defined on the first patch. See "
                "InterfacesDerivativeCalculator<...>::patch_first.");

        // Update derivatives.
        update_derivatives(
                deriv_order,
                functions_and_derivs,
                idx_par,
                std::make_integer_sequence<std::size_t, base_type::n_inner_interfaces> {});
    }

    /**
     * @brief Compute the vector C_trunc to determine all the interface derivatives in the Grid1D
     * direction at all the indices of the first patch, or all the corner cross-derivatives in the Grid1D
     * direction at all the last and the first indices of the first patch.
     * 
     * For the derivatives, it uses the function values to compute the first-derivatives perpendicular to the interfaces. 
     * For the cross-derivatives, it uses the first-derivatives to compute the cross-derivatives 
     * in a perpendicular direction to the interfaces. 
     * 
     * @tparam IdxDeriv Type for the given derivative order, either on the perpendicular direction for the 
     *      first derivatives or both for the cross-derivatives. 
     * @param[in] deriv_order Indicate if we compute the first derivatives or the cross-derivatives. 
     *      Its value is not taken into account. 
     * @param[in,out] functions_and_derivs Collection fields with its first derivatives and cross-derivatives 
     *      we want to compute.
     * @warning The global mesh is supposed to be conforming. 
     */
    template <class IdxDeriv>
    void operator()(IdxDeriv const& deriv_order, MPDDerivField functions_and_derivs)
    {
        static_assert(
                (std::is_same_v<IdxDeriv, idx_deriv_perp>)
                        || (std::is_same_v<IdxDeriv, Idx<deriv_perp_dim, deriv_par_dim>>)
                        || (std::is_same_v<IdxDeriv, Idx<deriv_par_dim, deriv_perp_dim>>),
                "The derivative order has to be on "
                "InterfacesDerivativeCalculator<...>::deriv_perp_dim "
                "or on InterfacesDerivativeCalculator<...>::deriv_perp_dim "
                "and InterfacesDerivativeCalculator<...>::deriv_par_dim.");

        constexpr bool is_first_idx_range_perp_on_dim1
                = ddc::in_tags_v<typename patch_first::Grid1, typename base_type::Grid1DSeq>;
        using IdxRangeParFirstType = std::conditional_t<
                is_first_idx_range_perp_on_dim1,
                typename patch_first::IdxRange2,
                typename patch_first::IdxRange1>;

        IdxRangeParFirstType idx_range_par_first(m_idx_ranges.template get<patch_first>());

        if constexpr (std::is_same_v<IdxDeriv, idx_deriv_perp>) {
            ddc::host_for_each(
                    idx_range_par_first,
                    [&](typename IdxRangeParFirstType::discrete_element_type const& idx_par) {
                        (*this)(deriv_order, functions_and_derivs, idx_par);
                    });
        } else {
            (*this)(deriv_order, functions_and_derivs, idx_range_par_first.front());
            (*this)(deriv_order, functions_and_derivs, idx_range_par_first.back());
        }
    }

public:
    /**
     * @brief Fill in the correct derivative fields with the reconstructed derivatives. 
     * This function is public because it calls a KOKKOS_LAMBDA.
     * @param[in] deriv_order The order of the derivative that is reconstructed. 
     * @param[in,out] functions_and_derivs Multi-patch field with derivatives to update.
     * @param[in] idx_to_slice Index on GridPar1D to select one mesh line along which the derivatives are computed. 
     */
    template <typename IdxDerivs, class GridPar1D, std::size_t... I>
    void update_derivatives(
            IdxDerivs const& deriv_order,
            MPDDerivField functions_and_derivs,
            Idx<GridPar1D> const& idx_to_slice,
            std::integer_sequence<std::size_t, I...>)
    {
        static_assert(ddc::in_tags_v<
                      GridPar1D,
                      ddc::TypeSeq<
                              typename patch_first::Grid1,
                              typename patch_first::Grid2,
                              ddc::Deriv<typename patch_first::Dim1>,
                              ddc::Deriv<typename patch_first::Dim2>>>);

        // Locally transform the index into an integer to avoid type issues.
        IdxRange<GridPar1D> idx_range_1d_first_patch(m_idx_ranges.template get<patch_first>());
        int value_idx_to_slice = (idx_to_slice - idx_range_1d_first_patch.front()).value();
        (update_derivatives_at_interface<I>(deriv_order, functions_and_derivs, value_idx_to_slice),
         ...);
    }

    /**
     * @brief Associate the Ith derivative values to the correct first derivative or cross-derivative.
     * This function is public because it calls a KOKKOS_LAMBDA.
     * @param[in] deriv_order The order of the derivative that is reconstructed. 
     * @param[in,out] functions_and_derivs Multi-patch field with derivatives to update.
     * @param[in,out] value_previous_idx_to_slice Value of the index to select the mesh line. 
     */
    template <std::size_t I, typename IdxDerivs>
    void update_derivatives_at_interface(
            IdxDerivs const& deriv_order,
            MPDDerivField functions_and_derivs,
            int& value_previous_idx_to_slice)
    {
        constexpr bool is_first_deriv = std::is_same_v<IdxDerivs, idx_deriv_perp>;

        Idx<grid_par1<I>> idx_to_slice_1;
        Idx<grid_par2<I>> idx_to_slice_2;
        base_type::template set_slice_indexes<
                I>(value_previous_idx_to_slice, idx_to_slice_1, idx_to_slice_2);

        double const reconstructed_deriv
                = base_type::template get_approximated_deriv<I, is_first_deriv>(
                        idx_to_slice_1,
                        idx_to_slice_2,
                        get_const_field(functions_and_derivs));

        // Get the correct indices for the slices.
        Idx<grid_perp1<I>> idx_perp_1 = this->template get_idx_interface<true, I, patch1<I>>();
        Idx<grid_perp2<I>> idx_perp_2 = this->template get_idx_interface<true, I, patch2<I>>();

        std::array<const int, 2> signs = get_signs<I, is_first_deriv>();

        Idx<typename base_type::template deriv_perp1<I>> i_dperp1(1);
        Idx<typename base_type::template deriv_perp2<I>> i_dperp2(1);

        DerivField<double, IdxRangeDerivOnPatch<patch1<I>>, memory_space> function_and_derivs_1
                = functions_and_derivs.template get<patch1<I>>();
        DerivField<double, IdxRangeDerivOnPatch<patch2<I>>, memory_space> function_and_derivs_2
                = functions_and_derivs.template get<patch2<I>>();

        const double reconstructed_derivative_1 = reconstructed_deriv * signs[0];
        const double reconstructed_derivative_2 = reconstructed_deriv * signs[1];

        // Update the derivatives or cross-derivatives.
        if constexpr (is_first_deriv) {
            typename base_type::template idx_deriv_perp1<I>
                    idx_deriv1(i_dperp1, idx_perp_1, idx_to_slice_1);
            typename base_type::template idx_deriv_perp2<I>
                    idx_deriv2(i_dperp2, idx_perp_2, idx_to_slice_2);

            assign_on_device<
                    patch1<I>>(function_and_derivs_1, idx_deriv1, reconstructed_derivative_1);
            assign_on_device<
                    patch2<I>>(function_and_derivs_2, idx_deriv2, reconstructed_derivative_2);
            // function_and_derivs_1(idx_deriv1) = reconstructed_derivative_1;
            // function_and_derivs_2(idx_deriv2) = reconstructed_derivative_2;
        } else {
            typename base_type::template idx_cross_deriv1<I>
                    idx_deriv1(i_dperp1, Idx<deriv_par1<I>>(1), idx_perp_1, idx_to_slice_1);
            typename base_type::template idx_cross_deriv2<I>
                    idx_deriv2(i_dperp2, Idx<deriv_par2<I>>(1), idx_perp_2, idx_to_slice_2);

            // function_and_derivs_1(idx_deriv1) = reconstructed_derivative_1;
            // function_and_derivs_2(idx_deriv2) = reconstructed_derivative_2;
            assign_on_device<
                    patch1<I>>(function_and_derivs_1, idx_deriv1, reconstructed_derivative_1);
            assign_on_device<
                    patch2<I>>(function_and_derivs_2, idx_deriv2, reconstructed_derivative_2);
        }
        // Kokkos::parallel_for(
        //         "set_interface_derivative",
        //         Kokkos::RangePolicy<exec_space>(0, 1),
        //         KOKKOS_LAMBDA(const int) {
        //             if constexpr (is_first_deriv) {
        //                 typename base_type::template idx_deriv_perp1<I>
        //                         idx_deriv1(i_dperp1, idx_perp_1, idx_to_slice_1);
        //                 typename base_type::template idx_deriv_perp2<I>
        //                         idx_deriv2(i_dperp2, idx_perp_2, idx_to_slice_2);

        //                 function_and_derivs_1(idx_deriv1) = reconstructed_derivative_1;
        //                 function_and_derivs_2(idx_deriv2) = reconstructed_derivative_2;
        //             } else {
        //                 typename base_type::template idx_cross_deriv1<I> idx_deriv1(
        //                         i_dperp1,
        //                         Idx<deriv_par1<I>>(1),
        //                         idx_perp_1,
        //                         idx_to_slice_1);
        //                 typename base_type::template idx_cross_deriv2<I> idx_deriv2(
        //                         i_dperp2,
        //                         Idx<deriv_par2<I>>(1),
        //                         idx_perp_2,
        //                         idx_to_slice_2);

        //                 function_and_derivs_1(idx_deriv1) = reconstructed_derivative_1;
        //                 function_and_derivs_2(idx_deriv2) = reconstructed_derivative_2;
        //             }
        //         });
    }

private:
    /**
     * @brief Get the signs of the correction on the derivatives. 
     * The sign of the computed interface derivative can be wrong in the case
     * the axes do not agree. 
     */
    template <std::size_t I, bool is_first_deriv>
    static std::array<const int, 2> get_signs()
    {
        // If the parallel grids of the two patches agree.
        constexpr bool are_same_direction_par
                = is_first_deriv ? true : base_type::template interface<I>::orientations_agree;

        constexpr bool change_sign_1 = (base_type::template extremity_1<I> == Extremity::FRONT);
        constexpr bool change_sign_2 = ((base_type::template extremity_2<I> == Extremity::BACK)
                                        && are_same_direction_par)
                                       || ((base_type::template extremity_2<I> == Extremity::FRONT)
                                           && !are_same_direction_par);

        constexpr int sign_1 = base_type::to_sign(!change_sign_1);
        constexpr int sign_2 = base_type::to_sign(!change_sign_2);
        return std::array<const int, 2> {sign_1, sign_2};
    }
};
