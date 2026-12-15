// SPDX-License-Identifier: MIT
#pragma once

#include <source_location>
#include <type_traits>

#include <ddc/ddc.hpp>

#include "coord_transformation_tools.hpp"
#include "ddc_aliases.hpp"
#include "indexed_tensor.hpp"
#include "l_norm_tools.hpp"
#include "math_tools.hpp"
#include "tensor.hpp"
#include "tensor_common.hpp"

namespace newton_inverse_mapping_detail {

/// Check that all the components of a vector are finite (neither NaN nor infinite).
template <class... Dims>
KOKKOS_INLINE_FUNCTION bool all_finite(DVector<Dims...> const& vec)
{
    return (Kokkos::isfinite(ddcHelper::get<Dims>(vec)) && ...);
}

} // namespace newton_inverse_mapping_detail

/**
 * @brief Invert a non-analytical mapping at a set of points using a Newton iterative scheme.
 *
 * For each coordinate @f$ x^* @f$ in coords_in, this function searches for the coordinate
 * @f$ q @f$ such that @f$ \mathcal{F}(q) = x^* @f$, where @f$ \mathcal{F} @f$ is the mapping.
 * The Newton iteration is:
 * @f$ q_{n+1} = q_n - J^{-1}(q_n) (\mathcal{F}(q_n) - x^*) @f$,
 * where @f$ J @f$ is the Jacobian matrix of the mapping. If a step does not decrease the residual,
 * then the step is halved (at most a few times).
 *
 * The iteration starts from initial_guess(@f$ x^* @f$). After each step (and on the initial
 * guess) the iterate is passed through restrict_to_domain, which must bring it back into the
 * domain of definition of the mapping (e.g. by clamping along non-periodic dimensions and
 * wrapping along periodic dimensions). This is necessary because derivatives of interpolated
 * functions cannot be evaluated outside their domain.
 *
 * @warning This function is **very expensive** and its use is **strongly discouraged**.
 * Every Newton iteration requires several evaluations of the mapping and of its Jacobian
 * matrix at every point. Before using this function consider whether:
 *  - an analytical mapping (with get_inverse_mapping()) could be used instead;
 *  - the calculation could be carried out in the logical coordinates directly so that no
 *    inversion is needed.
 *
 * Convergence is not guaranteed: it depends on the quality of the initial guess and on the
 * regularity of the mapping. In particular the initial guess should not lie at a point where
 * the Jacobian matrix is singular (e.g. the O-point of a polar mapping). If a point does not
 * converge within max_iterations iterations, or if a singular Jacobian matrix is encountered,
 * the program is aborted. If a point lies outside the image of the mapping, the iteration
 * cannot converge.
 *
 * @param[in] exec_space The execution space where the calculation should be carried out.
 * @param[out] coords_out A 1D view of the coordinates in the domain of the mapping
 *              (Mapping::CoordArg) whose images are coords_in. It must have the same extent
 *              as coords_in.
 * @param[in] mapping The mapping to be inverted. It must provide a Jacobian matrix.
 * @param[in] coords_in A 1D view of the coordinates in the image of the mapping
 *              (Mapping::CoordResult) which should be inverted.
 * @param[in] initial_guess A functor callable on the execution space which takes a
 *              Mapping::CoordResult and returns an approximation of its preimage
 *              (a Mapping::CoordArg).
 * @param[in] restrict_to_domain A functor callable on the execution space which takes a
 *              Mapping::CoordArg and a Mapping::CoordResult and returns an equivalent
 *              Mapping::CoordArg defined inside the domain of the mapping (e.g. considering
 *              periodicity).
 * @param[in] tolerance The tolerance on the infinity norm of the residual
 *              @f$ \mathcal{F}(q) - x^* @f$. The result coordinates of the mapping must be
 *              orthonormal (e.g. Cartesian) so that this is a distance in physical space.
 * @param[in] max_iterations The maximum number of Newton iterations allowed for each point.
 */
template <class ExecSpace, class Mapping, class InitialGuess, class DomainRestriction>
void newton_inverse_mapping(
        ExecSpace exec_space,
        Kokkos::View<typename Mapping::CoordArg*, typename ExecSpace::memory_space> coords_out,
        Mapping const& mapping,
        Kokkos::View<typename Mapping::CoordResult const*, typename ExecSpace::memory_space>
                coords_in,
        InitialGuess const& initial_guess,
        DomainRestriction const& restrict_to_domain,
        double tolerance = 1e-12,
        int max_iterations = 50)
{
    using CoordArg = typename Mapping::CoordArg;
    using CoordResult = typename Mapping::CoordResult;

    static_assert(
            has_jacobian_v<Mapping>,
            "The Newton method requires a mapping which provides a Jacobian matrix.");
    static_assert(
            !is_analytical_mapping_v<Mapping>,
            "The mapping is analytical. Please use get_inverse_mapping() instead of the "
            "(expensive) Newton method.");
    static_assert(
            is_accessible_v<ExecSpace, Mapping>,
            "The mapping must be accessible from the execution space.");
    static_assert(
            std::is_invocable_r_v<CoordArg, InitialGuess const&, CoordResult const&>,
            "The initial guess must map a Mapping::CoordResult to a Mapping::CoordArg.");
    static_assert(
            std::is_invocable_r_v<CoordArg, DomainRestriction const&, CoordArg const&, CoordResult const&>,
            "The domain restriction must map a Mapping::CoordArg to a Mapping::CoordArg.");

    using ResultVector = to_tensor_t<double, ddc::TypeSeq<ddc::to_type_seq_t<CoordResult>>>;

    /// The threshold below which the determinant of a Jacobian matrix is considered to be singular.
    constexpr double singular_jacobian_threshold = 1e-12;

    /// The maximum number of times a Newton step is halved when the residual does not decrease.
    constexpr int max_step_halvings = 5;

    assert(coords_out.extent(0) == coords_in.extent(0));
    assert(tolerance > 0);
    assert(max_iterations > 0);

    const std::source_location location = std::source_location::current();

    Kokkos::parallel_for(
            location.function_name(),
            Kokkos::RangePolicy<ExecSpace>(0, coords_in.extent(0)),
            KOKKOS_LAMBDA(std::size_t idx) {
                CoordResult const target = coords_in(idx);
                ResultVector const target_vec(target);

                CoordArg q = restrict_to_domain(initial_guess(target), target);
                ResultVector residual = ResultVector(mapping(q)) - target_vec;
                double residual_norm = norm_inf(residual);

                int iteration = 0;
                while (residual_norm > tolerance) {
                    if (iteration == max_iterations) {
                        Kokkos::abort("newton_inverse_mapping: the Newton method did not "
                                      "converge within the maximum number of iterations.");
                    }
                    Tensor const jacobian = mapping.jacobian_matrix(q);
                    if (Kokkos::fabs(determinant(jacobian)) < singular_jacobian_threshold) {
                        Kokkos::abort("newton_inverse_mapping: a singular Jacobian matrix was "
                                      "encountered during the Newton iterations.");
                    }
                    Tensor const delta_q
                            = tensor_mul(index<'i', 'j'>(inverse(jacobian)), index<'j'>(residual));
                    if (!newton_inverse_mapping_detail::all_finite(delta_q)) {
                        Kokkos::abort("newton_inverse_mapping: the Newton step is not finite.");
                    }

                    // Take the Newton step, halving it while the residual does not decrease.
                    double step = 1.0;
                    CoordArg q_new = restrict_to_domain(q - delta_q, target);
                    ResultVector residual_new = ResultVector(mapping(q_new)) - target_vec;
                    double residual_norm_new = norm_inf(residual_new);
                    for (int i(0); i < max_step_halvings && residual_norm_new >= residual_norm;
                         ++i) {
                        step *= 0.5;
                        q_new = restrict_to_domain(q - step * delta_q, target);
                        residual_new = ResultVector(mapping(q_new)) - target_vec;
                        residual_norm_new = norm_inf(residual_new);
                    }

                    q = q_new;
                    residual = residual_new;
                    residual_norm = residual_norm_new;
                    ++iteration;
                }
                coords_out(idx) = q;
            });
}
