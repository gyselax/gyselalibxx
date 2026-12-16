

# File newton\_inverse\_mapping.hpp

[**File List**](files.md) **>** [**coord\_transformations**](dir_67161c4ffadea73fddf46ea451c2f62c.md) **>** [**newton\_inverse\_mapping.hpp**](newton__inverse__mapping_8hpp.md)

[Go to the documentation of this file](newton__inverse__mapping_8hpp.md)


```C++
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

template <class... Dims>
KOKKOS_INLINE_FUNCTION bool all_finite(DVector<Dims...> const& vec)
{
    return (Kokkos::isfinite(ddcHelper::get<Dims>(vec)) && ...);
}

} // namespace newton_inverse_mapping_detail

template <
        class ExecSpace,
        concepts::MappingWithJacobian Mapping,
        class InitialGuess,
        class DomainRestriction>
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
            std::is_invocable_r_v<
                    CoordArg,
                    DomainRestriction const&,
                    CoordArg const&,
                    CoordResult const&>,
            "The domain restriction must map a Mapping::CoordArg to a Mapping::CoordArg.");

    using ResultVector = Tensor<double, ddc::to_type_seq_t<CoordResult>>;

    constexpr double singular_jacobian_threshold = 1e-12;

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

                    // Take the Newton step
                    q = restrict_to_domain(q - delta_q, target);
                    residual = ResultVector(mapping(q) - target_vec);
                    residual_norm = norm_inf(residual);

                    ++iteration;
                }
                coords_out(idx) = q;
            });
}
```


