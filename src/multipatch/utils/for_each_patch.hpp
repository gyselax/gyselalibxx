// SPDX-License-Identifier: MIT
#pragma once

#include <ddc/ddc.hpp>

#include "patch.hpp"

/**
 * @brief Call a host function once for each patch.
 *
 * The function is called as `func.template operator()<Patch>()` for each patch in the order
 * in which they appear in the ddc::TypeSeq.
 *
 * Example:
 * @code
 * for_each_patch(PatchOrdering(), [&]<class Patch>() {
 *     auto field_host = ddc::create_mirror_view(potential.template get<Patch>());
 *     ...
 * });
 * @endcode
 *
 * @warning When compiling with CUDA, a KOKKOS_LAMBDA cannot be defined inside a lambda
 * passed to this function (an extended lambda may not be defined inside another lambda),
 * so a ddc::parallel_for_each cannot be used in this call, without a functor.
 *
 * @param func The function to be called for each patch.
 */
template <class Func, concepts::Patch... Patches>
void for_each_patch(ddc::TypeSeq<Patches...>, Func&& func)
{
    (func.template operator()<Patches>(), ...);
}
