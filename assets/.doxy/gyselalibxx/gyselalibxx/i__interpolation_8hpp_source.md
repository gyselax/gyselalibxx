

# File i\_interpolation.hpp

[**File List**](files.md) **>** [**interpolation**](dir_264890e5c091f8c8d7fe1f842870c25e.md) **>** [**i\_interpolation.hpp**](i__interpolation_8hpp.md)

[Go to the documentation of this file](i__interpolation_8hpp.md)


```C++
// SPDX-License-Identifier: MIT
#pragma once
#include <ddc/kernels/splines.hpp>

#include "constant_identity_interpolation_extrapolation_rule.hpp"
#include "geometry_descriptors.hpp"
#include "i_interpolation_builder.hpp"
#include "i_interpolation_evaluator.hpp"
#include "lagrange_basis_non_uniform.hpp"
#include "lagrange_basis_uniform.hpp"
#include "multipatch_type.hpp"
#include "type_seq_tools.hpp"

namespace concepts {

template <typename T>
concept Interpolation = requires
{
    typename T::BuilderType;
    typename T::EvaluatorType;
    {
        T::rank()
        } -> std::same_as<std::size_t>;
}
&&concepts::InterpolationBuilder<typename T::BuilderType>&& concepts::InterpolationEvaluator<
        typename T::
                EvaluatorType> && (InterpolationBuilderTraits<typename T::BuilderType>::rank() == InterpolationEvaluatorTraits<typename T::EvaluatorType>::rank())
        && requires(T const& t)
{
    {
        t.get_builder()
        } -> std::same_as<typename T::BuilderType const&>;
    {
        t.get_evaluator()
        } -> std::same_as<typename T::EvaluatorType const&>;
};

template <typename T>
concept Interpolation1D = Interpolation<T> && InterpolationBuilder1D<typename T::BuilderType>;

} // namespace concepts

template <concepts::Interpolation Interp>
constexpr bool is_multipatch_interpolation_v
        = is_multipatch_idx_range_v<typename InterpolationBuilderTraits<
                typename Interp::BuilderType>::interpolation_idx_range_type>;

template <class Basis>
constexpr bool is_lagrange_basis_v
        = is_uniform_lagrange_basis_v<Basis> || is_non_uniform_lagrange_basis_v<Basis>;

template <class Basis>
constexpr bool is_spline_basis_v
        = ddc::is_uniform_bsplines_v<Basis> || ddc::is_non_uniform_bsplines_v<Basis>;

namespace ExtrapolationRule {

struct OneSidedPeriodic
{
    template <class DataType, class Basis, class CoeffGrid>
    using type = ddc::PeriodicExtrapolationRule<typename Basis::continuous_dimension_type>;
};

using Periodic = ddc::TypeSeq<OneSidedPeriodic, OneSidedPeriodic>;

struct NullValue
{
    template <class DataType, class Basis, class CoeffGrid>
    using type = ddc::NullExtrapolationRule;
};

using Null_Null = ddc::TypeSeq<NullValue, NullValue>;

struct Constant
{
    template <class DataType, class Basis, class IdxRangeCoeff>
    using type = std::conditional_t<
            is_spline_basis_v<Basis>,
            ddc::ConstantExtrapolationRule<typename Basis::continuous_dimension_type>,
            ConstantIdentityInterpolationExtrapolationRule<
                    find_grid_t<
                            typename Basis::continuous_dimension_type,
                            ddc::to_type_seq_t<IdxRangeCoeff>>,
                    DataType>>;
};

using Constant_Constant = ddc::TypeSeq<Constant, Constant>;

} // namespace ExtrapolationRule
```


