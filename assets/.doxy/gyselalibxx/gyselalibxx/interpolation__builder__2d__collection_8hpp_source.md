

# File interpolation\_builder\_2d\_collection.hpp

[**File List**](files.md) **>** [**interpolation**](dir_54175eb71bf3bdb1ca864f2a0d352472.md) **>** [**interpolation\_builder\_2d\_collection.hpp**](interpolation__builder__2d__collection_8hpp.md)

[Go to the documentation of this file](interpolation__builder__2d__collection_8hpp.md)


```C++
// SPDX-License-Identifier: MIT

#pragma once
#include <optional>
#include <tuple>
#include <type_traits>

#include <ddc/ddc.hpp>
#include <ddc/kernels/splines.hpp>

#include "ddc_alias_inline_functions.hpp"
#include "ddc_aliases.hpp"
#include "i_interpolation_builder.hpp"
#include "multipatch_field_mem.hpp"
#include "multipatch_type.hpp"
#include "spline_builder_deriv_field_2d.hpp"
#include "types.hpp"

namespace detail {

template <class Builder>
inline constexpr bool is_ddc_spline_builder_2d_v = false;

template <
        class ExecSpace,
        class MemorySpace,
        class BSpline1,
        class BSpline2,
        class InterpolationDDim1,
        class InterpolationDDim2,
        ddc::SplineBuilderClosure BcLower1,
        ddc::SplineBuilderClosure BcUpper1,
        ddc::SplineBuilderClosure BcLower2,
        ddc::SplineBuilderClosure BcUpper2,
        ddc::SplineSolver Solver>
inline constexpr bool is_ddc_spline_builder_2d_v<ddc::SplineBuilder2D<
        ExecSpace,
        MemorySpace,
        BSpline1,
        BSpline2,
        InterpolationDDim1,
        InterpolationDDim2,
        BcLower1,
        BcUpper1,
        BcLower2,
        BcUpper2,
        Solver>> = true;

} // namespace detail

template <ddc::concepts::type_seq PatchSeq, ddc::concepts::type_seq BuilderSeq>
class InterpolationBuilder2DCollection;

template <concepts::Patch... Patches, concepts::InterpolationBuilder... Builders>
class InterpolationBuilder2DCollection<ddc::TypeSeq<Patches...>, ddc::TypeSeq<Builders...>>
{
    static_assert(sizeof...(Patches) > 0, "At least one patch must be provided.");
    static_assert(
            sizeof...(Patches) == sizeof...(Builders),
            "There must be exactly one builder per patch.");
    static_assert(
            ((InterpolationBuilderTraits<Builders>::rank() == 2) && ...),
            "All builders must be 2D builders.");

    using PatchOrdering = ddc::TypeSeq<Patches...>;

    using FirstBuilder = ddc::type_seq_element_t<0, ddc::TypeSeq<Builders...>>;

public:
    using exec_space = typename FirstBuilder::exec_space;

    using memory_space = typename FirstBuilder::memory_space;

    using data_type = typename InterpolationBuilderTraits<FirstBuilder>::data_type;

private:
    static_assert(
            (std::is_same_v<typename Builders::exec_space, exec_space> && ...),
            "All builders must use the same execution space.");
    static_assert(
            (std::is_same_v<typename Builders::memory_space, memory_space> && ...),
            "All builders must use the same memory space.");
    static_assert(
            (std::is_same_v<
                     typename InterpolationBuilderTraits<Builders>::data_type,
                     data_type> && ...),
            "All builders must use the same data type.");

    template <class Patch>
    using BuilderOnPatch = ddc::type_seq_element_t<
            ddc::type_seq_rank_v<Patch, PatchOrdering>,
            ddc::TypeSeq<Builders...>>;

    template <class Patch>
    using Traits = InterpolationBuilderTraits<BuilderOnPatch<Patch>>;

    static_assert(
            (std::is_same_v<
                     typename Traits<Patches>::interpolation_idx_range_type,
                     IdxRange<typename Patches::Grid1, typename Patches::Grid2>> && ...),
            "The builders must be provided in the same order as the patches and must "
            "interpolate on the grids (Grid1, Grid2) of their patch.");

    template <class Patch, class BatchedIdxRange>
    using batched_derivs1_idx_range_type_on_patch = ddc::replace_dim_of_t<
            BatchedIdxRange,
            typename Patch::Grid1,
            ddc::Deriv<typename Patch::Dim1>>;

    template <class Patch, class BatchedIdxRange>
    using batched_derivs2_idx_range_type_on_patch = ddc::replace_dim_of_t<
            BatchedIdxRange,
            typename Patch::Grid2,
            ddc::Deriv<typename Patch::Dim2>>;

    template <class Patch, class BatchedIdxRange>
    using batched_derivs_idx_range_type_on_patch = ddc::replace_dim_of_t<
            ddc::replace_dim_of_t<
                    BatchedIdxRange,
                    typename Patch::Grid1,
                    ddc::Deriv<typename Patch::Dim1>>,
            typename Patch::Grid2,
            ddc::Deriv<typename Patch::Dim2>>;

    template <class Patch>
    using IdxRangeInterpolationOnPatch = typename Traits<Patch>::interpolation_idx_range_type;

    template <class Patch>
    using IdxRangeCoeffOnPatch = typename Traits<Patch>::coeff_idx_range_type;

    template <class Patch, class BatchedIdxRange>
    using batched_basis_idx_range_type_on_patch =
            typename Traits<Patch>::template batched_basis_idx_range_type<BatchedIdxRange>;

    template <
            template <class Patch, class IdxRangeType>
            class OnPatch,
            class MultipatchIdxRangeBatched>
    struct BindMultipatchIdxRange
    {
        template <class Patch>
        using type
                = OnPatch<Patch, typename MultipatchIdxRangeBatched::template TypeOnPatch<Patch>>;
    };

    template <
            template <class Patch, class IdxRangeType>
            class OnPatch,
            class MultipatchIdxRangeBatched>
    using MultipatchIdxRangeTransform = MultipatchTypeFromSeq<
            BindMultipatchIdxRange<OnPatch, MultipatchIdxRangeBatched>::template type,
            PatchOrdering>;

    template <class MultipatchIdxRangeBatched>
    using MultipatchIdxRangeBatchedBasis = MultipatchIdxRangeTransform<
            batched_basis_idx_range_type_on_patch,
            MultipatchIdxRangeBatched>;

    template <class MultipatchIdxRangeBatched>
    using MultipatchIdxRangeBatchedDeriv1 = MultipatchIdxRangeTransform<
            batched_derivs1_idx_range_type_on_patch,
            MultipatchIdxRangeBatched>;

    template <class MultipatchIdxRangeBatched>
    using MultipatchIdxRangeBatchedDeriv2 = MultipatchIdxRangeTransform<
            batched_derivs2_idx_range_type_on_patch,
            MultipatchIdxRangeBatched>;

    template <class MultipatchIdxRangeBatched>
    using MultipatchIdxRangeBatchedDeriv = MultipatchIdxRangeTransform<
            batched_derivs_idx_range_type_on_patch,
            MultipatchIdxRangeBatched>;

    using BuilderTuple = std::tuple<Builders const&...>;

    BuilderTuple const m_builders;

public:
    using interpolation_idx_range_type = MultipatchType<IdxRangeInterpolationOnPatch, Patches...>;

    using coeff_idx_range_type = MultipatchType<IdxRangeCoeffOnPatch, Patches...>;

    static constexpr std::size_t rank()
    {
        return 2;
    }

    template <class MultipatchIdxRangeBatched>
    using batched_basis_idx_range_type = MultipatchIdxRangeBatchedBasis<MultipatchIdxRangeBatched>;

    template <class MultipatchIdxRangeBatched>
    using batched_derivs_idx_range_type = MultipatchIdxRangeBatchedDeriv<MultipatchIdxRangeBatched>;

private:
    template <class MultipatchValues>
    using MultipatchCoeffs = MultipatchField<
            data_type,
            MultipatchIdxRangeBatchedBasis<typename MultipatchValues::discrete_domain_type>,
            memory_space>;

    template <class MultipatchValues>
    using MultipatchDerivs1 = MultipatchConstField<
            data_type,
            MultipatchIdxRangeBatchedDeriv1<typename MultipatchValues::discrete_domain_type>,
            memory_space>;

    template <class MultipatchValues>
    using MultipatchDerivs2 = MultipatchConstField<
            data_type,
            MultipatchIdxRangeBatchedDeriv2<typename MultipatchValues::discrete_domain_type>,
            memory_space>;

    template <class MultipatchValues>
    using MultipatchDerivs12 = MultipatchConstField<
            data_type,
            MultipatchIdxRangeBatchedDeriv<typename MultipatchValues::discrete_domain_type>,
            memory_space>;

    using MultipatchDerivField = MultipatchDerivConstField<
            data_type,
            MultipatchType<IdxRangeDerivOnPatch, Patches...>,
            memory_space>;

    using MultipatchCoeffsDerivField = MultipatchField<
            data_type,
            MultipatchIdxRangeBatchedBasis<interpolation_idx_range_type>,
            memory_space>;

    template <class Patch>
    BuilderOnPatch<Patch> const& get_builder() const
    {
        return std::get<ddc::type_seq_rank_v<Patch, PatchOrdering>>(m_builders);
    }

    template <class Patch, class MultipatchDerivs>
    std::optional<typename MultipatchDerivs::template TypeOnPatch<Patch>> get_deriv_value(
            std::optional<MultipatchDerivs> derivs) const
    {
        if (derivs.has_value()) {
            return derivs->template get<Patch>();
        } else {
            return std::nullopt;
        }
    }

public:
    explicit InterpolationBuilder2DCollection(Builders const&... builders)
        : m_builders(std::tie(builders...)) {};


    ~InterpolationBuilder2DCollection() = default;

    // The constraint is expressed as a default template argument rather than a requires-clause
    // so that it is checked before the parameter types are substituted. Compilers that do not
    // implement CWG2369 (e.g. clang <= 18) otherwise instantiate MultipatchDerivs1<...> for a
    // MultipatchDerivField argument, which creates an IdxRange with duplicated dimensions.
    template <
            class MultipatchValues,
            std::enable_if_t<
                    is_multipatch_field_v<
                            MultipatchValues> && (!is_deriv_field_v<typename MultipatchValues::template TypeOnPatch<Patches>> && ...),
                    int> = 0>
    void operator()(
            MultipatchCoeffs<MultipatchValues> coeffs,
            MultipatchValues const& values,
            std::optional<MultipatchDerivs1<MultipatchValues>> derivs_min1 = std::nullopt,
            std::optional<MultipatchDerivs1<MultipatchValues>> derivs_max1 = std::nullopt,
            std::optional<MultipatchDerivs2<MultipatchValues>> derivs_min2 = std::nullopt,
            std::optional<MultipatchDerivs2<MultipatchValues>> derivs_max2 = std::nullopt,
            std::optional<MultipatchDerivs12<MultipatchValues>> cross_derivs_min1_min2
            = std::nullopt,
            std::optional<MultipatchDerivs12<MultipatchValues>> cross_derivs_max1_min2
            = std::nullopt,
            std::optional<MultipatchDerivs12<MultipatchValues>> cross_derivs_min1_max2
            = std::nullopt,
            std::optional<MultipatchDerivs12<MultipatchValues>> cross_derivs_max1_max2
            = std::nullopt) const
    {
        (apply_builder<Patches>(
                 coeffs.template get<Patches>(),
                 get_const_field(values.template get<Patches>()),
                 get_deriv_value<Patches>(derivs_min1),
                 get_deriv_value<Patches>(derivs_max1),
                 get_deriv_value<Patches>(derivs_min2),
                 get_deriv_value<Patches>(derivs_max2),
                 get_deriv_value<Patches>(cross_derivs_min1_min2),
                 get_deriv_value<Patches>(cross_derivs_max1_min2),
                 get_deriv_value<Patches>(cross_derivs_min1_max2),
                 get_deriv_value<Patches>(cross_derivs_max1_max2)),
         ...);
    };

    void operator()(MultipatchCoeffsDerivField coeffs, MultipatchDerivField functions_and_derivs)
            const
    {
        (apply_builder<Patches>(
                 coeffs.template get<Patches>(),
                 functions_and_derivs.template get<Patches>()),
         ...);
    };

    template <class MultipatchIdxRangeBatched>
    MultipatchIdxRangeBatchedBasis<MultipatchIdxRangeBatched> batched_basis_idx_range(
            MultipatchIdxRangeBatched idx_ranges) const
    {
        return MultipatchIdxRangeBatchedBasis<MultipatchIdxRangeBatched>(::batched_basis_idx_range(
                get_builder<Patches>(),
                idx_ranges.template get<Patches>())...);
    };

private:
    template <
            class Patch,
            class CoeffsField,
            class ValuesField,
            class Derivs1,
            class Derivs2,
            class Derivs12>
    void apply_builder(
            CoeffsField coeffs,
            ValuesField values,
            std::optional<Derivs1> derivs_min1,
            std::optional<Derivs1> derivs_max1,
            std::optional<Derivs2> derivs_min2,
            std::optional<Derivs2> derivs_max2,
            std::optional<Derivs12> cross_derivs_min1_min2,
            std::optional<Derivs12> cross_derivs_max1_min2,
            std::optional<Derivs12> cross_derivs_min1_max2,
            std::optional<Derivs12> cross_derivs_max1_max2) const
    {
        if constexpr (detail::is_ddc_spline_builder_2d_v<BuilderOnPatch<Patch>>) {
            get_builder<Patch>()(
                    coeffs,
                    values,
                    derivs_min1,
                    derivs_max1,
                    derivs_min2,
                    derivs_max2,
                    cross_derivs_min1_min2,
                    cross_derivs_max1_min2,
                    cross_derivs_min1_max2,
                    cross_derivs_max1_max2);
        } else {
            get_builder<Patch>()(coeffs, values);
        }
    };

    template <class Patch>
    void apply_builder(
            typename MultipatchCoeffsDerivField::template TypeOnPatch<Patch> coeffs,
            typename MultipatchDerivField::template TypeOnPatch<Patch> function_and_deriv) const
    {
        using Builder = BuilderOnPatch<Patch>;
        if constexpr (detail::is_ddc_spline_builder_2d_v<Builder>) {
            using BasisSeq = ddc::to_type_seq_t<typename Traits<Patch>::coeff_idx_range_type>;
            SplineBuilderDerivField2D<
                    exec_space,
                    ddc::type_seq_element_t<0, BasisSeq>,
                    ddc::type_seq_element_t<1, BasisSeq>,
                    typename Patch::Grid1,
                    typename Patch::Grid2,
                    Builder::builder_type1::s_sbc_xmin,
                    Builder::builder_type1::s_sbc_xmax,
                    Builder::builder_type2::s_sbc_xmin,
                    Builder::builder_type2::s_sbc_xmax>
                    builder_applier(get_builder<Patch>());
            builder_applier(coeffs, function_and_deriv);
        } else {
            get_builder<Patch>()(coeffs, get_const_field(function_and_deriv.get_values_field()));
        }
    };
};

template <class... Patches, class... Builders>
struct InterpolationBuilderTraits<
        InterpolationBuilder2DCollection<ddc::TypeSeq<Patches...>, ddc::TypeSeq<Builders...>>>
{
private:
    using Builder
            = InterpolationBuilder2DCollection<ddc::TypeSeq<Patches...>, ddc::TypeSeq<Builders...>>;
    using memory_space = typename Builder::memory_space;

public:
    using data_type = typename Builder::data_type;

    using interpolation_idx_range_type = typename Builder::interpolation_idx_range_type;

    using coeff_idx_range_type = typename Builder::coeff_idx_range_type;

    static constexpr std::size_t rank()
    {
        return Builder::rank();
    }

    template <class MultipatchIdxRangeBatched>
    using batched_basis_idx_range_type =
            typename Builder::template batched_basis_idx_range_type<MultipatchIdxRangeBatched>;

    template <class MultipatchIdxRangeBatched>
    using batched_derivs_idx_range_type =
            typename Builder::template batched_derivs_idx_range_type<MultipatchIdxRangeBatched>;

    template <class MultipatchIdxRangeType>
    using FieldMemInterpolation
            = MultipatchFieldMem<data_type, MultipatchIdxRangeType, memory_space>;

    template <class MultipatchIdxRangeType>
    using FieldMemCoeff = MultipatchFieldMem<
            data_type,
            batched_basis_idx_range_type<MultipatchIdxRangeType>,
            memory_space>;

    template <class MultipatchIdxRangeType>
    using FieldMemDerivInterpolation = MultipatchFieldMem<
            data_type,
            batched_derivs_idx_range_type<MultipatchIdxRangeType>,
            memory_space>;
};
```


