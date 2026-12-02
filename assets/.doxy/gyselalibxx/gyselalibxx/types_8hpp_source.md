

# File types.hpp

[**File List**](files.md) **>** [**data\_types**](dir_2cbcac1ff0802c0a6551cceb4db325f2.md) **>** [**types.hpp**](types_8hpp.md)

[Go to the documentation of this file](types_8hpp.md)


```C++
// SPDX-License-Identifier: MIT
#pragma once

#include <ddc/kernels/splines.hpp>

#include "ddc_aliases.hpp"
#include "ddc_helper.hpp"
#include "derivative_field.hpp"
#include "derivative_field_mem.hpp"
#include "vector_field.hpp"
#include "vector_field_mem.hpp"
#include "vector_index_tools.hpp"

/*
    List of aliases useful to store data in MultipatchType or MultipatchFieldOf.
    Fields and vector fields on each patch should rather be stored using the aliases
    MultipatchField, MultipatchFieldMem, MultipatchVectorField, MultipatchVectorFieldMem, etc.
    with a MultipatchType of the index range aliases below.
*/


// GRIDS -----------------------------------------------------------------------------------------

template <class Patch>
using Grid1OnPatch = typename Patch::Grid1;

template <class Patch>
using Grid2OnPatch = typename Patch::Grid2;


// FIELDS ----------------------------------------------------------------------------------------

// --- ON DEVICE ---
template <class Patch>
using DFieldOnPatch = DField<typename Patch::IdxRange12>;


// --- ON HOST ---
template <class Patch>
using DFieldOnPatch_host = host_t<DFieldOnPatch<Patch>>;


// IDX, IDXRANGE ---------------------------------------------------------------------------------

template <class Patch>
using IdxRangeOnPatch = typename Patch::IdxRange12;

template <class Patch>
using IdxRange1OnPatch = typename Patch::IdxRange1;

template <class Patch>
using Idx1OnPatch = typename Patch::Idx1;

template <class Patch>
using IdxRangeBSOnPatch = typename Patch::IdxRangeBS12;

template <class Patch>
using IdxRangeDerivOnPatch = IdxRange<
        ddc::Deriv<typename Patch::Dim1>,
        typename Patch::Grid1,
        ddc::Deriv<typename Patch::Dim2>,
        typename Patch::Grid2>;

template <class Patch>
using IdxRangeDeriv1Grid2OnPatch
        = IdxRange<ddc::Deriv<typename Patch::Dim1>, typename Patch::Grid2>;

template <class Patch>
using IdxRangeGrid1Deriv2OnPatch
        = IdxRange<typename Patch::Grid1, ddc::Deriv<typename Patch::Dim2>>;

template <class Patch>
using IdxRangeDeriv12OnPatch
        = IdxRange<ddc::Deriv<typename Patch::Dim1>, ddc::Deriv<typename Patch::Dim2>>;


// INDEX RANGE SLICES ----------------------------------------------------------------------------

template <class Patch>
using IdxRange1SliceOnPatch = IdxRangeSlice<typename Patch::Grid1>;

template <class Patch>
using IdxRange2SliceOnPatch = IdxRangeSlice<typename Patch::Grid2>;


// SPLINES ---------------------------------------------------------------------------------------

template <class Patch>
using BSplines1OnPatch = typename Patch::BSplines1;

template <class Patch>
using BSplines2OnPatch = typename Patch::BSplines2;


// FIELDS WITH DERIVATIVES -----------------------------------------------------------------------

template <class Patch>
using DerivFieldOnPatch = DerivField<double, IdxRangeDerivOnPatch<Patch>>;
```


