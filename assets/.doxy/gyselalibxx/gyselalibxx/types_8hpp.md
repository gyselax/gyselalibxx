

# File types.hpp



[**FileList**](files.md) **>** [**data\_types**](dir_2cbcac1ff0802c0a6551cceb4db325f2.md) **>** [**types.hpp**](types_8hpp.md)

[Go to the source code of this file](types_8hpp_source.md)



* `#include <ddc/kernels/splines.hpp>`
* `#include "ddc_aliases.hpp"`
* `#include "ddc_helper.hpp"`
* `#include "derivative_field.hpp"`
* `#include "derivative_field_mem.hpp"`
* `#include "vector_field.hpp"`
* `#include "vector_field_mem.hpp"`
* `#include "vector_index_tools.hpp"`

















## Public Types

| Type | Name |
| ---: | :--- |
| typedef typename Patch::BSplines1 | [**BSplines1OnPatch**](#typedef-bsplines1onpatch)  <br>_The BSplines dimension on the first of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._ |
| typedef typename Patch::BSplines2 | [**BSplines2OnPatch**](#typedef-bsplines2onpatch)  <br>_The BSplines dimension on the second of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._ |
| typedef DField&lt; typename Patch::IdxRange12 &gt; | [**DFieldOnPatch**](#typedef-dfieldonpatch)  <br>_A Field of doubles defined on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._ |
| typedef host\_t&lt; DFieldOnPatch&lt; [**Patch**](structPatch.md) &gt; &gt; | [**DFieldOnPatch\_host**](#typedef-dfieldonpatch_host)  <br>_A Field of doubles defined on host on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._ |
| typedef [**DerivField**](classDerivField.md)&lt; double, IdxRangeDerivOnPatch&lt; [**Patch**](structPatch.md) &gt; &gt; | [**DerivFieldOnPatch**](#typedef-derivfieldonpatch)  <br>_A field with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y)._ |
| typedef typename Patch::Grid1 | [**Grid1OnPatch**](#typedef-grid1onpatch)  <br>_The grid on the first of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._ |
| typedef typename Patch::Grid2 | [**Grid2OnPatch**](#typedef-grid2onpatch)  <br>_The grid on the second of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._ |
| typedef typename Patch::Idx1 | [**Idx1OnPatch**](#typedef-idx1onpatch)  <br>_An index for the grid on the first of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._ |
| typedef typename Patch::IdxRange1 | [**IdxRange1OnPatch**](#typedef-idxrange1onpatch)  <br>_An index range over the grids on the first_ [_**Patch**_](structPatch.md) _'s 1D logical domain._ |
| typedef IdxRangeSlice&lt; typename Patch::Grid1 &gt; | [**IdxRange1SliceOnPatch**](#typedef-idxrange1sliceonpatch)  <br>_An index range slice over the grids on the first_ [_**Patch**_](structPatch.md) _'s 1D logical domain._ |
| typedef IdxRangeSlice&lt; typename Patch::Grid2 &gt; | [**IdxRange2SliceOnPatch**](#typedef-idxrange2sliceonpatch)  <br>_An index range slice over the grids on the second_ [_**Patch**_](structPatch.md) _'s 1D logical domain._ |
| typedef typename Patch::IdxRangeBS12 | [**IdxRangeBSOnPatch**](#typedef-idxrangebsonpatch)  <br>_An index range over the B-splines on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._ |
| typedef IdxRange&lt; ddc::Deriv&lt; typename Patch::Dim1 &gt;, ddc::Deriv&lt; typename Patch::Dim2 &gt; &gt; | [**IdxRangeDeriv12OnPatch**](#typedef-idxrangederiv12onpatch)  <br>_An index range over the derivatives along both of the_ [_**Patch**_](structPatch.md) _'s logical dimensions (e.g. for the cross-derivatives)._ |
| typedef IdxRange&lt; ddc::Deriv&lt; typename Patch::Dim1 &gt;, typename Patch::Grid2 &gt; | [**IdxRangeDeriv1Grid2OnPatch**](#typedef-idxrangederiv1grid2onpatch)  <br>_An index range over the derivatives along the_ [_**Patch**_](structPatch.md) _'s first logical dimension and the grid on the_[_**Patch**_](structPatch.md) _'s second logical dimension._ |
| typedef IdxRange&lt; ddc::Deriv&lt; typename Patch::Dim1 &gt;, typename Patch::Grid1, ddc::Deriv&lt; typename Patch::Dim2 &gt;, typename Patch::Grid2 &gt; | [**IdxRangeDerivOnPatch**](#typedef-idxrangederivonpatch)  <br>_The index range on (dx, x, dy, y) on which a_ [_**DerivField**_](classDerivField.md) _is defined for the grids on the_[_**Patch**_](structPatch.md) _'s 2D logical domain._ |
| typedef IdxRange&lt; typename Patch::Grid1, ddc::Deriv&lt; typename Patch::Dim2 &gt; &gt; | [**IdxRangeGrid1Deriv2OnPatch**](#typedef-idxrangegrid1deriv2onpatch)  <br>_An index range over the grid on the_ [_**Patch**_](structPatch.md) _'s first logical dimension and the derivatives along the_[_**Patch**_](structPatch.md) _'s second logical dimension._ |
| typedef typename Patch::IdxRange12 | [**IdxRangeOnPatch**](#typedef-idxrangeonpatch)  <br>_An index range over the grids on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._ |
















































## Public Types Documentation




### typedef BSplines1OnPatch 

_The BSplines dimension on the first of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._
```C++
using BSplines1OnPatch =  typename Patch::BSplines1;
```




<hr>



### typedef BSplines2OnPatch 

_The BSplines dimension on the second of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._
```C++
using BSplines2OnPatch =  typename Patch::BSplines2;
```




<hr>



### typedef DFieldOnPatch 

_A Field of doubles defined on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._
```C++
using DFieldOnPatch =  DField<typename Patch::IdxRange12>;
```




<hr>



### typedef DFieldOnPatch\_host 

_A Field of doubles defined on host on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._
```C++
using DFieldOnPatch_host =  host_t<DFieldOnPatch<Patch>>;
```




<hr>



### typedef DerivFieldOnPatch 

_A field with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y)._
```C++
using DerivFieldOnPatch =  DerivField<double, IdxRangeDerivOnPatch<Patch>>;
```




<hr>



### typedef Grid1OnPatch 

_The grid on the first of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._
```C++
using Grid1OnPatch =  typename Patch::Grid1;
```




<hr>



### typedef Grid2OnPatch 

_The grid on the second of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._
```C++
using Grid2OnPatch =  typename Patch::Grid2;
```




<hr>



### typedef Idx1OnPatch 

_An index for the grid on the first of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._
```C++
using Idx1OnPatch =  typename Patch::Idx1;
```




<hr>



### typedef IdxRange1OnPatch 

_An index range over the grids on the first_ [_**Patch**_](structPatch.md) _'s 1D logical domain._
```C++
using IdxRange1OnPatch =  typename Patch::IdxRange1;
```




<hr>



### typedef IdxRange1SliceOnPatch 

_An index range slice over the grids on the first_ [_**Patch**_](structPatch.md) _'s 1D logical domain._
```C++
using IdxRange1SliceOnPatch =  IdxRangeSlice<typename Patch::Grid1>;
```




<hr>



### typedef IdxRange2SliceOnPatch 

_An index range slice over the grids on the second_ [_**Patch**_](structPatch.md) _'s 1D logical domain._
```C++
using IdxRange2SliceOnPatch =  IdxRangeSlice<typename Patch::Grid2>;
```




<hr>



### typedef IdxRangeBSOnPatch 

_An index range over the B-splines on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._
```C++
using IdxRangeBSOnPatch =  typename Patch::IdxRangeBS12;
```




<hr>



### typedef IdxRangeDeriv12OnPatch 

_An index range over the derivatives along both of the_ [_**Patch**_](structPatch.md) _'s logical dimensions (e.g. for the cross-derivatives)._
```C++
using IdxRangeDeriv12OnPatch =  IdxRange<ddc::Deriv<typename Patch::Dim1>, ddc::Deriv<typename Patch::Dim2>>;
```




<hr>



### typedef IdxRangeDeriv1Grid2OnPatch 

_An index range over the derivatives along the_ [_**Patch**_](structPatch.md) _'s first logical dimension and the grid on the_[_**Patch**_](structPatch.md) _'s second logical dimension._
```C++
using IdxRangeDeriv1Grid2OnPatch =  IdxRange<ddc::Deriv<typename Patch::Dim1>, typename Patch::Grid2>;
```




<hr>



### typedef IdxRangeDerivOnPatch 

_The index range on (dx, x, dy, y) on which a_ [_**DerivField**_](classDerivField.md) _is defined for the grids on the_[_**Patch**_](structPatch.md) _'s 2D logical domain._
```C++
using IdxRangeDerivOnPatch =  IdxRange<
        ddc::Deriv<typename Patch::Dim1>,
        typename Patch::Grid1,
        ddc::Deriv<typename Patch::Dim2>,
        typename Patch::Grid2>;
```




<hr>



### typedef IdxRangeGrid1Deriv2OnPatch 

_An index range over the grid on the_ [_**Patch**_](structPatch.md) _'s first logical dimension and the derivatives along the_[_**Patch**_](structPatch.md) _'s second logical dimension._
```C++
using IdxRangeGrid1Deriv2OnPatch =  IdxRange<typename Patch::Grid1, ddc::Deriv<typename Patch::Dim2>>;
```




<hr>



### typedef IdxRangeOnPatch 

_An index range over the grids on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._
```C++
using IdxRangeOnPatch =  typename Patch::IdxRange12;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/data_types/types.hpp`

