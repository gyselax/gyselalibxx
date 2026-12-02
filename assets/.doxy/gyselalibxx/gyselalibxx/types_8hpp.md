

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
| typedef DConstField&lt; IdxRange&lt; ddc::Deriv&lt; typename Patch::Dim1 &gt;, ddc::Deriv&lt; typename Patch::Dim2 &gt; &gt; &gt; | [**ConstDeriv12\_OnPatch\_2D**](#typedef-constderiv12_onpatch_2d)  <br>_A constant field of the derivatives_ \(\partial_1^(n)\partial_2^(m) f(x)\) _defined on the index ranges of valid n and m._ |
| typedef DConstField&lt; IdxRange&lt; ddc::Deriv&lt; typename Patch::Dim1 &gt;, typename Patch::Grid2 &gt; &gt; | [**ConstDeriv1\_OnPatch\_2D**](#typedef-constderiv1_onpatch_2d)  <br>_A constant field of the n-th derivatives in the direction of_ [_**Patch**_](structPatch.md) _'s first logical grid defined on the index range of n and the_[_**Patch**_](structPatch.md) _'s second logical grid._ |
| typedef DConstField&lt; IdxRange&lt; typename Patch::Grid1, ddc::Deriv&lt; typename Patch::Dim2 &gt; &gt; &gt; | [**ConstDeriv2\_OnPatch\_2D**](#typedef-constderiv2_onpatch_2d)  <br>_A constant field of the n-th derivatives in the direction of_ [_**Patch**_](structPatch.md) _'s second logical grid defined on the index range of n and the_[_**Patch**_](structPatch.md) _'s first logical grid._ |
| typedef DField&lt; typename Patch::IdxRange12 &gt; | [**DFieldOnPatch**](#typedef-dfieldonpatch)  <br>_A Field of doubles defined on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._ |
| typedef host\_t&lt; DFieldOnPatch&lt; [**Patch**](structPatch.md) &gt; &gt; | [**DFieldOnPatch\_host**](#typedef-dfieldonpatch_host)  <br>_A Field of doubles defined on host on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._ |
| typedef VectorConstField&lt; double, typename Patch::IdxRange12, VectorIndexSet&lt; typename Patch::Dim1, typename Patch::Dim2 &gt; &gt; | [**DVectorConstFieldOnPatch**](#typedef-dvectorconstfieldonpatch)  <br>_A ConstVectorField of doubles defined on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._ |
| typedef [**VectorFieldMem**](classVectorFieldMem.md)&lt; double, typename Patch::IdxRange12, VectorIndexSet&lt; typename Patch::Dim1, typename Patch::Dim2 &gt; &gt; | [**DVectorFieldMemOnPatch**](#typedef-dvectorfieldmemonpatch)  <br>_A_ [_**VectorFieldMem**_](classVectorFieldMem.md) _of doubles defined on the_[_**Patch**_](structPatch.md) _'s 2D logical domain._ |
| typedef [**VectorField**](classVectorField.md)&lt; double, typename Patch::IdxRange12, VectorIndexSet&lt; typename Patch::Dim1, typename Patch::Dim2 &gt; &gt; | [**DVectorFieldOnPatch**](#typedef-dvectorfieldonpatch)  <br>_A_ [_**VectorField**_](classVectorField.md) _of doubles defined on the_[_**Patch**_](structPatch.md) _'s 2D logical domain._ |
| typedef DerivConstField&lt; double, IdxRange&lt; ddc::Deriv&lt; typename Patch::Dim1 &gt;, typename Patch::Grid1, ddc::Deriv&lt; typename Patch::Dim2 &gt;, typename Patch::Grid2 &gt; &gt; | [**DerivConstFieldOnPatch**](#typedef-derivconstfieldonpatch)  <br>_A field with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y)._ |
| typedef host\_t&lt; DerivConstFieldOnPatch&lt; [**Patch**](structPatch.md) &gt; &gt; | [**DerivConstFieldOnPatch\_host**](#typedef-derivconstfieldonpatch_host)  <br>_A field with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y). Defined on host._ |
| typedef [**DerivFieldMem**](classDerivFieldMem.md)&lt; double, IdxRange&lt; ddc::Deriv&lt; typename Patch::Dim1 &gt;, typename Patch::Grid1, ddc::Deriv&lt; typename Patch::Dim2 &gt;, typename Patch::Grid2 &gt;, 1 &gt; | [**DerivFieldMemOnPatch**](#typedef-derivfieldmemonpatch)  <br>_A field memory with derivatives containing the function values on the 2D grid, the first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y)._ |
| typedef host\_t&lt; DerivFieldMemOnPatch&lt; [**Patch**](structPatch.md) &gt; &gt; | [**DerivFieldMemOnPatch\_host**](#typedef-derivfieldmemonpatch_host)  <br>_A field memory with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y). Defined on host._ |
| typedef [**DerivField**](classDerivField.md)&lt; double, IdxRange&lt; ddc::Deriv&lt; typename Patch::Dim1 &gt;, typename Patch::Grid1, ddc::Deriv&lt; typename Patch::Dim2 &gt;, typename Patch::Grid2 &gt; &gt; | [**DerivFieldOnPatch**](#typedef-derivfieldonpatch)  <br>_A field with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y)._ |
| typedef host\_t&lt; DerivFieldOnPatch&lt; [**Patch**](structPatch.md) &gt; &gt; | [**DerivFieldOnPatch\_host**](#typedef-derivfieldonpatch_host)  <br>_A field with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y). Defined on host._ |
| typedef typename Patch::Grid1 | [**Grid1OnPatch**](#typedef-grid1onpatch)  <br>_The grid on the first of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._ |
| typedef typename Patch::Grid2 | [**Grid2OnPatch**](#typedef-grid2onpatch)  <br>_The grid on the second of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._ |
| typedef typename Patch::Idx1 | [**Idx1OnPatch**](#typedef-idx1onpatch)  <br>_An index for the grid on the first of the_ [_**Patch**_](structPatch.md) _'s logical dimensions._ |
| typedef typename Patch::IdxRange1 | [**IdxRange1OnPatch**](#typedef-idxrange1onpatch)  <br>_An index range over the grids on the first_ [_**Patch**_](structPatch.md) _'s 1D logical domain._ |
| typedef IdxRangeSlice&lt; typename Patch::Grid1 &gt; | [**IdxRange1SliceOnPatch**](#typedef-idxrange1sliceonpatch)  <br>_An index range slice over the grids on the first_ [_**Patch**_](structPatch.md) _'s 1D logical domain._ |
| typedef IdxRangeSlice&lt; typename Patch::Grid2 &gt; | [**IdxRange2SliceOnPatch**](#typedef-idxrange2sliceonpatch)  <br>_An index range slice over the grids on the second_ [_**Patch**_](structPatch.md) _'s 1D logical domain._ |
| typedef typename Patch::IdxRangeBS12 | [**IdxRangeBSOnPatch**](#typedef-idxrangebsonpatch)  <br>_An index range over the B-splines on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._ |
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



### typedef ConstDeriv12\_OnPatch\_2D 

_A constant field of the derivatives_ \(\partial_1^(n)\partial_2^(m) f(x)\) _defined on the index ranges of valid n and m._
```C++
using ConstDeriv12_OnPatch_2D =  DConstField<IdxRange<ddc::Deriv<typename Patch::Dim1>, ddc::Deriv<typename Patch::Dim2>>>;
```




<hr>



### typedef ConstDeriv1\_OnPatch\_2D 

_A constant field of the n-th derivatives in the direction of_ [_**Patch**_](structPatch.md) _'s first logical grid defined on the index range of n and the_[_**Patch**_](structPatch.md) _'s second logical grid._
```C++
using ConstDeriv1_OnPatch_2D =  DConstField<IdxRange<ddc::Deriv<typename Patch::Dim1>, typename Patch::Grid2>>;
```




<hr>



### typedef ConstDeriv2\_OnPatch\_2D 

_A constant field of the n-th derivatives in the direction of_ [_**Patch**_](structPatch.md) _'s second logical grid defined on the index range of n and the_[_**Patch**_](structPatch.md) _'s first logical grid._
```C++
using ConstDeriv2_OnPatch_2D =  DConstField<IdxRange<typename Patch::Grid1, ddc::Deriv<typename Patch::Dim2>>>;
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



### typedef DVectorConstFieldOnPatch 

_A ConstVectorField of doubles defined on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._
```C++
using DVectorConstFieldOnPatch =  VectorConstField<
        double,
        typename Patch::IdxRange12,
        VectorIndexSet<typename Patch::Dim1, typename Patch::Dim2>>;
```




<hr>



### typedef DVectorFieldMemOnPatch 

_A_ [_**VectorFieldMem**_](classVectorFieldMem.md) _of doubles defined on the_[_**Patch**_](structPatch.md) _'s 2D logical domain._
```C++
using DVectorFieldMemOnPatch =  VectorFieldMem<
        double,
        typename Patch::IdxRange12,
        VectorIndexSet<typename Patch::Dim1, typename Patch::Dim2>>;
```




<hr>



### typedef DVectorFieldOnPatch 

_A_ [_**VectorField**_](classVectorField.md) _of doubles defined on the_[_**Patch**_](structPatch.md) _'s 2D logical domain._
```C++
using DVectorFieldOnPatch =  VectorField<
        double,
        typename Patch::IdxRange12,
        VectorIndexSet<typename Patch::Dim1, typename Patch::Dim2>>;
```




<hr>



### typedef DerivConstFieldOnPatch 

_A field with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y)._
```C++
using DerivConstFieldOnPatch =  DerivConstField<
        double,
        IdxRange<
                ddc::Deriv<typename Patch::Dim1>,
                typename Patch::Grid1,
                ddc::Deriv<typename Patch::Dim2>,
                typename Patch::Grid2>>;
```




<hr>



### typedef DerivConstFieldOnPatch\_host 

_A field with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y). Defined on host._
```C++
using DerivConstFieldOnPatch_host =  host_t<DerivConstFieldOnPatch<Patch>>;
```




<hr>



### typedef DerivFieldMemOnPatch 

_A field memory with derivatives containing the function values on the 2D grid, the first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y)._
```C++
using DerivFieldMemOnPatch =  DerivFieldMem<
        double,
        IdxRange<
                ddc::Deriv<typename Patch::Dim1>,
                typename Patch::Grid1,
                ddc::Deriv<typename Patch::Dim2>,
                typename Patch::Grid2>,
        1>;
```




<hr>



### typedef DerivFieldMemOnPatch\_host 

_A field memory with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y). Defined on host._
```C++
using DerivFieldMemOnPatch_host =  host_t<DerivFieldMemOnPatch<Patch>>;
```




<hr>



### typedef DerivFieldOnPatch 

_A field with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y)._
```C++
using DerivFieldOnPatch =  DerivField<
        double,
        IdxRange<
                ddc::Deriv<typename Patch::Dim1>,
                typename Patch::Grid1,
                ddc::Deriv<typename Patch::Dim2>,
                typename Patch::Grid2>>;
```




<hr>



### typedef DerivFieldOnPatch\_host 

_A field with derivatives containing the function values on the 2D grid, and first derivatives on the boundaries of the 2D grid and the cross-derivatives on the corner of the 2D grid for the 2D grid defined on the given_ [_**Patch**_](structPatch.md) _. The data are stored on an index range on (dx, x, dy, y) for a grid on (x,y). Defined on host._
```C++
using DerivFieldOnPatch_host =  host_t<DerivFieldOnPatch<Patch>>;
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



### typedef IdxRangeOnPatch 

_An index range over the grids on the_ [_**Patch**_](structPatch.md) _'s 2D logical domain._
```C++
using IdxRangeOnPatch =  typename Patch::IdxRange12;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/data_types/types.hpp`

