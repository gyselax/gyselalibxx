

# Struct InterpolationEvaluator2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Evaluators... &gt;, PatchLocator, ExtrapolationRule &gt;::GridCoordProvider



[**ClassList**](annotated.md) **>** [**InterpolationEvaluator2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Evaluators... &gt;, PatchLocator, ExtrapolationRule &gt;**](classInterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Tyd0245b5be4db6de549c4015b188c4106.md) **>** [**GridCoordProvider**](structInterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Tc70659a7308b3bd18c954bafb2537ce4.md)



_A tool providing the default coordinates at which the interpolations are evaluated or differentiated: the coordinates of the grid points of the mesh on which the values are defined (ddc::coordinate(idx)). Must be public for functions on GPU._ 

* `#include <interpolation_evaluator_2d_collection.hpp>`





































## Public Functions

| Type | Name |
| ---: | :--- |
|  KOKKOS\_FUNCTION Coord&lt; CDim1, CDim2 &gt; | [**operator()**](#function-operator) (Idx&lt; GridTypes... &gt; const & idx) const<br>_Get the coordinate at the provided index._  |




























## Public Functions Documentation




### function operator() 

_Get the coordinate at the provided index._ 
```C++
template<class... GridTypes>
inline KOKKOS_FUNCTION Coord< CDim1, CDim2 > InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule >::GridCoordProvider::operator() (
    Idx< GridTypes... > const & idx
) const
```





**Parameters:**


* `idx` The index of the point. 



**Returns:**

The coordinate at the index. 





        

<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/interpolation/interpolation_evaluator_2d_collection.hpp`

