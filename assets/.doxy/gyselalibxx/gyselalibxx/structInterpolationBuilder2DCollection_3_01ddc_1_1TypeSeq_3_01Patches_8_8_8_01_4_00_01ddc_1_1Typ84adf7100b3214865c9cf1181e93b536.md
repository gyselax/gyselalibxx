

# Struct InterpolationBuilder2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Builders... &gt; &gt;::BindMultipatchIdxRange

**template &lt;template&lt; class [**Patch**](structPatch.md), class IdxRangeType &gt; class OnPatch, class MultipatchIdxRangeBatched&gt;**



[**ClassList**](annotated.md) **>** [**BindMultipatchIdxRange**](structInterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Typ84adf7100b3214865c9cf1181e93b536.md)



_A structure to bind a MultipatchType to a per-patch index range transformation._ 


















## Public Types

| Type | Name |
| ---: | :--- |
| typedef OnPatch&lt; [**Patch**](structPatch.md), typename MultipatchIdxRangeBatched::template TypeOnPatch&lt; [**Patch**](structPatch.md) &gt; &gt; | [**type**](#typedef-type)  <br>_The transformed index range on a specific patch._  |
















































## Public Types Documentation




### typedef type 

_The transformed index range on a specific patch._ 
```C++
using InterpolationBuilder2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Builders... > >::BindMultipatchIdxRange< OnPatch, MultipatchIdxRangeBatched >::type =  OnPatch<Patch, typename MultipatchIdxRangeBatched::template TypeOnPatch<Patch>>;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/interpolation/interpolation_builder_2d_collection.hpp`

