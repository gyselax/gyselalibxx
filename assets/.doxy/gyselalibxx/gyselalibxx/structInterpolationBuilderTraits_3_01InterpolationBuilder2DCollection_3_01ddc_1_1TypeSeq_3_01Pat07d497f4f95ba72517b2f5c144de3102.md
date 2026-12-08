

# Struct InterpolationBuilderTraits&lt; InterpolationBuilder2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Builders... &gt; &gt; &gt;

**template &lt;class... Patches, class... Builders&gt;**



[**ClassList**](annotated.md) **>** [**InterpolationBuilderTraits&lt; InterpolationBuilder2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Builders... &gt; &gt; &gt;**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md)



_Specialisation of_ [_**InterpolationBuilderTraits**_](structInterpolationBuilderTraits.md) _for_[_**InterpolationBuilder2DCollection**_](classInterpolationBuilder2DCollection.md) _._[More...](#detailed-description)

* `#include <interpolation_builder_2d_collection.hpp>`

















## Public Types

| Type | Name |
| ---: | :--- |
| typedef MultipatchFieldMem&lt; [**data\_type**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md#typedef-data_type), [**batched\_basis\_idx\_range\_type**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md#typedef-batched_basis_idx_range_type)&lt; MultipatchIdxRangeType &gt;, memory\_space &gt; | [**FieldMemCoeff**](#typedef-fieldmemcoeff)  <br>_The MultipatchField type where the interpolation coefficients of each patch are saved._  |
| typedef MultipatchFieldMem&lt; [**data\_type**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md#typedef-data_type), [**batched\_derivs\_idx\_range\_type**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md#typedef-batched_derivs_idx_range_type)&lt; MultipatchIdxRangeType &gt;, memory\_space &gt; | [**FieldMemDerivInterpolation**](#typedef-fieldmemderivinterpolation)  <br>_The MultipatchField type containing the derivatives at the boundaries of each patch._  |
| typedef MultipatchFieldMem&lt; [**data\_type**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md#typedef-data_type), MultipatchIdxRangeType, memory\_space &gt; | [**FieldMemInterpolation**](#typedef-fieldmeminterpolation)  <br>_The MultipatchField type containing the values to be interpolated on each patch._  |
| typedef typename Builder::template [**batched\_basis\_idx\_range\_type**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md#typedef-batched_basis_idx_range_type)&lt; MultipatchIdxRangeBatched &gt; | [**batched\_basis\_idx\_range\_type**](#typedef-batched_basis_idx_range_type)  <br>_Multi-patch batched domain with the interpolation grids replaced by the basis grids._  |
| typedef typename Builder::template [**batched\_derivs\_idx\_range\_type**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md#typedef-batched_derivs_idx_range_type)&lt; MultipatchIdxRangeBatched &gt; | [**batched\_derivs\_idx\_range\_type**](#typedef-batched_derivs_idx_range_type)  <br>_Multi-patch batched domain with the interpolation grids replaced by deriv types._  |
| typedef typename [**Builder::coeff\_idx\_range\_type**](classInterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Type8e3f4e34d093a5390cc74d679af413db.md#typedef-coeff_idx_range_type) | [**coeff\_idx\_range\_type**](#typedef-coeff_idx_range_type)  <br>_The MultipatchType of the index ranges of the interpolation coefficients._  |
| typedef typename [**Builder::data\_type**](classInterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Type8e3f4e34d093a5390cc74d679af413db.md#typedef-data_type) | [**data\_type**](#typedef-data_type)  <br>_The data type that the data is saved on._  |
| typedef typename [**Builder::interpolation\_idx\_range\_type**](classInterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Type8e3f4e34d093a5390cc74d679af413db.md#typedef-interpolation_idx_range_type) | [**interpolation\_idx\_range\_type**](#typedef-interpolation_idx_range_type)  <br>_The MultipatchType of the index ranges of the interpolation meshes._  |






















## Public Static Functions

| Type | Name |
| ---: | :--- |
|  std::size\_t | [**rank**](#function-rank) () <br>_The number of interpolation dimensions._  |


























## Detailed Description


The index ranges are MultipatchType objects containing an index range on each patch and the field types ([**FieldMemInterpolation**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md#typedef-fieldmeminterpolation), [**FieldMemCoeff**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md#typedef-fieldmemcoeff) and [**FieldMemDerivInterpolation**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md#typedef-fieldmemderivinterpolation)) are MultipatchFieldMem objects containing a field mem on each patch. This allows [**InterpolationBuilder2DCollection**](classInterpolationBuilder2DCollection.md) to be used as a concepts::InterpolationBuilder.




**Template parameters:**


* `Patches` The patches. 
* `Builders` The 2D interpolation builders on each patch, in the same order as the patches. 




    
## Public Types Documentation




### typedef FieldMemCoeff 

_The MultipatchField type where the interpolation coefficients of each patch are saved._ 
```C++
using InterpolationBuilderTraits< InterpolationBuilder2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Builders... > > >::FieldMemCoeff =  MultipatchFieldMem<
            data_type,
            batched_basis_idx_range_type<MultipatchIdxRangeType>,
            memory_space>;
```




<hr>



### typedef FieldMemDerivInterpolation 

_The MultipatchField type containing the derivatives at the boundaries of each patch._ 
```C++
using InterpolationBuilderTraits< InterpolationBuilder2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Builders... > > >::FieldMemDerivInterpolation =  MultipatchFieldMem<
            data_type,
            batched_derivs_idx_range_type<MultipatchIdxRangeType>,
            memory_space>;
```




<hr>



### typedef FieldMemInterpolation 

_The MultipatchField type containing the values to be interpolated on each patch._ 
```C++
using InterpolationBuilderTraits< InterpolationBuilder2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Builders... > > >::FieldMemInterpolation =  MultipatchFieldMem<data_type, MultipatchIdxRangeType, memory_space>;
```




<hr>



### typedef batched\_basis\_idx\_range\_type 

_Multi-patch batched domain with the interpolation grids replaced by the basis grids._ 
```C++
using InterpolationBuilderTraits< InterpolationBuilder2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Builders... > > >::batched_basis_idx_range_type = 
            typename Builder::template batched_basis_idx_range_type<MultipatchIdxRangeBatched>;
```




<hr>



### typedef batched\_derivs\_idx\_range\_type 

_Multi-patch batched domain with the interpolation grids replaced by deriv types._ 
```C++
using InterpolationBuilderTraits< InterpolationBuilder2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Builders... > > >::batched_derivs_idx_range_type = 
            typename Builder::template batched_derivs_idx_range_type<MultipatchIdxRangeBatched>;
```




<hr>



### typedef coeff\_idx\_range\_type 

_The MultipatchType of the index ranges of the interpolation coefficients._ 
```C++
using InterpolationBuilderTraits< InterpolationBuilder2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Builders... > > >::coeff_idx_range_type =  typename Builder::coeff_idx_range_type;
```




<hr>



### typedef data\_type 

_The data type that the data is saved on._ 
```C++
using InterpolationBuilderTraits< InterpolationBuilder2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Builders... > > >::data_type =  typename Builder::data_type;
```




<hr>



### typedef interpolation\_idx\_range\_type 

_The MultipatchType of the index ranges of the interpolation meshes._ 
```C++
using InterpolationBuilderTraits< InterpolationBuilder2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Builders... > > >::interpolation_idx_range_type =  typename Builder::interpolation_idx_range_type;
```




<hr>
## Public Static Functions Documentation




### function rank 

_The number of interpolation dimensions._ 
```C++
static inline std::size_t InterpolationBuilderTraits< InterpolationBuilder2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Builders... > > >::rank () 
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/interpolation/interpolation_builder_2d_collection.hpp`

