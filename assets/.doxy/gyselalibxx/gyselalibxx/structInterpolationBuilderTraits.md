

# Struct InterpolationBuilderTraits

**template &lt;class Builder&gt;**



[**ClassList**](annotated.md) **>** [**InterpolationBuilderTraits**](structInterpolationBuilderTraits.md)



_A traits struct for accessing type aliases of an interpolation builder._ [More...](#detailed-description)

* `#include <i_interpolation_builder.hpp>`

















## Public Types

| Type | Name |
| ---: | :--- |
| typedef FieldMem&lt; [**data\_type**](structInterpolationBuilderTraits.md#typedef-data_type), [**batched\_basis\_idx\_range\_type**](structInterpolationBuilderTraits.md#typedef-batched_basis_idx_range_type)&lt; IdxRangeType &gt;, memory\_space &gt; | [**FieldMemCoeff**](#typedef-fieldmemcoeff)  <br>_The type of the field where the interpolation coefficients are saved._  |
| typedef FieldMem&lt; [**data\_type**](structInterpolationBuilderTraits.md#typedef-data_type), [**batched\_derivs\_idx\_range\_type**](structInterpolationBuilderTraits.md#typedef-batched_derivs_idx_range_type)&lt; IdxRangeType &gt;, memory\_space &gt; | [**FieldMemDerivInterpolation**](#typedef-fieldmemderivinterpolation)  <br>_The type of the field containing the derivatives at a boundary of the interpolation mesh._  |
| typedef FieldMem&lt; [**data\_type**](structInterpolationBuilderTraits.md#typedef-data_type), IdxRangeType, memory\_space &gt; | [**FieldMemInterpolation**](#typedef-fieldmeminterpolation)  <br>_The type of the field containing the values to be interpolated._  |
| typedef typename Builder::template [**batched\_basis\_idx\_range\_type**](structInterpolationBuilderTraits.md#typedef-batched_basis_idx_range_type)&lt; IdxRangeBatchedInterpolation &gt; | [**batched\_basis\_idx\_range\_type**](#typedef-batched_basis_idx_range_type)  <br>_Batched domain with the interpolation grid(s) replaced by the basis grid(s)._  |
| typedef typename Builder::template [**batched\_derivs\_idx\_range\_type**](structInterpolationBuilderTraits.md#typedef-batched_derivs_idx_range_type)&lt; IdxRangeBatchedInterpolation &gt; | [**batched\_derivs\_idx\_range\_type**](#typedef-batched_derivs_idx_range_type)  <br>_Batched domain with the interpolation grid replaced by the deriv type._  |
| typedef typename Builder::coeff\_idx\_range\_type | [**coeff\_idx\_range\_type**](#typedef-coeff_idx_range_type)  <br>_The index range for the interpolation coefficients._  |
| typedef typename Builder::data\_type | [**data\_type**](#typedef-data_type)  <br>_The data type that the data is saved on._  |
| typedef typename Builder::interpolation\_idx\_range\_type | [**interpolation\_idx\_range\_type**](#typedef-interpolation_idx_range_type)  <br>_The ND index range for the interpolation mesh._  |






















## Public Static Functions

| Type | Name |
| ---: | :--- |
|  std::size\_t | [**rank**](#function-rank) () <br>_The number of interpolation dimensions._  |


























## Detailed Description


The primary template delegates to the builder's own type aliases, so any class that defines them directly (e.g. [**IdentityInterpolationBuilder**](classIdentityInterpolationBuilder.md)) satisfies the InterpolationBuilder concept without specialisation.


Specialise this struct to adapt external builders whose alias names differ from the convention (e.g. ddc::SplineBuilder).


Defines: Type aliases:
* [**data\_type**](structInterpolationBuilderTraits.md#typedef-data_type)
* [**interpolation\_idx\_range\_type**](structInterpolationBuilderTraits.md#typedef-interpolation_idx_range_type)
* [**coeff\_idx\_range\_type**](structInterpolationBuilderTraits.md#typedef-coeff_idx_range_type) Static functions:
* [**rank()**](structInterpolationBuilderTraits.md#function-rank) Type calculators:
* [**batched\_basis\_idx\_range\_type**](structInterpolationBuilderTraits.md#typedef-batched_basis_idx_range_type)
* [**batched\_derivs\_idx\_range\_type**](structInterpolationBuilderTraits.md#typedef-batched_derivs_idx_range_type) (1D builders only; not required by the concept)
* [**FieldMemInterpolation&lt;IdxRangeType&gt;**](structInterpolationBuilderTraits.md#typedef-fieldmeminterpolation)
* [**FieldMemCoeff&lt;IdxRangeType&gt;**](structInterpolationBuilderTraits.md#typedef-fieldmemcoeff)
* [**FieldMemDerivInterpolation&lt;IdxRangeType&gt;**](structInterpolationBuilderTraits.md#typedef-fieldmemderivinterpolation) (1D builders only; not required by the concept)




The field type calculators give the types of the fields passed to the builder (e.g. Field for a builder on a single index range, MultipatchField for a builder acting on several patches). Their template parameter IdxRangeType is the (possibly batched) index range on which the interpolation values are defined.




**Template parameters:**


* `Builder` The interpolation builder type. 




    
## Public Types Documentation




### typedef FieldMemCoeff 

_The type of the field where the interpolation coefficients are saved._ 
```C++
using InterpolationBuilderTraits< Builder >::FieldMemCoeff =  FieldMem<data_type, batched_basis_idx_range_type<IdxRangeType>, memory_space>;
```




<hr>



### typedef FieldMemDerivInterpolation 

_The type of the field containing the derivatives at a boundary of the interpolation mesh._ 
```C++
using InterpolationBuilderTraits< Builder >::FieldMemDerivInterpolation =  FieldMem<data_type, batched_derivs_idx_range_type<IdxRangeType>, memory_space>;
```




<hr>



### typedef FieldMemInterpolation 

_The type of the field containing the values to be interpolated._ 
```C++
using InterpolationBuilderTraits< Builder >::FieldMemInterpolation =  FieldMem<data_type, IdxRangeType, memory_space>;
```




<hr>



### typedef batched\_basis\_idx\_range\_type 

_Batched domain with the interpolation grid(s) replaced by the basis grid(s)._ 
```C++
using InterpolationBuilderTraits< Builder >::batched_basis_idx_range_type = 
            typename Builder::template batched_basis_idx_range_type<IdxRangeBatchedInterpolation>;
```




<hr>



### typedef batched\_derivs\_idx\_range\_type 

_Batched domain with the interpolation grid replaced by the deriv type._ 
```C++
using InterpolationBuilderTraits< Builder >::batched_derivs_idx_range_type = 
            typename Builder::template batched_derivs_idx_range_type<IdxRangeBatchedInterpolation>;
```




<hr>



### typedef coeff\_idx\_range\_type 

_The index range for the interpolation coefficients._ 
```C++
using InterpolationBuilderTraits< Builder >::coeff_idx_range_type =  typename Builder::coeff_idx_range_type;
```




<hr>



### typedef data\_type 

_The data type that the data is saved on._ 
```C++
using InterpolationBuilderTraits< Builder >::data_type =  typename Builder::data_type;
```




<hr>



### typedef interpolation\_idx\_range\_type 

_The ND index range for the interpolation mesh._ 
```C++
using InterpolationBuilderTraits< Builder >::interpolation_idx_range_type =  typename Builder::interpolation_idx_range_type;
```




<hr>
## Public Static Functions Documentation




### function rank 

_The number of interpolation dimensions._ 
```C++
static inline std::size_t InterpolationBuilderTraits::rank () 
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/interpolation/i_interpolation_builder.hpp`

