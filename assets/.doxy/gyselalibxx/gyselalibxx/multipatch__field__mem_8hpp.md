

# File multipatch\_field\_mem.hpp



[**FileList**](files.md) **>** [**data\_types**](dir_2cbcac1ff0802c0a6551cceb4db325f2.md) **>** [**multipatch\_field\_mem.hpp**](multipatch__field__mem_8hpp.md)

[Go to the source code of this file](multipatch__field__mem_8hpp_source.md)



* `#include "derivative_field_mem.hpp"`
* `#include "multipatch_field.hpp"`
* `#include "multipatch_type.hpp"`
* `#include "vector_field_mem.hpp"`

















## Public Types

| Type | Name |
| ---: | :--- |
| typedef MultipatchDerivFieldMem&lt; double, MultipatchIdxRange, NDerivs, MemorySpace &gt; | [**MultipatchDDerivFieldMem**](#typedef-multipatchdderivfieldmem)  <br>_A class to store a_ [_**DerivFieldMem**_](classDerivFieldMem.md) _of doubles on each patch. See MultipatchDerivFieldMem._ |
| typedef MultipatchFieldMem&lt; double, MultipatchIdxRange, MemorySpace &gt; | [**MultipatchDFieldMem**](#typedef-multipatchdfieldmem)  <br>_A class to store a FieldMem of doubles on each patch. See MultipatchFieldMem._  |
| typedef MultipatchVectorFieldMem&lt; double, MultipatchIdxRange, VectorIndexSetType, MemorySpace &gt; | [**MultipatchDVectorFieldMem**](#typedef-multipatchdvectorfieldmem)  <br>_A class to store a_ [_**VectorFieldMem**_](classVectorFieldMem.md) _of doubles on each patch. See MultipatchVectorFieldMem._ |
| typedef typename detail:: MultipatchDerivFieldMemFromIdxRange&lt; ElementType, MultipatchIdxRange, NDerivs, MemorySpace &gt;:: type | [**MultipatchDerivFieldMem**](#typedef-multipatchderivfieldmem)  <br>_A class to store a_ [_**DerivFieldMem**_](classDerivFieldMem.md) _on each patch._ |
| typedef typename detail:: MultipatchFieldMemFromIdxRange&lt; ElementType, MultipatchIdxRange, MemorySpace &gt;::type | [**MultipatchFieldMem**](#typedef-multipatchfieldmem)  <br>_A class to store a FieldMem on each patch._  |
| typedef detail::MultipatchFieldMem&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; T&lt; Patches &gt;... &gt; &gt; | [**MultipatchFieldMemOf**](#typedef-multipatchfieldmemof)  <br>_A class to store field memory block objects on patches._  |
| typedef typename detail::MultipatchVectorFieldMemFromIdxRange&lt; ElementType, MultipatchIdxRange, VectorIndexSetType, MemorySpace &gt;::type | [**MultipatchVectorFieldMem**](#typedef-multipatchvectorfieldmem)  <br>_A class to store a_ [_**VectorFieldMem**_](classVectorFieldMem.md) _on each patch._ |




## Public Attributes

| Type | Name |
| ---: | :--- |
|  bool | [**enable\_multipatch\_field\_mem**](#variable-enable_multipatch_field_mem)   = `false`<br> |
|  bool | [**is\_multipatch\_field\_mem\_v**](#variable-is_multipatch_field_mem_v)   = `enable\_multipatch\_field\_mem&lt;std::remove\_const\_t&lt;std::remove\_reference\_t&lt;T&gt;&gt;&gt;`<br> |












































## Public Types Documentation




### typedef MultipatchDDerivFieldMem 

_A class to store a_ [_**DerivFieldMem**_](classDerivFieldMem.md) _of doubles on each patch. See MultipatchDerivFieldMem._
```C++
using MultipatchDDerivFieldMem =  MultipatchDerivFieldMem<double, MultipatchIdxRange, NDerivs, MemorySpace>;
```





**Template parameters:**


* `MultipatchIdxRange` A MultipatchType containing the index range (including the derivative dimensions) on which the [**DerivFieldMem**](classDerivFieldMem.md) is defined on each patch. 
* `NDerivs` The number of derivatives which are stored in each derivative dimension. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 




        

<hr>



### typedef MultipatchDFieldMem 

_A class to store a FieldMem of doubles on each patch. See MultipatchFieldMem._ 
```C++
using MultipatchDFieldMem =  MultipatchFieldMem<double, MultipatchIdxRange, MemorySpace>;
```





**Template parameters:**


* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 




        

<hr>



### typedef MultipatchDVectorFieldMem 

_A class to store a_ [_**VectorFieldMem**_](classVectorFieldMem.md) _of doubles on each patch. See MultipatchVectorFieldMem._
```C++
using MultipatchDVectorFieldMem =  MultipatchVectorFieldMem<double, MultipatchIdxRange, VectorIndexSetType, MemorySpace>;
```





**Template parameters:**


* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `VectorIndexSetType` A VectorIndexSet describing the components of the vector field. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 




        

<hr>



### typedef MultipatchDerivFieldMem 

_A class to store a_ [_**DerivFieldMem**_](classDerivFieldMem.md) _on each patch._
```C++
using MultipatchDerivFieldMem =  typename detail::
        MultipatchDerivFieldMemFromIdxRange<ElementType, MultipatchIdxRange, NDerivs, MemorySpace>::
                type;
```



This alias is templated in the same way as [**DerivFieldMem**](classDerivFieldMem.md), with the index range replaced by a MultipatchType of index ranges. As for [**DerivFieldMem**](classDerivFieldMem.md), these index ranges include the derivative dimensions (e.g. `MultipatchType<IdxRangeDerivOnPatch, Patches...>`). The resulting type is the same as `MultipatchFieldMemOf<T, Patches...>` where `T< Patch > = DerivFieldMem <ElementType, IdxRangeDerivOnPatch< Patch >, NDerivs, MemorySpace>`.


The memory can be allocated from a MultipatchType of the physical index ranges (e.g. `MultipatchType<IdxRangeOnPatch, Patches...>`). The derivatives are then defined on the boundaries of the physical index ranges.




**Template parameters:**


* `ElementType` The type of the elements inside the fields. 
* `MultipatchIdxRange` A MultipatchType containing the index range (including the derivative dimensions) on which the [**DerivFieldMem**](classDerivFieldMem.md) is defined on each patch. 
* `NDerivs` The number of derivatives which are stored in each derivative dimension. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 




        

<hr>



### typedef MultipatchFieldMem 

_A class to store a FieldMem on each patch._ 
```C++
using MultipatchFieldMem =  typename detail::
        MultipatchFieldMemFromIdxRange<ElementType, MultipatchIdxRange, MemorySpace>::type;
```



This alias is templated in the same way as FieldMem, with the index range replaced by a MultipatchType of index ranges (e.g. `MultipatchType<IdxRangeOnPatch, Patches...>`). The resulting type is the same as `MultipatchFieldMemOf<T, Patches...>` where `T< Patch > = FieldMem<ElementType, IdxRangeOnPatch< Patch >, MemorySpace>`.


VectorFieldMems should be stored using MultipatchVectorFieldMem and DerivFieldMems should be stored using MultipatchDerivFieldMem.




**Template parameters:**


* `ElementType` The type of the elements inside the fields. 
* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 




        

<hr>



### typedef MultipatchFieldMemOf 

_A class to store field memory block objects on patches._ 
```C++
using MultipatchFieldMemOf =  detail::MultipatchFieldMem<ddc::TypeSeq<Patches...>, ddc::TypeSeq<T<Patches>...>>;
```



See detail::MultipatchFieldMem for more details. This alias creates the type T&lt;Patch&gt; for each of the patches. Two type templates which return the same type for each patch therefore lead to the same MultipatchFieldMem.




**Template parameters:**


* `T` The type of the FieldMem/DerivMem/VectorFieldMem that are stored on the given patches. 
* `Patches` The patches of the objects in the same order of the patches that the given objects are defined on. 




        

<hr>



### typedef MultipatchVectorFieldMem 

_A class to store a_ [_**VectorFieldMem**_](classVectorFieldMem.md) _on each patch._
```C++
using MultipatchVectorFieldMem =  typename detail::MultipatchVectorFieldMemFromIdxRange<
        ElementType,
        MultipatchIdxRange,
        VectorIndexSetType,
        MemorySpace>::type;
```



This alias is templated in the same way as [**VectorFieldMem**](classVectorFieldMem.md), with the index range replaced by a MultipatchType of index ranges (e.g. `MultipatchType<IdxRangeOnPatch, Patches...>`). The resulting type is the same as `MultipatchFieldMemOf<T, Patches...>` where `T< Patch > = VectorFieldMem <ElementType, IdxRangeOnPatch< Patch >, VectorIndexSetType, MemorySpace>`.


The same components (VectorIndexSetType) are used on every patch. Vector fields whose components differ from one patch to another should be stored using MultipatchFieldMemOf.




**Template parameters:**


* `ElementType` The type of the elements inside the fields. 
* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `VectorIndexSetType` A VectorIndexSet describing the components of the vector field. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 




        

<hr>
## Public Attributes Documentation




### variable enable\_multipatch\_field\_mem 

```C++
bool enable_multipatch_field_mem;
```




<hr>



### variable is\_multipatch\_field\_mem\_v 

```C++
bool is_multipatch_field_mem_v;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/data_types/multipatch_field_mem.hpp`

