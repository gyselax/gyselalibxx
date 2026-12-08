

# File multipatch\_field.hpp



[**FileList**](files.md) **>** [**data\_types**](dir_2cbcac1ff0802c0a6551cceb4db325f2.md) **>** [**multipatch\_field.hpp**](multipatch__field_8hpp.md)

[Go to the source code of this file](multipatch__field_8hpp_source.md)



* `#include <utility>`
* `#include "derivative_field.hpp"`
* `#include "multipatch_type.hpp"`
* `#include "patch.hpp"`
* `#include "vector_field.hpp"`













## Namespaces

| Type | Name |
| ---: | :--- |
| namespace | [**ddcHelper**](namespaceddcHelper.md) <br> |




## Public Types

| Type | Name |
| ---: | :--- |
| typedef MultipatchField&lt; ElementType const, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy &gt; | [**MultipatchConstField**](#typedef-multipatchconstfield)  <br>_A class to store a constant Field on each patch. See MultipatchField._  |
| typedef MultipatchConstField&lt; double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy &gt; | [**MultipatchDConstField**](#typedef-multipatchdconstfield)  <br>_A class to store a constant Field of doubles on each patch. See MultipatchField._  |
| typedef MultipatchDerivConstField&lt; double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy &gt; | [**MultipatchDDerivConstField**](#typedef-multipatchdderivconstfield)  <br>_A class to store a constant_ [_**DerivField**_](classDerivField.md) _of doubles on each patch. See MultipatchDerivField._ |
| typedef MultipatchDerivField&lt; double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy &gt; | [**MultipatchDDerivField**](#typedef-multipatchdderivfield)  <br>_A class to store a_ [_**DerivField**_](classDerivField.md) _of doubles on each patch. See MultipatchDerivField._ |
| typedef MultipatchField&lt; double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy &gt; | [**MultipatchDField**](#typedef-multipatchdfield)  <br>_A class to store a Field of doubles on each patch. See MultipatchField._  |
| typedef MultipatchVectorConstField&lt; double, MultipatchIdxRange, VectorIndexSetType, MemorySpace, LayoutStridedPolicy &gt; | [**MultipatchDVectorConstField**](#typedef-multipatchdvectorconstfield)  <br>_A class to store a constant_ [_**VectorField**_](classVectorField.md) _of doubles on each patch. See MultipatchVectorField._ |
| typedef MultipatchVectorField&lt; double, MultipatchIdxRange, VectorIndexSetType, MemorySpace, LayoutStridedPolicy &gt; | [**MultipatchDVectorField**](#typedef-multipatchdvectorfield)  <br>_A class to store a_ [_**VectorField**_](classVectorField.md) _of doubles on each patch. See MultipatchVectorField._ |
| typedef MultipatchDerivField&lt; ElementType const, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy &gt; | [**MultipatchDerivConstField**](#typedef-multipatchderivconstfield)  <br>_A class to store a constant_ [_**DerivField**_](classDerivField.md) _on each patch. See MultipatchDerivField._ |
| typedef typename detail::MultipatchDerivFieldFromIdxRange&lt; ElementType, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy &gt;::type | [**MultipatchDerivField**](#typedef-multipatchderivfield)  <br>_A class to store a_ [_**DerivField**_](classDerivField.md) _on each patch._ |
| typedef typename detail::MultipatchFieldFromIdxRange&lt; ElementType, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy &gt;::type | [**MultipatchField**](#typedef-multipatchfield)  <br>_A class to store a Field on each patch._  |
| typedef detail::MultipatchField&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; T&lt; Patches &gt;... &gt; &gt; | [**MultipatchFieldOf**](#typedef-multipatchfieldof)  <br>_A class to store field objects on patches._  |
| typedef detail::MultipatchField&lt; PatchSeq, type\_seq\_transform\_t&lt; T, PatchSeq &gt; &gt; | [**MultipatchFieldOfFromSeq**](#typedef-multipatchfieldoffromseq)  <br>_A class to store field objects on patches._  |
| typedef MultipatchVectorField&lt; ElementType const, MultipatchIdxRange, VectorIndexSetType, MemorySpace, LayoutStridedPolicy &gt; | [**MultipatchVectorConstField**](#typedef-multipatchvectorconstfield)  <br>_A class to store a constant_ [_**VectorField**_](classVectorField.md) _on each patch. See MultipatchVectorField._ |
| typedef typename detail::MultipatchVectorFieldFromIdxRange&lt; ElementType, MultipatchIdxRange, VectorIndexSetType, MemorySpace, LayoutStridedPolicy &gt;::type | [**MultipatchVectorField**](#typedef-multipatchvectorfield)  <br>_A class to store a_ [_**VectorField**_](classVectorField.md) _on each patch._ |




## Public Attributes

| Type | Name |
| ---: | :--- |
|  bool | [**enable\_multipatch\_field**](#variable-enable_multipatch_field)   = `false`<br> |
|  bool | [**is\_multipatch\_field\_v**](#variable-is_multipatch_field_v)   = `enable\_multipatch\_field&lt;std::remove\_const\_t&lt;std::remove\_reference\_t&lt;T&gt;&gt;&gt;`<br> |












































## Public Types Documentation




### typedef MultipatchConstField 

_A class to store a constant Field on each patch. See MultipatchField._ 
```C++
using MultipatchConstField =  MultipatchField<ElementType const, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy>;
```





**Template parameters:**


* `ElementType` The type of the elements inside the fields. 
* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>



### typedef MultipatchDConstField 

_A class to store a constant Field of doubles on each patch. See MultipatchField._ 
```C++
using MultipatchDConstField =  MultipatchConstField<double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy>;
```





**Template parameters:**


* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>



### typedef MultipatchDDerivConstField 

_A class to store a constant_ [_**DerivField**_](classDerivField.md) _of doubles on each patch. See MultipatchDerivField._
```C++
using MultipatchDDerivConstField =  MultipatchDerivConstField<double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy>;
```





**Template parameters:**


* `MultipatchIdxRange` A MultipatchType containing the index range (including the derivative dimensions) on which the [**DerivField**](classDerivField.md) is defined on each patch. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>



### typedef MultipatchDDerivField 

_A class to store a_ [_**DerivField**_](classDerivField.md) _of doubles on each patch. See MultipatchDerivField._
```C++
using MultipatchDDerivField =  MultipatchDerivField<double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy>;
```





**Template parameters:**


* `MultipatchIdxRange` A MultipatchType containing the index range (including the derivative dimensions) on which the [**DerivField**](classDerivField.md) is defined on each patch. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>



### typedef MultipatchDField 

_A class to store a Field of doubles on each patch. See MultipatchField._ 
```C++
using MultipatchDField =  MultipatchField<double, MultipatchIdxRange, MemorySpace, LayoutStridedPolicy>;
```





**Template parameters:**


* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>



### typedef MultipatchDVectorConstField 

_A class to store a constant_ [_**VectorField**_](classVectorField.md) _of doubles on each patch. See MultipatchVectorField._
```C++
using MultipatchDVectorConstField =  MultipatchVectorConstField<
        double,
        MultipatchIdxRange,
        VectorIndexSetType,
        MemorySpace,
        LayoutStridedPolicy>;
```





**Template parameters:**


* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `VectorIndexSetType` A VectorIndexSet describing the components of the vector field. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>



### typedef MultipatchDVectorField 

_A class to store a_ [_**VectorField**_](classVectorField.md) _of doubles on each patch. See MultipatchVectorField._
```C++
using MultipatchDVectorField =  MultipatchVectorField<
        double,
        MultipatchIdxRange,
        VectorIndexSetType,
        MemorySpace,
        LayoutStridedPolicy>;
```





**Template parameters:**


* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `VectorIndexSetType` A VectorIndexSet describing the components of the vector field. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>



### typedef MultipatchDerivConstField 

_A class to store a constant_ [_**DerivField**_](classDerivField.md) _on each patch. See MultipatchDerivField._
```C++
using MultipatchDerivConstField =  MultipatchDerivField<
        ElementType const,
        MultipatchIdxRange,
        MemorySpace,
        LayoutStridedPolicy>;
```





**Template parameters:**


* `ElementType` The type of the elements inside the fields. 
* `MultipatchIdxRange` A MultipatchType containing the index range (including the derivative dimensions) on which the [**DerivField**](classDerivField.md) is defined on each patch. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>



### typedef MultipatchDerivField 

_A class to store a_ [_**DerivField**_](classDerivField.md) _on each patch._
```C++
using MultipatchDerivField =  typename detail::MultipatchDerivFieldFromIdxRange<
        ElementType,
        MultipatchIdxRange,
        MemorySpace,
        LayoutStridedPolicy>::type;
```



This alias is templated in the same way as [**DerivField**](classDerivField.md), with the index range replaced by a MultipatchType of index ranges. As for [**DerivField**](classDerivField.md), these index ranges include the derivative dimensions (e.g. `MultipatchType<IdxRangeDerivOnPatch, Patches...>`). The resulting type is the same as `MultipatchFieldOf<T, Patches...>` where `T< Patch > = DerivField <ElementType, IdxRangeDerivOnPatch< Patch >, MemorySpace, LayoutStridedPolicy>`.




**Template parameters:**


* `ElementType` The type of the elements inside the fields. 
* `MultipatchIdxRange` A MultipatchType containing the index range (including the derivative dimensions) on which the [**DerivField**](classDerivField.md) is defined on each patch. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>



### typedef MultipatchField 

_A class to store a Field on each patch._ 
```C++
using MultipatchField =  typename detail::MultipatchFieldFromIdxRange<
        ElementType,
        MultipatchIdxRange,
        MemorySpace,
        LayoutStridedPolicy>::type;
```



This alias is templated in the same way as Field, with the index range replaced by a MultipatchType of index ranges (e.g. `MultipatchType<IdxRangeOnPatch, Patches...>`). The resulting type is the same as `MultipatchFieldOf<T, Patches...>` where `T< Patch > = Field<ElementType, IdxRangeOnPatch< Patch >, MemorySpace, LayoutStridedPolicy>`.


VectorFields should be stored using MultipatchVectorField and DerivFields should be stored using MultipatchDerivField.




**Template parameters:**


* `ElementType` The type of the elements inside the fields. 
* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>



### typedef MultipatchFieldOf 

_A class to store field objects on patches._ 
```C++
using MultipatchFieldOf =  detail::MultipatchField<ddc::TypeSeq<Patches...>, ddc::TypeSeq<T<Patches>...>>;
```



See detail::MultipatchField for more details. This alias creates the type T&lt;Patch&gt; for each of the patches. Two type templates which return the same type for each patch therefore lead to the same MultipatchField.




**Template parameters:**


* `T` The type of the fields/derivative fields/vector fields that are stored on the given patches. 
* `Patches` The patches of the objects in the same order of the patches that the given objects are defined on. 




        

<hr>



### typedef MultipatchFieldOfFromSeq 

_A class to store field objects on patches._ 
```C++
using MultipatchFieldOfFromSeq =  detail::MultipatchField<PatchSeq, type_seq_transform_t<T, PatchSeq>>;
```



This alias is equivalent to MultipatchFieldOf but takes the patches as a ddc::TypeSeq. I.e. `MultipatchFieldOfFromSeq<T, ddc::TypeSeq<Patches...>>` is the same type as `MultipatchFieldOf<T, Patches...>`.




**Template parameters:**


* `T` The type of the fields/derivative fields/vector fields that are stored on the given patches. 
* `PatchSeq` A ddc::TypeSeq of the patches of the objects. 




        

<hr>



### typedef MultipatchVectorConstField 

_A class to store a constant_ [_**VectorField**_](classVectorField.md) _on each patch. See MultipatchVectorField._
```C++
using MultipatchVectorConstField =  MultipatchVectorField<
        ElementType const,
        MultipatchIdxRange,
        VectorIndexSetType,
        MemorySpace,
        LayoutStridedPolicy>;
```





**Template parameters:**


* `ElementType` The type of the elements inside the fields. 
* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `VectorIndexSetType` A VectorIndexSet describing the components of the vector field. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>



### typedef MultipatchVectorField 

_A class to store a_ [_**VectorField**_](classVectorField.md) _on each patch._
```C++
using MultipatchVectorField =  typename detail::MultipatchVectorFieldFromIdxRange<
        ElementType,
        MultipatchIdxRange,
        VectorIndexSetType,
        MemorySpace,
        LayoutStridedPolicy>::type;
```



This alias is templated in the same way as [**VectorField**](classVectorField.md), with the index range replaced by a MultipatchType of index ranges (e.g. `MultipatchType<IdxRangeOnPatch, Patches...>`). The resulting type is the same as `MultipatchFieldOf<T, Patches...>` where `T< Patch > = VectorField <ElementType, IdxRangeOnPatch< Patch >, VectorIndexSetType, MemorySpace, LayoutStridedPolicy>`.


The same components (VectorIndexSetType) are used on every patch. Vector fields whose components differ from one patch to another should be stored using MultipatchFieldOf.




**Template parameters:**


* `ElementType` The type of the elements inside the fields. 
* `MultipatchIdxRange` A MultipatchType containing the index range on each patch. 
* `VectorIndexSetType` A VectorIndexSet describing the components of the vector field. 
* `MemorySpace` The memory space (CPU/GPU) where the data is saved. 
* `LayoutStridedPolicy` The layout of the data in memory. 




        

<hr>
## Public Attributes Documentation




### variable enable\_multipatch\_field 

```C++
bool enable_multipatch_field;
```




<hr>



### variable is\_multipatch\_field\_v 

```C++
bool is_multipatch_field_v;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/data_types/multipatch_field.hpp`

