

# File vector\_field\_mem.hpp



[**FileList**](files.md) **>** [**data\_types**](dir_eaa769653453aaefd8cc10e98e9bb3eb.md) **>** [**vector\_field\_mem.hpp**](vector__field__mem_8hpp.md)

[Go to the source code of this file](vector__field__mem_8hpp_source.md)



* `#include <ddc/ddc.hpp>`
* `#include "ddc_alias_inline_functions.hpp"`
* `#include "ddc_aliases.hpp"`
* `#include "ddc_helper.hpp"`
* `#include "vector_field_common.hpp"`
* `#include "vector_index_tools.hpp"`















## Classes

| Type | Name |
| ---: | :--- |
| class | [**VectorFieldMem**](classVectorFieldMem.md) &lt;class ElementType, class IdxRangeType, class VectorIndexSetType, class MemSpace&gt;<br>_Pre-declaration of_ [_**VectorFieldMem**_](classVectorFieldMem.md) _._ |


## Public Types

| Type | Name |
| ---: | :--- |
| typedef [**VectorFieldMem**](classVectorFieldMem.md)&lt; double, IdxRangeType, VectorIndexSetType, MemSpace &gt; | [**DVectorFieldMem**](#typedef-dvectorfieldmem)  <br> |
| typedef typename detail::Vectorised&lt; FieldType, VectorIndexSetType &gt;::type | [**vectorised\_t**](#typedef-vectorised_t)  <br>_Alias template helper returning the vectorised equivalent of a field type._  |




## Public Attributes

| Type | Name |
| ---: | :--- |
|  bool | [**enable\_data\_access\_methods&lt; VectorFieldMem&lt; ElementType, IdxRangeType, DimSeq, Allocator &gt; &gt;**](#variable-enable_data_access_methods-vectorfieldmem-elementtype-idxrangetype-dimseq-allocator)   = `true`<br> |
|  bool | [**enable\_mem\_type&lt; VectorFieldMem&lt; ElementType, IdxRangeType, DimSeq, Allocator &gt; &gt;**](#variable-enable_mem_type-vectorfieldmem-elementtype-idxrangetype-dimseq-allocator)   = `true`<br> |
|  bool | [**enable\_vector\_field&lt; VectorFieldMem&lt; ElementType, IdxRangeType, DimSeq, MemSpace &gt; &gt;**](#variable-enable_vector_field-vectorfieldmem-elementtype-idxrangetype-dimseq-memspace)   = `true`<br> |












































## Public Types Documentation




### typedef DVectorFieldMem 

```C++
using DVectorFieldMem =  VectorFieldMem<double, IdxRangeType, VectorIndexSetType, MemSpace>;
```




<hr>



### typedef vectorised\_t 

_Alias template helper returning the vectorised equivalent of a field type._ 
```C++
using vectorised_t =  typename detail::Vectorised<FieldType, VectorIndexSetType>::type;
```



The supported mappings are:
* FieldMem -&gt; [**VectorFieldMem**](classVectorFieldMem.md)
* Field -&gt; [**VectorField**](classVectorField.md) (including ConstField -&gt; VectorConstField)
* MultipatchFieldMem -&gt; MultipatchVectorFieldMem
* MultipatchField -&gt; MultipatchVectorField




The element type, index range, memory space and layout are preserved.




**Template parameters:**


* `FieldType` The scalar field type. 
* `VectorIndexSetType` A VectorIndexSet describing the components of the vector field. 




        

<hr>
## Public Attributes Documentation




### variable enable\_data\_access\_methods&lt; VectorFieldMem&lt; ElementType, IdxRangeType, DimSeq, Allocator &gt; &gt; 

```C++
bool enable_data_access_methods< VectorFieldMem< ElementType, IdxRangeType, DimSeq, Allocator > >;
```




<hr>



### variable enable\_mem\_type&lt; VectorFieldMem&lt; ElementType, IdxRangeType, DimSeq, Allocator &gt; &gt; 

```C++
bool enable_mem_type< VectorFieldMem< ElementType, IdxRangeType, DimSeq, Allocator > >;
```




<hr>



### variable enable\_vector\_field&lt; VectorFieldMem&lt; ElementType, IdxRangeType, DimSeq, MemSpace &gt; &gt; 

```C++
bool enable_vector_field< VectorFieldMem< ElementType, IdxRangeType, DimSeq, MemSpace > >;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/data_types/vector_field_mem.hpp`

