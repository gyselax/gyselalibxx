

# File vector\_field\_common.hpp



[**FileList**](files.md) **>** [**data\_types**](dir_eaa769653453aaefd8cc10e98e9bb3eb.md) **>** [**vector\_field\_common.hpp**](vector__field__common_8hpp.md)

[Go to the source code of this file](vector__field__common_8hpp_source.md)



* `#include <ddc/ddc.hpp>`
* `#include "ddc_aliases.hpp"`
* `#include "tensor.hpp"`













## Namespaces

| Type | Name |
| ---: | :--- |
| namespace | [**ddcHelper**](namespaceddcHelper.md) <br> |


## Classes

| Type | Name |
| ---: | :--- |
| class | [**VectorFieldCommon&lt; FieldType, ddc::TypeSeq&lt; DDims... &gt; &gt;**](classVectorFieldCommon_3_01FieldType_00_01ddc_1_1TypeSeq_3_01DDims_8_8_8_01_4_01_4.md) &lt;class FieldType, DDims&gt;<br>_A base class containing the functionalities common to_ [_**VectorField**_](classVectorField.md) _and_[_**VectorFieldMem**_](classVectorFieldMem.md) _._ |


## Public Types

| Type | Name |
| ---: | :--- |
| typedef typename detail::ExtractVectorIndexSet&lt; VField &gt;::type | [**vector\_index\_set\_t**](#typedef-vector_index_set_t)  <br> |




## Public Attributes

| Type | Name |
| ---: | :--- |
|  bool | [**enable\_borrowed\_vector\_field**](#variable-enable_borrowed_vector_field)   = `false`<br> |
|  bool | [**enable\_vector\_field**](#variable-enable_vector_field)   = `false`<br> |
|  bool | [**is\_borrowed\_vector\_field\_v**](#variable-is_borrowed_vector_field_v)   = `/* multi line expression */`<br> |
|  bool | [**is\_vector\_field\_v**](#variable-is_vector_field_v)   = `enable\_vector\_field&lt;std::remove\_const\_t&lt;std::remove\_reference\_t&lt;T&gt;&gt;&gt;`<br> |












































## Public Types Documentation




### typedef vector\_index\_set\_t 

```C++
using vector_index_set_t =  typename detail::ExtractVectorIndexSet<VField>::type;
```




<hr>
## Public Attributes Documentation




### variable enable\_borrowed\_vector\_field 

```C++
bool enable_borrowed_vector_field;
```




<hr>



### variable enable\_vector\_field 

```C++
bool enable_vector_field;
```




<hr>



### variable is\_borrowed\_vector\_field\_v 

```C++
bool is_borrowed_vector_field_v;
```




<hr>



### variable is\_vector\_field\_v 

```C++
bool is_vector_field_v;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/data_types/vector_field_common.hpp`

