

# File multipatch\_type.hpp



[**FileList**](files.md) **>** [**data\_types**](dir_2cbcac1ff0802c0a6551cceb4db325f2.md) **>** [**multipatch\_type.hpp**](multipatch__type_8hpp.md)

[Go to the source code of this file](multipatch__type_8hpp_source.md)



* `#include "ddc_alias_inline_functions.hpp"`
* `#include "ddc_aliases.hpp"`
* `#include "patch.hpp"`
* `#include "type_seq_tools.hpp"`
* `#include "types.hpp"`

















## Public Types

| Type | Name |
| ---: | :--- |
| typedef detail::MultipatchType&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; T&lt; Patches &gt;... &gt; &gt; | [**MultipatchType**](#typedef-multipatchtype)  <br>_A class to store several objects that are of a type which is templated by the patch._  |
| typedef detail::MultipatchType&lt; PatchSeq, type\_seq\_transform\_t&lt; T, PatchSeq &gt; &gt; | [**MultipatchTypeFromSeq**](#typedef-multipatchtypefromseq)  <br>_A class to store several objects that are of a type which is templated by the patch._  |




## Public Attributes

| Type | Name |
| ---: | :--- |
|  bool | [**enable\_multipatch\_idx\_range**](#variable-enable_multipatch_idx_range)   = `false`<br> |
|  bool | [**enable\_multipatch\_type**](#variable-enable_multipatch_type)   = `false`<br> |
|  bool | [**is\_multipatch\_idx\_range\_v**](#variable-is_multipatch_idx_range_v)   = `enable\_multipatch\_idx\_range&lt;std::remove\_const\_t&lt;std::remove\_reference\_t&lt;T&gt;&gt;&gt;`<br> |
|  bool | [**is\_multipatch\_type\_v**](#variable-is_multipatch_type_v)   = `enable\_multipatch\_type&lt;std::remove\_const\_t&lt;std::remove\_reference\_t&lt;T&gt;&gt;&gt;`<br> |












































## Public Types Documentation




### typedef MultipatchType 

_A class to store several objects that are of a type which is templated by the patch._ 
```C++
using MultipatchType =  detail::MultipatchType<ddc::TypeSeq<Patches...>, ddc::TypeSeq<T<Patches>...>>;
```



See detail::MultipatchType for more details. This alias creates the type T&lt;Patch&gt; for each of the patches. Two type templates which return the same type for each patch therefore lead to the same MultipatchType.




**Template parameters:**


* `T` The type of the objects that are stored on the given patches. 
* `Patches` The patches of the objects in the same order of the patches that the given objects are defined on. 




        

<hr>



### typedef MultipatchTypeFromSeq 

_A class to store several objects that are of a type which is templated by the patch._ 
```C++
using MultipatchTypeFromSeq =  detail::MultipatchType<PatchSeq, type_seq_transform_t<T, PatchSeq>>;
```



This alias is equivalent to MultipatchType but takes the patches as a ddc::TypeSeq. I.e. `MultipatchTypeFromSeq<T, ddc::TypeSeq<Patches...>>` is the same type as `MultipatchType<T, Patches...>`.




**Template parameters:**


* `T` The type of the objects that are stored on the given patches. 
* `PatchSeq` A ddc::TypeSeq of the patches of the objects. 




        

<hr>
## Public Attributes Documentation




### variable enable\_multipatch\_idx\_range 

```C++
bool enable_multipatch_idx_range;
```




<hr>



### variable enable\_multipatch\_type 

```C++
bool enable_multipatch_type;
```




<hr>



### variable is\_multipatch\_idx\_range\_v 

```C++
bool is_multipatch_idx_range_v;
```




<hr>



### variable is\_multipatch\_type\_v 

```C++
bool is_multipatch_type_v;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/data_types/multipatch_type.hpp`

