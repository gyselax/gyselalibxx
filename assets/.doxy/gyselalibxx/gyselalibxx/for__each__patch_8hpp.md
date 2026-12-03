

# File for\_each\_patch.hpp



[**FileList**](files.md) **>** [**multipatch**](dir_7740c6927b2da0a836b00bedb040a06d.md) **>** [**utils**](dir_573def5310cd01d120c251a7885d602c.md) **>** [**for\_each\_patch.hpp**](for__each__patch_8hpp.md)

[Go to the source code of this file](for__each__patch_8hpp_source.md)



* `#include <ddc/ddc.hpp>`
* `#include <Kokkos_Core.hpp>`
* `#include "ddc_aliases.hpp"`
* `#include "ddc_helper.hpp"`
* `#include "multipatch_type.hpp"`
* `#include "patch.hpp"`





































## Public Functions

| Type | Name |
| ---: | :--- |
|  void | [**for\_each\_patch**](#function-for_each_patch) (ddc::TypeSeq&lt; Patches... &gt;, Func && func) <br>_Call a host function once for each patch._  |
|  void | [**parallel\_for\_each\_patch**](#function-parallel_for_each_patch) (ExecSpace const & exec\_space, detail::MultipatchType&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; IdxRanges... &gt; &gt; const & idx\_ranges, Functor const & functor) <br>_Run a parallel loop over the index ranges of all patches._  |
|  void | [**parallel\_for\_each\_patch**](#function-parallel_for_each_patch) (detail::MultipatchType&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; IdxRanges... &gt; &gt; const & idx\_ranges, Functor const & functor) <br>_Run a parallel loop over the index ranges of all patches on the default execution space._  |
|  KOKKOS\_FUNCTION void | [**visit\_patch**](#function-visit_patch) ([**IdxRuntimePatch**](classIdxRuntimePatch.md)&lt; detail::MultipatchType&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; IdxRanges... &gt; &gt; &gt; const & runtime\_patch\_idx, Func && func) <br>_Call a function with the patch and the patch-specific index of an_ [_**IdxRuntimePatch**_](classIdxRuntimePatch.md) _._ |




























## Public Functions Documentation




### function for\_each\_patch 

_Call a host function once for each patch._ 
```C++
template<class Func, concepts::Patch... Patches>
void for_each_patch (
    ddc::TypeSeq< Patches... >,
    Func && func
) 
```



The function is called as `func.template operator()< Patch >()` for each patch in the order in which they appear in the ddc::TypeSeq.


Example: 
```C++
for_each_patch(PatchOrdering(), [&]<class Patch>() {
    auto field_host = ddc::create_mirror_view(potential.template get<Patch>());
    ...
});
```





**Warning:**

When compiling with CUDA, a KOKKOS\_LAMBDA cannot be defined inside a lambda passed to this function (an extended lambda may not be defined inside another lambda), so a ddc::parallel\_for\_each cannot be used in this call, without a functor. Use parallel\_for\_each\_patch to run a kernel on every patch.




**Parameters:**


* `func` The function to be called for each patch. 




        

<hr>



### function parallel\_for\_each\_patch 

_Run a parallel loop over the index ranges of all patches._ 
```C++
template<class ExecSpace, concepts::Patch... Patches, ddc::concepts::discrete_domain... IdxRanges, class Functor>
void parallel_for_each_patch (
    ExecSpace const & exec_space,
    detail::MultipatchType< ddc::TypeSeq< Patches... >, ddc::TypeSeq< IdxRanges... > > const & idx_ranges,
    Functor const & functor
) 
```



A single kernel is launched over the concatenation of the index ranges. The functor is called with an [**IdxRuntimePatch**](classIdxRuntimePatch.md). As this type does not depend on the patch, the functor can be a (non-generic) KOKKOS\_LAMBDA. Inside the lambda, visit\_patch is used to recover the patch and the patch-specific index. The function passed to visit\_patch is created on device so it can be a lambda templated on the patch: 
```C++
parallel_for_each_patch(
        Kokkos::DefaultExecutionSpace(),
        get_idx_range(potential),
        KOKKOS_LAMBDA(IdxRuntimePatch<MultipatchType<IdxRangeOnPatch, Patch1, Patch2>> const i) {
            visit_patch(i, [&]<class Patch>(IdxOnPatch<Patch> const idx) {
                ...
            });
        });
```



Each thread finds its patch by comparing its position with the size of each patch, then converts the position to an index with ddcHelper::get\_idx\_from\_linear\_index.




**Parameters:**


* `exec_space` The execution space on which the loop is run. 
* `idx_ranges` A MultipatchType containing the index range to iterate over on each patch. 
* `functor` The functor to be called with an [**IdxRuntimePatch**](classIdxRuntimePatch.md) at each index of each patch. 




        

<hr>



### function parallel\_for\_each\_patch 

_Run a parallel loop over the index ranges of all patches on the default execution space._ 
```C++
template<concepts::Patch... Patches, ddc::concepts::discrete_domain... IdxRanges, class Functor>
void parallel_for_each_patch (
    detail::MultipatchType< ddc::TypeSeq< Patches... >, ddc::TypeSeq< IdxRanges... > > const & idx_ranges,
    Functor const & functor
) 
```



See the overload which takes an execution space for more details.




**Parameters:**


* `idx_ranges` A MultipatchType containing the index range to iterate over on each patch. 
* `functor` The functor to be called with an [**IdxRuntimePatch**](classIdxRuntimePatch.md) at each index of each patch. 




        

<hr>



### function visit\_patch 

_Call a function with the patch and the patch-specific index of an_ [_**IdxRuntimePatch**_](classIdxRuntimePatch.md) _._
```C++
template<concepts::Patch... Patches, ddc::concepts::discrete_domain... IdxRanges, class Func>
KOKKOS_FUNCTION void visit_patch (
    IdxRuntimePatch < detail::MultipatchType< ddc::TypeSeq< Patches... >, ddc::TypeSeq< IdxRanges... > > > const & runtime_patch_idx,
    Func && func
) 
```



The function is called as `func.template operator()< Patch >(idx)` for the patch on which the index is found. If it is defined inline on device, it may be a lambda templated on the patch: 
```C++
visit_patch(i, [&]<class Patch>(typename Patch::Idx12 const idx) {...});
```





**Parameters:**


* `runtime_patch_idx` The index. 
* `func` The function to be called. 




        

<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/utils/for_each_patch.hpp`

