

# Namespace bsl\_advection\_polar



[**Namespace List**](namespaces.md) **>** [**bsl\_advection\_polar**](namespacebsl__advection__polar.md)






















## Public Types

| Type | Name |
| ---: | :--- |
| typedef ddc::TypeSeq&lt;&gt; | [**UnifyCentrePtFalse**](#typedef-unifycentreptfalse)  <br>_Value of the UnifyCentrePtPatches template parameter of_ [_**BslAdvectionPolar**_](classBslAdvectionPolar.md) _which requests that the values at the centre point are left unchanged._ |
| typedef ddc::TypeSeq&lt; ddc::TypeSeq&lt;&gt; &gt; | [**UnifyCentrePtTrue**](#typedef-unifycentrepttrue)  <br>_Value of the UnifyCentrePtPatches template parameter of_ [_**BslAdvectionPolar**_](classBslAdvectionPolar.md) _which requests that the values at the centre point be unified on a single patch geometry._ |
















































## Public Types Documentation




### typedef UnifyCentrePtFalse 

_Value of the UnifyCentrePtPatches template parameter of_ [_**BslAdvectionPolar**_](classBslAdvectionPolar.md) _which requests that the values at the centre point are left unchanged._
```C++
using bsl_advection_polar::UnifyCentrePtFalse =  ddc::TypeSeq<>;
```




<hr>



### typedef UnifyCentrePtTrue 

_Value of the UnifyCentrePtPatches template parameter of_ [_**BslAdvectionPolar**_](classBslAdvectionPolar.md) _which requests that the values at the centre point be unified on a single patch geometry._
```C++
using bsl_advection_polar::UnifyCentrePtTrue =  ddc::TypeSeq<ddc::TypeSeq<>>;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/advection/bsl_advection_polar.hpp`

