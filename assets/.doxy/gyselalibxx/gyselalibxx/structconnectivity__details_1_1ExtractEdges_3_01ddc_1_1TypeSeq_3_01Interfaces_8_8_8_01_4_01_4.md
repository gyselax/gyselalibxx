

# Struct connectivity\_details::ExtractEdges&lt; ddc::TypeSeq&lt; Interfaces... &gt; &gt;

**template &lt;class... Interfaces&gt;**



[**ClassList**](annotated.md) **>** [**connectivity\_details**](namespaceconnectivity__details.md) **>** [**ExtractEdges&lt; ddc::TypeSeq&lt; Interfaces... &gt; &gt;**](structconnectivity__details_1_1ExtractEdges_3_01ddc_1_1TypeSeq_3_01Interfaces_8_8_8_01_4_01_4.md)



_Struct to extract all the edges of a sequence of interfaces._ 

* `#include <connectivity_details.hpp>`

















## Public Types

| Type | Name |
| ---: | :--- |
| typedef ddc::TypeSeq&lt; typename Interfaces::Edge1..., typename Interfaces::Edge2... &gt; | [**type**](#typedef-type)  <br>_A type sequence of edges from the interfaces._  |
















































## Public Types Documentation




### typedef type 

_A type sequence of edges from the interfaces._ 
```C++
using connectivity_details::ExtractEdges< ddc::TypeSeq< Interfaces... > >::type =  ddc::TypeSeq<typename Interfaces::Edge1..., typename Interfaces::Edge2...>;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/connectivity/connectivity_details.hpp`

