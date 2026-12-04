

# Struct connectivity\_details::StripOutsideEdges&lt; ddc::TypeSeq&lt; EdgeType1, RemainingEdgeTypes... &gt; &gt;

**template &lt;concepts::Edge EdgeType1, class... RemainingEdgeTypes&gt;**



[**ClassList**](annotated.md) **>** [**connectivity\_details**](namespaceconnectivity__details.md) **>** [**StripOutsideEdges&lt; ddc::TypeSeq&lt; EdgeType1, RemainingEdgeTypes... &gt; &gt;**](structconnectivity__details_1_1StripOutsideEdges_3_01ddc_1_1TypeSeq_3_01EdgeType1_00_01RemainingEdgeTypes_8_8_8_01_4_01_4.md)



_Specialisation of_ [_**StripOutsideEdges**_](structconnectivity__details_1_1StripOutsideEdges.md) _to iterate recursively over the edge type sequence._

* `#include <connectivity_details.hpp>`

















## Public Types

| Type | Name |
| ---: | :--- |
| typedef ddc::type\_seq\_merge\_t&lt; std::conditional\_t&lt; std::is\_same\_v&lt; EdgeType1, [**OutsideEdge**](structOutsideEdge.md) &gt;, ddc::TypeSeq&lt;&gt;, ddc::TypeSeq&lt; EdgeType1 &gt; &gt;, typename [**StripOutsideEdges**](structconnectivity__details_1_1StripOutsideEdges.md)&lt; ddc::TypeSeq&lt; RemainingEdgeTypes... &gt; &gt;::type &gt; | [**type**](#typedef-type)  <br>_The type found by the class._  |
















































## Public Types Documentation




### typedef type 

_The type found by the class._ 
```C++
using connectivity_details::StripOutsideEdges< ddc::TypeSeq< EdgeType1, RemainingEdgeTypes... > >::type =  ddc::type_seq_merge_t<
            std::conditional_t<
                    std::is_same_v<EdgeType1, OutsideEdge>,
                    ddc::TypeSeq<>,
                    ddc::TypeSeq<EdgeType1>>,
            typename StripOutsideEdges<ddc::TypeSeq<RemainingEdgeTypes...>>::type>;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/connectivity/connectivity_details.hpp`

