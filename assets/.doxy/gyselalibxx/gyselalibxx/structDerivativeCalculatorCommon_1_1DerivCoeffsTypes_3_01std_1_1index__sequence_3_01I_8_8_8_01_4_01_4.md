

# Struct DerivativeCalculatorCommon::DerivCoeffsTypes&lt; std::index\_sequence&lt; I... &gt; &gt;

**template &lt;std::size\_t... I&gt;**



[**ClassList**](annotated.md) **>** [**DerivCoeffsTypes&lt; std::index\_sequence&lt; I... &gt; &gt;**](structDerivativeCalculatorCommon_1_1DerivCoeffsTypes_3_01std_1_1index__sequence_3_01I_8_8_8_01_4_01_4.md)






















## Public Types

| Type | Name |
| ---: | :--- |
| typedef std::tuple&lt; [**InterfaceDerivCoeffs**](classInterfaceDerivCoeffs.md)&lt; [**stored\_interface**](classDerivativeCalculatorCommon.md#typedef-stored_interface)&lt; I &gt;, Kokkos::DefaultHostExecutionSpace &gt; const  &... &gt; | [**type**](#typedef-type)  <br> |
















































## Public Types Documentation




### typedef type 

```C++
using DerivativeCalculatorCommon< Connectivity, Grid1D >::DerivCoeffsTypes< std::index_sequence< I... > >::type =  std::tuple<InterfaceDerivCoeffs<
                stored_interface<I>,
                Kokkos::DefaultHostExecutionSpace> const&...>;
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/interface_derivatives/derivative_calculator_common.hpp`

