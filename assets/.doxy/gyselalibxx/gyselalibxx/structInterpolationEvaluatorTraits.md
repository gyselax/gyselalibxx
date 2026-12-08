

# Struct InterpolationEvaluatorTraits

**template &lt;class Evaluator&gt;**



[**ClassList**](annotated.md) **>** [**InterpolationEvaluatorTraits**](structInterpolationEvaluatorTraits.md)



_A traits struct for accessing type aliases of an interpolation evaluator._ [More...](#detailed-description)

* `#include <i_interpolation_evaluator.hpp>`

















## Public Types

| Type | Name |
| ---: | :--- |
| typedef FieldMem&lt; [**data\_type**](structInterpolationEvaluatorTraits.md#typedef-data_type), [**batched\_coeff\_idx\_range\_type**](structInterpolationEvaluatorTraits.md#typedef-batched_coeff_idx_range_type)&lt; IdxRangeType &gt;, typename Evaluator::memory\_space &gt; | [**FieldMemCoeff**](#typedef-fieldmemcoeff)  <br>_The type of the field containing the interpolation coefficients._  |
| typedef FieldMem&lt; [**coord\_type**](structInterpolationEvaluatorTraits.md#typedef-coord_type), IdxRangeType, typename Evaluator::memory\_space &gt; | [**FieldMemCoordEvaluation**](#typedef-fieldmemcoordevaluation)  <br>_The type of the field containing the coordinates where the interpolation is evaluated._  |
| typedef FieldMem&lt; [**data\_type**](structInterpolationEvaluatorTraits.md#typedef-data_type), IdxRangeType, typename Evaluator::memory\_space &gt; | [**FieldMemEvaluation**](#typedef-fieldmemevaluation)  <br>_The type of the field where the evaluated values are saved._  |
| typedef typename Evaluator::basis\_idx\_range\_type | [**basis\_idx\_range\_type**](#typedef-basis_idx_range_type)  <br>_The type of the ND index range of the basis (e.g. B-splines, Lagrange basis) used to define the interpolation._  |
| typedef typename Evaluator::template [**batched\_coeff\_idx\_range\_type**](structInterpolationEvaluatorTraits.md#typedef-batched_coeff_idx_range_type)&lt; D &gt; | [**batched\_coeff\_idx\_range\_type**](#typedef-batched_coeff_idx_range_type)  <br>_Batched domain with the evaluation grid replaced by the coefficient grid(s)._  |
| typedef typename Evaluator::template [**batched\_evaluation\_idx\_range\_type**](structInterpolationEvaluatorTraits.md#typedef-batched_evaluation_idx_range_type)&lt; BatchedInterpolationIdxRange &gt; | [**batched\_evaluation\_idx\_range\_type**](#typedef-batched_evaluation_idx_range_type)  <br>_Batched index range for the evaluation._  |
| typedef typename Evaluator::coeff\_idx\_range\_type | [**coeff\_idx\_range\_type**](#typedef-coeff_idx_range_type)  <br>_The type of the ND index range on which the interpolation coefficients are defined._  |
| typedef ddc::coordinate\_of\_t&lt; typename evaluation\_idx\_range\_type::discrete\_element\_type &gt; | [**coord\_type**](#typedef-coord_type)  <br>_The ND coordinate type corresponding to the evaluation mesh._  |
| typedef typename Evaluator::data\_type | [**data\_type**](#typedef-data_type)  <br>_The data type that the data is saved on._  |
| typedef typename detail::ToDerivIdx&lt; typename evaluation\_idx\_range\_type::discrete\_element\_type &gt;::type | [**deriv\_idx\_type**](#typedef-deriv_idx_type)  <br>_The type of the index describing the order of the derivatives in each dimension._  |
| typedef typename Evaluator::evaluation\_idx\_range\_type | [**evaluation\_idx\_range\_type**](#typedef-evaluation_idx_range_type)  <br>_The ND index range for the evaluation mesh._  |






















## Public Static Functions

| Type | Name |
| ---: | :--- |
|  std::size\_t | [**rank**](#function-rank) () <br>_The number of interpolation dimensions._  |


























## Detailed Description


The primary template delegates to the evaluator's own type aliases. It handles the common case where an evaluator already uses the convention names (e.g. [**LagrangeEvaluator**](classLagrangeEvaluator.md) exposes `evaluation_idx_range_type` and `batched_coeff_idx_range_type` directly).


Specialise this struct to adapt external evaluators whose alias names differ (e.g. ddc::SplineEvaluatorND).


Defines: Type aliases:
* [**data\_type**](structInterpolationEvaluatorTraits.md#typedef-data_type)
* [**evaluation\_idx\_range\_type**](structInterpolationEvaluatorTraits.md#typedef-evaluation_idx_range_type)
* [**coord\_type**](structInterpolationEvaluatorTraits.md#typedef-coord_type)
* [**coeff\_idx\_range\_type**](structInterpolationEvaluatorTraits.md#typedef-coeff_idx_range_type)
* [**basis\_idx\_range\_type**](structInterpolationEvaluatorTraits.md#typedef-basis_idx_range_type)
* [**deriv\_idx\_type**](structInterpolationEvaluatorTraits.md#typedef-deriv_idx_type) Static functions
* [**rank()**](structInterpolationEvaluatorTraits.md#function-rank) Type calculators
* [**batched\_evaluation\_idx\_range\_type**](structInterpolationEvaluatorTraits.md#typedef-batched_evaluation_idx_range_type)
* [**batched\_coeff\_idx\_range\_type**](structInterpolationEvaluatorTraits.md#typedef-batched_coeff_idx_range_type)
* [**FieldMemEvaluation&lt;IdxRangeType&gt;**](structInterpolationEvaluatorTraits.md#typedef-fieldmemevaluation)
* [**FieldMemCoeff&lt;IdxRangeType&gt;**](structInterpolationEvaluatorTraits.md#typedef-fieldmemcoeff)
* [**FieldMemCoordEvaluation&lt;IdxRangeType&gt;**](structInterpolationEvaluatorTraits.md#typedef-fieldmemcoordevaluation)




The field type calculators give the types of the fields passed to the evaluator (e.g. Field for an evaluator on a single index range, MultipatchField for an evaluator acting on several patches). Their template parameter IdxRangeType is the (possibly batched) index range on which the evaluation is carried out.




**Template parameters:**


* `Evaluator` The interpolation evaluator type. 




    
## Public Types Documentation




### typedef FieldMemCoeff 

_The type of the field containing the interpolation coefficients._ 
```C++
using InterpolationEvaluatorTraits< Evaluator >::FieldMemCoeff =  FieldMem<
            data_type,
            batched_coeff_idx_range_type<IdxRangeType>,
            typename Evaluator::memory_space>;
```




<hr>



### typedef FieldMemCoordEvaluation 

_The type of the field containing the coordinates where the interpolation is evaluated._ 
```C++
using InterpolationEvaluatorTraits< Evaluator >::FieldMemCoordEvaluation =  FieldMem<coord_type, IdxRangeType, typename Evaluator::memory_space>;
```




<hr>



### typedef FieldMemEvaluation 

_The type of the field where the evaluated values are saved._ 
```C++
using InterpolationEvaluatorTraits< Evaluator >::FieldMemEvaluation =  FieldMem<data_type, IdxRangeType, typename Evaluator::memory_space>;
```




<hr>



### typedef basis\_idx\_range\_type 

_The type of the ND index range of the basis (e.g. B-splines, Lagrange basis) used to define the interpolation._ 
```C++
using InterpolationEvaluatorTraits< Evaluator >::basis_idx_range_type =  typename Evaluator::basis_idx_range_type;
```




<hr>



### typedef batched\_coeff\_idx\_range\_type 

_Batched domain with the evaluation grid replaced by the coefficient grid(s)._ 
```C++
using InterpolationEvaluatorTraits< Evaluator >::batched_coeff_idx_range_type = 
            typename Evaluator::template batched_coeff_idx_range_type<D>;
```




<hr>



### typedef batched\_evaluation\_idx\_range\_type 

_Batched index range for the evaluation._ 
```C++
using InterpolationEvaluatorTraits< Evaluator >::batched_evaluation_idx_range_type = 
            typename Evaluator::template batched_evaluation_idx_range_type<
                    BatchedInterpolationIdxRange>;
```




<hr>



### typedef coeff\_idx\_range\_type 

_The type of the ND index range on which the interpolation coefficients are defined._ 
```C++
using InterpolationEvaluatorTraits< Evaluator >::coeff_idx_range_type =  typename Evaluator::coeff_idx_range_type;
```




<hr>



### typedef coord\_type 

_The ND coordinate type corresponding to the evaluation mesh._ 
```C++
using InterpolationEvaluatorTraits< Evaluator >::coord_type =  ddc::coordinate_of_t<typename evaluation_idx_range_type::discrete_element_type>;
```




<hr>



### typedef data\_type 

_The data type that the data is saved on._ 
```C++
using InterpolationEvaluatorTraits< Evaluator >::data_type =  typename Evaluator::data_type;
```




<hr>



### typedef deriv\_idx\_type 

_The type of the index describing the order of the derivatives in each dimension._ 
```C++
using InterpolationEvaluatorTraits< Evaluator >::deriv_idx_type =  typename detail::ToDerivIdx<
            typename evaluation_idx_range_type::discrete_element_type>::type;
```




<hr>



### typedef evaluation\_idx\_range\_type 

_The ND index range for the evaluation mesh._ 
```C++
using InterpolationEvaluatorTraits< Evaluator >::evaluation_idx_range_type =  typename Evaluator::evaluation_idx_range_type;
```




<hr>
## Public Static Functions Documentation




### function rank 

_The number of interpolation dimensions._ 
```C++
static inline std::size_t InterpolationEvaluatorTraits::rank () 
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/interpolation/i_interpolation_evaluator.hpp`

