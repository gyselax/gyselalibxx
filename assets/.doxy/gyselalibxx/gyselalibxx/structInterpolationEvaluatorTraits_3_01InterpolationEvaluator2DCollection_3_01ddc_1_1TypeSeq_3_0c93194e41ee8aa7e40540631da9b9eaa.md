

# Struct InterpolationEvaluatorTraits&lt; InterpolationEvaluator2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Evaluators... &gt;, PatchLocator, ExtrapolationRule &gt; &gt;

**template &lt;class... Patches, class... Evaluators, class PatchLocator, class [**ExtrapolationRule**](namespaceExtrapolationRule.md)&gt;**



[**ClassList**](annotated.md) **>** [**InterpolationEvaluatorTraits&lt; InterpolationEvaluator2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Evaluators... &gt;, PatchLocator, ExtrapolationRule &gt; &gt;**](structInterpolationEvaluatorTraits_3_01InterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_0c93194e41ee8aa7e40540631da9b9eaa.md)



_Specialisation of_ [_**InterpolationEvaluatorTraits**_](structInterpolationEvaluatorTraits.md) _for_[_**InterpolationEvaluator2DCollection**_](classInterpolationEvaluator2DCollection.md) _._[More...](#detailed-description)

* `#include <interpolation_evaluator_2d_collection.hpp>`

















## Public Types

| Type | Name |
| ---: | :--- |
| typedef MultipatchFieldMem&lt; [**data\_type**](structInterpolationEvaluatorTraits_3_01InterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_0c93194e41ee8aa7e40540631da9b9eaa.md#typedef-data_type), [**batched\_coeff\_idx\_range\_type**](structInterpolationEvaluatorTraits_3_01InterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_0c93194e41ee8aa7e40540631da9b9eaa.md#typedef-batched_coeff_idx_range_type)&lt; MultipatchIdxRangeType &gt;, memory\_space &gt; | [**FieldMemCoeff**](#typedef-fieldmemcoeff)  <br>_The MultipatchField type containing the interpolation coefficients of each patch._  |
| typedef MultipatchFieldMem&lt; [**coord\_type**](structInterpolationEvaluatorTraits_3_01InterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_0c93194e41ee8aa7e40540631da9b9eaa.md#typedef-coord_type), MultipatchIdxRangeType, memory\_space &gt; | [**FieldMemCoordEvaluation**](#typedef-fieldmemcoordevaluation)  <br>_The MultipatchField type containing the coordinates where the interpolation is evaluated on each patch._  |
| typedef MultipatchFieldMem&lt; [**data\_type**](structInterpolationEvaluatorTraits_3_01InterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_0c93194e41ee8aa7e40540631da9b9eaa.md#typedef-data_type), MultipatchIdxRangeType, memory\_space &gt; | [**FieldMemEvaluation**](#typedef-fieldmemevaluation)  <br>_The MultipatchField type where the evaluated values of each patch are saved._  |
| typedef detail::MultipatchType&lt; PatchOrdering, ddc::TypeSeq&lt; typename [**InterpolationEvaluatorTraits**](structInterpolationEvaluatorTraits.md)&lt; Evaluators &gt;::basis\_idx\_range\_type... &gt; &gt; | [**basis\_idx\_range\_type**](#typedef-basis_idx_range_type)  <br>_The MultipatchType of the index ranges of the bases used to define the interpolations._  |
| typedef detail::MultipatchType&lt; PatchOrdering, ddc::TypeSeq&lt; typename [**InterpolationEvaluatorTraits**](structInterpolationEvaluatorTraits.md)&lt; Evaluators &gt;:: template [**batched\_coeff\_idx\_range\_type**](structInterpolationEvaluatorTraits_3_01InterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_0c93194e41ee8aa7e40540631da9b9eaa.md#typedef-batched_coeff_idx_range_type)&lt; typename MultipatchIdxRangeBatched::template TypeOnPatch&lt; Patches &gt; &gt;... &gt; &gt; | [**batched\_coeff\_idx\_range\_type**](#typedef-batched_coeff_idx_range_type)  <br>_Multi-patch batched domain with the evaluation grids replaced by the coefficient grids._  |
| typedef detail::MultipatchType&lt; PatchOrdering, ddc::TypeSeq&lt; typename [**InterpolationEvaluatorTraits**](structInterpolationEvaluatorTraits.md)&lt; Evaluators &gt;:: template [**batched\_evaluation\_idx\_range\_type**](structInterpolationEvaluatorTraits_3_01InterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_0c93194e41ee8aa7e40540631da9b9eaa.md#typedef-batched_evaluation_idx_range_type)&lt; typename MultipatchIdxRangeBatched::template TypeOnPatch&lt; Patches &gt; &gt;... &gt; &gt; | [**batched\_evaluation\_idx\_range\_type**](#typedef-batched_evaluation_idx_range_type)  <br>_Multi-patch batched index range for the evaluation._  |
| typedef detail::MultipatchType&lt; PatchOrdering, ddc::TypeSeq&lt; typename [**InterpolationEvaluatorTraits**](structInterpolationEvaluatorTraits.md)&lt; Evaluators &gt;::coeff\_idx\_range\_type... &gt; &gt; | [**coeff\_idx\_range\_type**](#typedef-coeff_idx_range_type)  <br>_The MultipatchType of the index ranges on which the interpolation coefficients are defined._  |
| typedef typename [**Evaluator::coord\_type**](classInterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Tyd0245b5be4db6de549c4015b188c4106.md#typedef-coord_type) | [**coord\_type**](#typedef-coord_type)  <br>_The 2D coordinate type corresponding to the evaluation meshes (identical on all patches)._  |
| typedef typename [**Evaluator::data\_type**](classInterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Tyd0245b5be4db6de549c4015b188c4106.md#typedef-data_type) | [**data\_type**](#typedef-data_type)  <br>_The data type that the data is saved on._  |
| typedef typename [**InterpolationEvaluatorTraits**](structInterpolationEvaluatorTraits.md)&lt; FirstEvaluator &gt;::deriv\_idx\_type | [**deriv\_idx\_type**](#typedef-deriv_idx_type)  <br>_The type of the index describing the order of the derivatives in each dimension (identical on all patches)._  |
| typedef detail::MultipatchType&lt; PatchOrdering, ddc::TypeSeq&lt; typename [**InterpolationEvaluatorTraits**](structInterpolationEvaluatorTraits.md)&lt; Evaluators &gt;::evaluation\_idx\_range\_type... &gt; &gt; | [**evaluation\_idx\_range\_type**](#typedef-evaluation_idx_range_type)  <br>_The MultipatchType of the index ranges of the evaluation meshes._  |






















## Public Static Functions

| Type | Name |
| ---: | :--- |
|  std::size\_t | [**rank**](#function-rank) () <br>_The number of interpolation dimensions._  |


























## Detailed Description


The index ranges are MultipatchType objects containing an index range on each patch and the field types ([**FieldMemEvaluation**](structInterpolationEvaluatorTraits_3_01InterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_0c93194e41ee8aa7e40540631da9b9eaa.md#typedef-fieldmemevaluation), CoeffField and [**FieldMemCoordEvaluation**](structInterpolationEvaluatorTraits_3_01InterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_0c93194e41ee8aa7e40540631da9b9eaa.md#typedef-fieldmemcoordevaluation)) are MultipatchField objects containing a field on each patch. This allows [**InterpolationEvaluator2DCollection**](classInterpolationEvaluator2DCollection.md) to be used as a concepts::InterpolationEvaluator.




**Template parameters:**


* `Patches` The patches. 
* `Evaluators` The 2D interpolation evaluators on each patch, in the same order as the patches. 
* `PatchLocator` A operator that finds the patch where a given coordinate is physically located. 
* [**ExtrapolationRule**](namespaceExtrapolationRule.md) The extrapolation rule type for outside of the global domain. 




    
## Public Types Documentation




### typedef FieldMemCoeff 

_The MultipatchField type containing the interpolation coefficients of each patch._ 
```C++
using InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::FieldMemCoeff =  MultipatchFieldMem<
            data_type,
            batched_coeff_idx_range_type<MultipatchIdxRangeType>,
            memory_space>;
```




<hr>



### typedef FieldMemCoordEvaluation 

_The MultipatchField type containing the coordinates where the interpolation is evaluated on each patch._ 
```C++
using InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::FieldMemCoordEvaluation =  MultipatchFieldMem<coord_type, MultipatchIdxRangeType, memory_space>;
```




<hr>



### typedef FieldMemEvaluation 

_The MultipatchField type where the evaluated values of each patch are saved._ 
```C++
using InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::FieldMemEvaluation =  MultipatchFieldMem<data_type, MultipatchIdxRangeType, memory_space>;
```




<hr>



### typedef basis\_idx\_range\_type 

_The MultipatchType of the index ranges of the bases used to define the interpolations._ 
```C++
using InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::basis_idx_range_type =  detail::MultipatchType<
            PatchOrdering,
            ddc::TypeSeq<
                    typename InterpolationEvaluatorTraits<Evaluators>::basis_idx_range_type...>>;
```




<hr>



### typedef batched\_coeff\_idx\_range\_type 

_Multi-patch batched domain with the evaluation grids replaced by the coefficient grids._ 
```C++
using InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::batched_coeff_idx_range_type =  detail::MultipatchType<
            PatchOrdering,
            ddc::TypeSeq<typename InterpolationEvaluatorTraits<Evaluators>::
                                 template batched_coeff_idx_range_type<
                                         typename MultipatchIdxRangeBatched::template TypeOnPatch<
                                                 Patches>>...>>;
```




<hr>



### typedef batched\_evaluation\_idx\_range\_type 

_Multi-patch batched index range for the evaluation._ 
```C++
using InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::batched_evaluation_idx_range_type =  detail::MultipatchType<
            PatchOrdering,
            ddc::TypeSeq<typename InterpolationEvaluatorTraits<Evaluators>::
                                 template batched_evaluation_idx_range_type<
                                         typename MultipatchIdxRangeBatched::template TypeOnPatch<
                                                 Patches>>...>>;
```




<hr>



### typedef coeff\_idx\_range\_type 

_The MultipatchType of the index ranges on which the interpolation coefficients are defined._ 
```C++
using InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::coeff_idx_range_type =  detail::MultipatchType<
            PatchOrdering,
            ddc::TypeSeq<
                    typename InterpolationEvaluatorTraits<Evaluators>::coeff_idx_range_type...>>;
```




<hr>



### typedef coord\_type 

_The 2D coordinate type corresponding to the evaluation meshes (identical on all patches)._ 
```C++
using InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::coord_type =  typename Evaluator::coord_type;
```




<hr>



### typedef data\_type 

_The data type that the data is saved on._ 
```C++
using InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::data_type =  typename Evaluator::data_type;
```




<hr>



### typedef deriv\_idx\_type 

_The type of the index describing the order of the derivatives in each dimension (identical on all patches)._ 
```C++
using InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::deriv_idx_type =  typename InterpolationEvaluatorTraits<FirstEvaluator>::deriv_idx_type;
```




<hr>



### typedef evaluation\_idx\_range\_type 

_The MultipatchType of the index ranges of the evaluation meshes._ 
```C++
using InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::evaluation_idx_range_type =  detail::MultipatchType<
            PatchOrdering,
            ddc::TypeSeq<typename InterpolationEvaluatorTraits<
                    Evaluators>::evaluation_idx_range_type...>>;
```




<hr>
## Public Static Functions Documentation




### function rank 

_The number of interpolation dimensions._ 
```C++
static inline std::size_t InterpolationEvaluatorTraits< InterpolationEvaluator2DCollection< ddc::TypeSeq< Patches... >, ddc::TypeSeq< Evaluators... >, PatchLocator, ExtrapolationRule > >::rank () 
```




<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/interpolation/interpolation_evaluator_2d_collection.hpp`

