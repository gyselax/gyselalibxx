

# Namespace ndEval



[**Namespace List**](namespaces.md) **>** [**ndEval**](namespacendEval.md)










































## Public Functions

| Type | Name |
| ---: | :--- |
|  void | [**deriv**](#function-deriv) (Evaluator const & evaluator, VectorFieldType output, CoeffFieldType coeffs) <br>_Compute first-order partial derivatives of a scalar function as a_ [_**VectorField**_](classVectorField.md) _._ |
|  void | [**deriv**](#function-deriv) (Evaluator const & evaluator, VectorFieldType output, CoordFieldType coords, CoeffFieldType coeffs) <br>_Compute first-order partial derivatives at explicit coordinates as a_ [_**VectorField**_](classVectorField.md) _._ |
|  KOKKOS\_FUNCTION [**Tensor**](classTensor.md)&lt; typename [**InterpolationEvaluatorTraits**](structInterpolationEvaluatorTraits.md)&lt; Evaluator &gt;::data\_type, vector\_index\_set\_t&lt; VectorConstFieldType &gt; &gt; | [**evaluate**](#function-evaluate) (Evaluator const & evaluator, CoordType const & coord, VectorConstFieldType coeffs) <br>_Evaluate an ND interpolation at a single coordinate on each component of a_ [_**VectorField**_](classVectorField.md) _._ |
|  void | [**evaluate**](#function-evaluate) (Evaluator const & evaluator, VectorFieldType output, VectorConstFieldType coeffs) <br>_Evaluate an ND interpolation on each component of a_ [_**VectorField**_](classVectorField.md) _._ |
|  void | [**evaluate**](#function-evaluate) (Evaluator const & evaluator, VectorFieldType output, CoordFieldType coords, VectorConstFieldType coeffs) <br>_Evaluate an ND interpolation at explicit coordinates on each component of a_ [_**VectorField**_](classVectorField.md) _._ |




























## Public Functions Documentation




### function deriv 

_Compute first-order partial derivatives of a scalar function as a_ [_**VectorField**_](classVectorField.md) _._
```C++
template<concepts::InterpolationEvaluator Evaluator, class VectorFieldType, class CoeffFieldType>
void ndEval::deriv (
    Evaluator const & evaluator,
    VectorFieldType output,
    CoeffFieldType coeffs
) 
```



For each dimension `VectorDim` in the vector index set of `VectorFieldType`, evaluates the first derivative of the scalar function defined by `coeffs` in the direction `VectorDim::Dual`, storing the result in the corresponding component of `output:` 
```C++
evaluator.deriv(Idx<ddc::Deriv<typename VectorDim::Dual>>(1),
                ddcHelper::get<VectorDim>(output), coeffs);
```



This is the [**VectorField**](classVectorField.md) counterpart of `evaluator.deriv(deriv_order, eval, coeffs)`, computing partial derivatives in all directions simultaneously.




**Template parameters:**


* `Evaluator` A class satisfying `concepts::InterpolationEvaluator`. 
* `VectorFieldType` A vector field in which the derivatives are saved. Each dimension labelling its components must be covariant and expose a `Dual` type identifying the continuous dimension in which the derivative is taken. 
* `CoeffFieldType` A field of constant scalar interpolation coefficients.



**Parameters:**


* `evaluator` The ND interpolation evaluator. 
* `output` On output, each component holds the first partial derivative of the scalar function in the direction `VectorDim::Dual`. 
* `coeffs` The scalar interpolation coefficients. 




        

<hr>



### function deriv 

_Compute first-order partial derivatives at explicit coordinates as a_ [_**VectorField**_](classVectorField.md) _._
```C++
template<concepts::InterpolationEvaluator Evaluator, class VectorFieldType, class CoordFieldType, class CoeffFieldType>
void ndEval::deriv (
    Evaluator const & evaluator,
    VectorFieldType output,
    CoordFieldType coords,
    CoeffFieldType coeffs
) 
```



For each dimension `VectorDim` in the vector index set of `VectorFieldType`, evaluates the first derivative of the scalar function defined by `coeffs` in the direction `VectorDim::Dual` at positions given by `coords`, storing the result in the corresponding component of `output:` 
```C++
evaluator.deriv(Idx<ddc::Deriv<typename VectorDim::Dual>>(1),
                ddcHelper::get<VectorDim>(output), coords, coeffs);
```



This is the [**VectorField**](classVectorField.md) counterpart of `evaluator.deriv(deriv_order, eval, coords, coeffs)`.




**Template parameters:**


* `Evaluator` A class satisfying `concepts::InterpolationEvaluator`. 
* `VectorFieldType` A vector field in which the derivatives are saved. Each dimension labelling its components must be covariant and expose a `Dual` type identifying the continuous dimension in which the derivative is taken. 
* `CoordFieldType` A field of constant evaluation coordinates. 
* `CoeffFieldType` A field of constant scalar interpolation coefficients.



**Parameters:**


* `evaluator` The ND interpolation evaluator. 
* `output` On output, each component holds the first partial derivative of the scalar function in the direction `VectorDim::Dual`. 
* `coords` The evaluation coordinates. 
* `coeffs` The scalar interpolation coefficients. 




        

<hr>



### function evaluate 

_Evaluate an ND interpolation at a single coordinate on each component of a_ [_**VectorField**_](classVectorField.md) _._
```C++
template<concepts::InterpolationEvaluator Evaluator, class CoordType, class VectorConstFieldType>
KOKKOS_FUNCTION Tensor < typename InterpolationEvaluatorTraits < Evaluator >::data_type, vector_index_set_t< VectorConstFieldType > > ndEval::evaluate (
    Evaluator const & evaluator,
    CoordType const & coord,
    VectorConstFieldType coeffs
) 
```



For each dimension `VectorDim` in the vector index set of `VectorConstFieldType`, calls 
```C++
evaluator(coord, ddcHelper::get<VectorDim>(coeffs));
```
 and packs the results into the returned Vector.


This is the [**VectorField**](classVectorField.md) counterpart of `evaluator.operator()(coord, coeffs)`.




**Template parameters:**


* `Evaluator` A class satisfying `concepts::InterpolationEvaluator`. 
* `CoordType` The type of the coordinate (a tagged vector). 
* `VectorConstFieldType` A vector field of constant interpolation coefficients.



**Parameters:**


* `evaluator` The ND interpolation evaluator. 
* `coord` The coordinate at which the interpolation is evaluated. 
* `coeffs` The interpolation coefficients for each vector component.



**Returns:**

The interpolated value of each vector component at `coord`. 





        

<hr>



### function evaluate 

_Evaluate an ND interpolation on each component of a_ [_**VectorField**_](classVectorField.md) _._
```C++
template<concepts::InterpolationEvaluator Evaluator, class VectorFieldType, class VectorConstFieldType>
void ndEval::evaluate (
    Evaluator const & evaluator,
    VectorFieldType output,
    VectorConstFieldType coeffs
) 
```



For each dimension `VectorDim` in the vector index set of `VectorFieldType`, calls 
```C++
evaluator(ddcHelper::get<VectorDim>(output), ddcHelper::get<VectorDim>(coeffs));
```



This is the [**VectorField**](classVectorField.md) counterpart of `evaluator.operator()(eval, coeffs)`.




**Template parameters:**


* `Evaluator` A class satisfying `concepts::InterpolationEvaluator`. 
* `VectorFieldType` A vector field in which the evaluations are saved. 
* `VectorConstFieldType` A vector field of constant interpolation coefficients.



**Parameters:**


* `evaluator` The ND interpolation evaluator. 
* `output` On output, the interpolated values for each vector component. 
* `coeffs` The interpolation coefficients for each vector component. 




        

<hr>



### function evaluate 

_Evaluate an ND interpolation at explicit coordinates on each component of a_ [_**VectorField**_](classVectorField.md) _._
```C++
template<concepts::InterpolationEvaluator Evaluator, class VectorFieldType, class CoordFieldType, class VectorConstFieldType>
void ndEval::evaluate (
    Evaluator const & evaluator,
    VectorFieldType output,
    CoordFieldType coords,
    VectorConstFieldType coeffs
) 
```



For each dimension `VectorDim` in the vector index set of `VectorFieldType`, calls 
```C++
evaluator(ddcHelper::get<VectorDim>(output), coords, ddcHelper::get<VectorDim>(coeffs));
```



This is the [**VectorField**](classVectorField.md) counterpart of `evaluator.operator()(eval, coords, coeffs)`.




**Template parameters:**


* `Evaluator` A class satisfying `concepts::InterpolationEvaluator`. 
* `VectorFieldType` A vector field in which the evaluations are saved. 
* `CoordFieldType` A field of constant evaluation coordinates. 
* `VectorConstFieldType` A vector field of constant interpolation coefficients.



**Parameters:**


* `evaluator` The ND interpolation evaluator. 
* `output` On output, the interpolated values for each vector component. 
* `coords` The evaluation coordinates. 
* `coeffs` The interpolation coefficients for each vector component. 




        

<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/interpolation/vector_field_evaluation.hpp`

