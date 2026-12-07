# Spline on multipatch geometry

This directory defines structures and methods to deal with different splines on every patches.
The multi-patch patch operators implemented are

- [Multi-patch extrapolation rules](#multi-patch-extrapolation-rules) - Definition of extrapolation rules depending on the geometries for `InterpolationEvaluator2DCollection`.
- [Multi-patch spline builder](#multi-patch-extrapolation-rules) - Definition of `MultipatchSplineBuilder2D`. 

The spline builders and evaluators can be applied on every patch using `InterpolationBuilderCollection`, `InterpolationBuilder2DCollection` and `InterpolationEvaluator2DCollection` (see [multipatch interpolation](./../interpolation/README.md)).

## Multi-patch extrapolation rules

To evaluate at a given coordinate outside the domain, extrapolation rules have been implemented. They are declined according to the geometry:

- `NullExtrapolationRule`: general for every geometry and every interpolation method. It sets the values at zero for every coordinates outside the domain.

- `ConstantExtrapolationRuleOnion`: specialised for onion geometries (see `OnionPatchLocator` and [Connectivity](./../connectivity/README.md)) and spline interpolations. It calls `ddc::ConstantExtrapolationRule` to evaluate the outside coordinate.
 Two areas are considered as outside: with radius inferior to the minimum radius and with radius superior to the maximum radius.

## Multi-patch spline builders

To construct the multi-patch spline representation of a function using Hermite boundary conditions as closure conditions, we may need to compute the interface derivatives before building the spline. `MultipatchSplineBuilder2D` collects local spline builders in an `InterpolationBuilder2DCollection` and interface derivative calculators (of type `InterfacesDerivativeCalculator` or `InterfacesExactDerivativeCalculator`). 
To instantiate it, we provide `DerivApproxType` and a type sequence of `DerivPerp` or `CrossDeriv`. This sequence defines the sorted steps of the algorithm to compute all the interface derivatives. 
Currently, we are working on conforming multi-patch domains, so the algorithm is simpler: first we compute all the first derivatives, then the needed cross-derivatives. On non-conforming multi-patch domains, this may change if we use `DerivApproxType::EXACT`.

There are two types of `DerivApproxType`: 
| `DerivApproxType` | Derivative calculator type |
| ----------------- | ---------------------------|
| `APPROXIMATION` | `InterfacesDerivativeCalculator` | 
| `EXACT` | `InterfacesExactDerivativeCalculator` | 

For `DerivApproxType::APPROXIMATION`, we only need to provide a grid direction to `DerivPerp` and `CrossDeriv`. 

```cpp
// To compute the first derivatives along the mesh lines given by the direction of GridX<1>.
using DerivStep1 = DerivPerp<GridX<1>>; 
// ...
// To compute the cross-derivatives along the mesh lines given by the direction of GridY<1>.
using DerivStepN = CrossDeriv<GridY<1>>; 
```

For `DerivApproxType::EXACT`, `InterfacesExactDerivativeCalculator` needs to know the closure conditions we set at the left boundary of the first patch and the right boundary of the last patch (see [interface\_derivatives](../interface_derivatives/README.md)). This is provided by `DerivPerp` and `CrossDeriv`. By default, the closure conditions are `ddc::SplineBuilderClosure::GREVILLE`. 

```cpp
// To compute the first derivatives along the mesh lines given by the direction of GridX<1>.
using DerivStep1 = DerivPerp<GridX<1>, ddc::SplineBuilderClosure::HERMITE, ddc::SplineBuilderClosure::GREVILLE>; 
// ...
// To compute the cross-derivatives along the mesh lines given by the direction of GridY<1>.
using DerivStepN = CrossDeriv<GridY<1>, ddc::SplineBuilderClosure::PERIODIC, ddc::SplineBuilderClosure::PERIODIC>; 
```

To instantiate `MultipatchSplineBuilder2D`, we provide a list of local builders or directly an `InterpolationBuilder2DCollection`. The order of the builders follows the order of the patches in `Connectivity::all_patches`. We also provide (not needed if `DerivsToCompute` is empty) a list of derivative calculators. The order follows the order given by `DerivsToCompute` without duplication: e.g. if `GridX<1>` appears in `DerivPerp` and `CrossDeriv`, we do not add a second time the associated derivative calculator to `CrossDeriv<GridX<1>>` to the list. 

```cpp
// Sequence of ordered grid directions to compute the derivatives.
using DerivsToCompute = ddc::TypeSeq<
        DerivPerp<GridX<1>>,    // Step 1
        DerivPerp<GridX<4>>,    // Step 2
        ...,                    // ... 
        CrossDeriv<GridY<1>>,   // Step N
        CrossDeriv<GridY<2>>,   // Step N+1
        ...>;                   // ... 

MultipatchSplineBuilder2D<
        LocalSplineBuilder,                 // Local spline builder templated on the patch.
        Connectivity,                       // MultipatchConnectivity type. 
        DerivsToCompute,                    // [Default: ddc::TypeSeq<>]
        DerivApproxType::APPROXIMATION>     // [Default: DerivApproxType::APPROXIMATION] 
        builders(
                builder_P1,
                builder_P2,
                ...,                        // List of local builders, or we can provide a InterpolationBuilder2DCollection.
                deriv_calculator_type1,
                deriv_calculator_type2,
                ...);                       // List of derivative calculators (sorted). 
```

We apply `MultipatchSplineBuilder2D` as the mono-patch operator (`ddc::SplineBuilder2D`). It computes the derivatives following the order defined by `DerivsToCompute` (if not empty), and call the stored `InterpolationBuilder2DCollection::operator()`. 

```cpp
MultipatchDField<MultipatchIdxRangeBS> splines (...); 
MultipatchDDerivField<MultipatchIdxRangeDeriv> functions_and_deriv (...); 

// initialisation of the values of functions_and_deriv...

builders(splines, get_const_field(functions_and_deriv)); 
```

## Contents

- `constant_extrapolation_rules_onion.hpp`: Define `ConstantExtrapolationRuleOnion`, constant extrapolation rule for onion geometries.
- `multipatch_spline_builder_2d.hpp`: Define `MultipatchSplineBuilder2D`, a multi-patch spline builder that pre-compute the interface derivatives. 
- `null_extrapolation_rules.hpp`: Define `NullExtrapolationRule`, a null extrapolation rule for every geometry.  
