

# Class BslAdvectionPolar

**template &lt;class FootFinder, class LogicalToPhysicalMapping, concepts::Interpolation Interpolator2D, ddc::concepts::type\_seq UnifyCentrePtPatches&gt;**



[**ClassList**](annotated.md) **>** [**BslAdvectionPolar**](classBslAdvectionPolar.md)



_Define an advection operator on 2D_ \((r, \theta)\) _domain._[More...](#detailed-description)

* `#include <bsl_advection_polar.hpp>`





































## Public Functions

| Type | Name |
| ---: | :--- |
|   | [**BslAdvectionPolar**](#function-bsladvectionpolar) (Interpolator2D const & interpolator\_2d, FootFinder & foot\_finder, LogicalToPhysicalMapping const & logical\_to\_physical\_mapping, std::optional&lt; IdxRangeBatched &gt; idx\_range\_advected\_points=std::nullopt) <br>_Instantiate an advection operator._  |
|  DFieldFDistribu | [**operator()**](#function-operator) (DFieldFDistribu allfdistribu, DVectorConstFieldAdvection advection\_field, double dt) const<br>_Advect a function over a time step dt with the given advection field along the physical directions._  |
|   | [**~BslAdvectionPolar**](#function-bsladvectionpolar) () = default<br> |


## Public Static Functions

| Type | Name |
| ---: | :--- |
|  void | [**advect\_on\_patch**](#function-advect_on_patch) (DField&lt; IdxRangeBatchedOnPatch, MemorySpace &gt; allfdistribu\_on\_patch, IdxRangeBatchedOnPatch const & idx\_range\_advected\_points, FindFoot const & find\_foot, Evaluator2D const & evaluator, DConstFieldCoeffs coefs) <br>_Advect the function on the points of one patch._  |
|  void | [**unify\_value\_at\_centre\_pt\_on\_patch**](#function-unify_value_at_centre_pt_on_patch) (DField&lt; IdxRangeBatchedOnPatch, MemorySpace &gt; values, double centre\_value) <br>_Replace the value at_ \((r=0, \theta)\) _point by the value at_\((r=0,0)\) _for all_\(\theta\) _._ |


























## Detailed Description


The advection operator uses a backward semi-Lagrangian method. The method is based on the property that the solution is constant along the characteristics.


For the following equation: 
\[\partial_t f(t,x) + A(t, x) \cdot \nabla_x f(t,x) = 0,\]



we write the characteristics: 
\[\partial_t X(t; s, x) = A(t, X(t; s, x)), \qquad \text{ with } X(s; s, x) = x.\]



Then the property gives us: 
\[f(t, x) = f(0, X(t; 0, x)), \quad \forall t.\]



So the first step of the advection operator is to compute the feet of the characteristics \(X(t; t+\Delta t, x_i)\) for each mesh point \(x_i\).


For the second step, we interpolate the function at the computed feet of the characteristics, and obtain the function at the next time step: \(f(t + \Delta t, x) = f(t, X(t; t+\Delta, x))\).


Different time integration methods are implemented to solve the equation of the characteristics. They are defined in the IPolarFootFinder class.


The feet can be advected on different domains (physical domain or pseudo-physical domain) which are determined in the [**PolarFootFinder**](classPolarFootFinder.md) operator.


The interpolation of the function is always done in the logical domain, where the interpolation is defined.


The operator can be used on a single patch or on a multipatch geometry. In the multipatch case the interpolation is a multipatch interpolation (e.g. MultipatchInterpolation2D), the foot finder acts on a MultipatchType of index ranges, and all the patches must be defined on the same logical continuous dimensions (e.g. onion geometries). The feet of the characteristics may then be located on a different patch from the mesh point.




**Template parameters:**


* `FootFinder` The operator which computes the feet of the characteristics. 
* `LogicalToPhysicalMapping` The mapping from the logical domain to the physical domain. 
* `Interpolator2D` The interpolation used to interpolate the function at the feet. 
* `UnifyCentrePtPatches` A TypeSeq of the patches on which the values at the centre point (r = 0) are unified after the advection. The values on all these patches are set to the value found at the first point of the first patch in the TypeSeq. If the TypeSeq is empty then the values are not unified. Such an empty TypeSeq is provided by bsl\_advection\_polar::UnifyCentrePtFalse. In the single patch case use bsl\_advection\_polar::UnifyCentrePtTrue to activate the central unification.



**See also:** IPolarFootFinder 



    
## Public Functions Documentation




### function BslAdvectionPolar 

_Instantiate an advection operator._ 
```C++
inline BslAdvectionPolar::BslAdvectionPolar (
    Interpolator2D const & interpolator_2d,
    FootFinder & foot_finder,
    LogicalToPhysicalMapping const & logical_to_physical_mapping,
    std::optional< IdxRangeBatched > idx_range_advected_points=std::nullopt
) 
```





**Parameters:**


* `interpolator_2d` The interpolation object used to interpolate the function once at the feet of the characteristics. 
* `foot_finder` An IFootFinder which computes the feet of the characteristics. 
* `logical_to_physical_mapping` The mapping function from the logical domain to the physical domain. 
* `idx_range_advected_points` The index range of the parts of the distribution function which are modified. This allows regions (e.g. boundary regions) to remain constant. 




        

<hr>



### function operator() 

_Advect a function over a time step dt with the given advection field along the physical directions._ 
```C++
inline DFieldFDistribu BslAdvectionPolar::operator() (
    DFieldFDistribu allfdistribu,
    DVectorConstFieldAdvection advection_field,
    double dt
) const
```





**Parameters:**


* `allfdistribu` A Field containing the values of the function we want to advect. 
* `advection_field` A field of vectors defined on the Cartesian basis containing the values of the advection field at each point on the logical grid. 
* `dt` A time step used.



**Returns:**

A Field to allfdistribu advected on the time step given. 





        

<hr>



### function ~BslAdvectionPolar 

```C++
BslAdvectionPolar::~BslAdvectionPolar () = default
```




<hr>
## Public Static Functions Documentation




### function advect\_on\_patch 

_Advect the function on the points of one patch._ 
```C++
template<class IdxRangeBatchedOnPatch, class FindFoot>
static inline void BslAdvectionPolar::advect_on_patch (
    DField< IdxRangeBatchedOnPatch, MemorySpace > allfdistribu_on_patch,
    IdxRangeBatchedOnPatch const & idx_range_advected_points,
    FindFoot const & find_foot,
    Evaluator2D const & evaluator,
    DConstFieldCoeffs coefs
) 
```



The function at each point is replaced by the interpolation of the function at the foot of the characteristic. The foot may be located on another patch. In the single patch case, this function is called once on the whole index range.


This function must be public to be used in a Kokkos lambda on GPU.




**Parameters:**


* `allfdistribu_on_patch` The values of the function on the patch. 
* `idx_range_advected_points` The batched index range of the advected points on the patch. 
* `find_foot` The elementwise operator which computes the foot of the characteristic of each point. 
* `evaluator` The evaluator of the interpolation. 
* `coefs` The interpolation coefficients of the function (on all patches). 




        

<hr>



### function unify\_value\_at\_centre\_pt\_on\_patch 

_Replace the value at_ \((r=0, \theta)\) _point by the value at_\((r=0,0)\) _for all_\(\theta\) _._
```C++
template<class IdxRangeBatchedOnPatch>
static inline void BslAdvectionPolar::unify_value_at_centre_pt_on_patch (
    DField< IdxRangeBatchedOnPatch, MemorySpace > values,
    double centre_value
) 
```



For polar geometry, to ensure continuity at the centre point, we have to be sure that all the points for \(r = 0\) have the same value. As the computation of the values of a table can induces machine errors, this function is useful to reset the values at the central point at the same value.


This function is only available on a single patch.




**Parameters:**


* `values` The table of values we want to unify at the central point. 
* `centre_value` The value at the central point. 




        

<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/advection/bsl_advection_polar.hpp`

