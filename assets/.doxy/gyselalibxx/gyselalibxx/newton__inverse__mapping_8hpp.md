

# File newton\_inverse\_mapping.hpp



[**FileList**](files.md) **>** [**coord\_transformations**](dir_67161c4ffadea73fddf46ea451c2f62c.md) **>** [**newton\_inverse\_mapping.hpp**](newton__inverse__mapping_8hpp.md)

[Go to the source code of this file](newton__inverse__mapping_8hpp_source.md)



* `#include <source_location>`
* `#include <type_traits>`
* `#include <ddc/ddc.hpp>`
* `#include "coord_transformation_tools.hpp"`
* `#include "ddc_aliases.hpp"`
* `#include "indexed_tensor.hpp"`
* `#include "l_norm_tools.hpp"`
* `#include "math_tools.hpp"`
* `#include "tensor.hpp"`
* `#include "tensor_common.hpp"`













## Namespaces

| Type | Name |
| ---: | :--- |
| namespace | [**newton\_inverse\_mapping\_detail**](namespacenewton__inverse__mapping__detail.md) <br> |
























## Public Functions

| Type | Name |
| ---: | :--- |
|  void | [**newton\_inverse\_mapping**](#function-newton_inverse_mapping) (ExecSpace exec\_space, Kokkos::View&lt; typename Mapping::CoordArg \*, typename ExecSpace::memory\_space &gt; coords\_out, Mapping const & mapping, Kokkos::View&lt; typename Mapping::CoordResult const \*, typename ExecSpace::memory\_space &gt; coords\_in, InitialGuess const & initial\_guess, DomainRestriction const & restrict\_to\_domain, double tolerance=1e-12, int max\_iterations=50) <br>_Invert a non-analytical mapping at a set of points using a Newton iterative scheme._  |




























## Public Functions Documentation




### function newton\_inverse\_mapping 

_Invert a non-analytical mapping at a set of points using a Newton iterative scheme._ 
```C++
template<class ExecSpace, concepts::MappingWithJacobian Mapping, class InitialGuess, class DomainRestriction>
void newton_inverse_mapping (
    ExecSpace exec_space,
    Kokkos::View< typename Mapping::CoordArg *, typename ExecSpace::memory_space > coords_out,
    Mapping const & mapping,
    Kokkos::View< typename Mapping::CoordResult const *, typename ExecSpace::memory_space > coords_in,
    InitialGuess const & initial_guess,
    DomainRestriction const & restrict_to_domain,
    double tolerance=1e-12,
    int max_iterations=50
) 
```



For each coordinate \(x^*\) in coords\_in, this function searches for the coordinate \(q\) such that \(\mathcal{F}(q) = x^*\), where \(\mathcal{F}\) is the mapping. The Newton iteration is: \(q_{n+1} = q_n - J^{-1}(q_n) (\mathcal{F}(q_n) - x^*)\), where \(J\) is the Jacobian matrix of the mapping.


The iteration starts from initial\_guess( \(x^*\)). After each step the coordinate \(q_n\) is passed through restrict\_to\_domain, which must bring it back into the domain of definition of the mapping (e.g. by clamping along non-periodic dimensions). This is necessary because derivatives of interpolated functions cannot be evaluated outside their domain.




**Warning:**

This function is **very expensive** and its use is **strongly discouraged**. Every Newton iteration requires several evaluations of the mapping and of its Jacobian matrix at every point. Before using this function consider whether:
* an analytical mapping (with get\_inverse\_mapping()) could be used instead;
* the calculation could be carried out in the logical coordinates directly so that no inversion is needed.




Convergence is not guaranteed: it depends on the quality of the initial guess and on the regularity of the mapping. In particular the initial guess should not lie at a point where the Jacobian matrix is singular (e.g. the O-point of a polar mapping). If a point does not converge within max\_iterations iterations, or if a singular Jacobian matrix is encountered, the program is aborted. If a point lies outside the image of the mapping, the iteration cannot converge.




**Parameters:**


* `exec_space` The execution space where the calculation should be carried out. 
* `coords_out` A 1D view of the coordinates in the domain of the mapping (Mapping::CoordArg) whose images are coords\_in. It must have the same extent as coords\_in. 
* `mapping` The mapping to be inverted. It must provide a Jacobian matrix. 
* `coords_in` A 1D view of the coordinates in the image of the mapping (Mapping::CoordResult) which should be inverted. 
* `initial_guess` A functor callable on the execution space which takes a Mapping::CoordResult and returns an approximation of its preimage (a Mapping::CoordArg). 
* `restrict_to_domain` A functor callable on the execution space which takes a Mapping::CoordArg and a Mapping::CoordResult and returns an equivalent Mapping::CoordArg defined inside the domain of the mapping (e.g. considering periodicity). 
* `tolerance` The tolerance on the infinity norm of the residual \(\mathcal{F}(q) - x^*\). The result coordinates of the mapping must be orthonormal (e.g. Cartesian) so that this is a distance in physical space. 
* `max_iterations` The maximum number of Newton iterations allowed for each point. 




        

<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/coord_transformations/newton_inverse_mapping.hpp`

