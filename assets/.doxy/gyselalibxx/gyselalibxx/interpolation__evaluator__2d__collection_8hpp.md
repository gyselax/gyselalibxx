

# File interpolation\_evaluator\_2d\_collection.hpp



[**FileList**](files.md) **>** [**interpolation**](dir_54175eb71bf3bdb1ca864f2a0d352472.md) **>** [**interpolation\_evaluator\_2d\_collection.hpp**](interpolation__evaluator__2d__collection_8hpp.md)

[Go to the source code of this file](interpolation__evaluator__2d__collection_8hpp_source.md)



* `#include <cassert>`
* `#include <utility>`
* `#include <ddc/kernels/splines.hpp>`
* `#include "ddc_aliases.hpp"`
* `#include "ddc_helper.hpp"`
* `#include "deriv_details.hpp"`
* `#include "i_interpolation_evaluator.hpp"`
* `#include "multipatch_field_mem.hpp"`
* `#include "multipatch_type.hpp"`
* `#include "spline_interpolation.hpp"`
* `#include "types.hpp"`
* `#include "utils_patch_locators.hpp"`
* `#include "view.hpp"`















## Classes

| Type | Name |
| ---: | :--- |
| class | [**InterpolationEvaluator2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Evaluators... &gt;, PatchLocator, ExtrapolationRule &gt;**](classInterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Tyd0245b5be4db6de549c4015b188c4106.md) &lt;Patches, Evaluators, class PatchLocator, class [**ExtrapolationRule**](namespaceExtrapolationRule.md)&gt;<br>_A class to evaluate all the interpolations of all the patches at once._  |
| struct | [**GridCoordProvider**](structInterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Tc70659a7308b3bd18c954bafb2537ce4.md) <br>_A tool providing the default coordinates at which the interpolations are evaluated or differentiated: the coordinates of the grid points of the mesh on which the values are defined (ddc::coordinate(idx)). Must be public for functions on GPU._  |
| struct | [**InterpolationEvaluatorTraits&lt; InterpolationEvaluator2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Evaluators... &gt;, PatchLocator, ExtrapolationRule &gt; &gt;**](structInterpolationEvaluatorTraits_3_01InterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_0c93194e41ee8aa7e40540631da9b9eaa.md) &lt;Patches, Evaluators, class PatchLocator, class [**ExtrapolationRule**](namespaceExtrapolationRule.md)&gt;<br>_Specialisation of_ [_**InterpolationEvaluatorTraits**_](structInterpolationEvaluatorTraits.md) _for_[_**InterpolationEvaluator2DCollection**_](classInterpolationEvaluator2DCollection.md) _._ |



















































------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/multipatch/interpolation/interpolation_evaluator_2d_collection.hpp`

