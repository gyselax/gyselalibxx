

# Namespace ddcHelper



[**Namespace List**](namespaces.md) **>** [**ddcHelper**](namespaceddcHelper.md)




















## Classes

| Type | Name |
| ---: | :--- |
| class | [**NonUniformInterpolationPoints**](classddcHelper_1_1NonUniformInterpolationPoints.md) &lt;class BSplines, BcXmin, BcXmax&gt;<br>_Helper class for the initialisation of the mesh of interpolation points._  |
| struct | [**is\_non\_uniform\_interpolation\_points**](structddcHelper_1_1is__non__uniform__interpolation__points.md) &lt;class T&gt;<br> |
| struct | [**is\_non\_uniform\_interpolation\_points&lt; NonUniformInterpolationPoints&lt; BSplines, BcXmin, BcXmax &gt; &gt;**](structddcHelper_1_1is__non__uniform__interpolation__points_3_01NonUniformInterpolationPoints_3_047d1c8570873e3c052e2e394afcf9270.md) &lt;class BSplines, BcXmin, BcXmax&gt;<br> |


## Public Types

| Type | Name |
| ---: | :--- |
| typedef typename detail::ApplyTemplateToTypeSeq&lt; Templ, TypeSeq &gt;::type | [**apply\_template\_to\_type\_seq\_t**](#typedef-apply_template_to_type_seq_t)  <br>_A helper to get a type sequence by applying a template to a sequence of type tags._  |
| typedef typename detail::ToCoord&lt; ValidIndexSet &gt;::type | [**to\_coord\_t**](#typedef-to_coord_t)  <br>_Get a coordinate from a TypeSeq._  |
| typedef typename detail::TypeSeqIntersection&lt; TypeSeq1, TypeSeq2, ddc::TypeSeq&lt;&gt; &gt;::type | [**type\_seq\_intersection\_t**](#typedef-type_seq_intersection_t)  <br>_A helper to find all types which are found in both TypeSeq1 and TypeSeq2._  |




## Public Attributes

| Type | Name |
| ---: | :--- |
|  bool constexpr | [**is\_coordinate\_v**](#variable-is_coordinate_v)   = `ddc::detail::is\_tagged\_vector\_v&lt;T&gt;`<br> |
|  bool | [**is\_non\_uniform\_interpolation\_points\_v**](#variable-is_non_uniform_interpolation_points_v)   = `[**is\_non\_uniform\_interpolation\_points**](structddcHelper_1_1is__non__uniform__interpolation__points.md)&lt;T&gt;::value`<br> |
















## Public Functions

| Type | Name |
| ---: | :--- |
|  KOKKOS\_INLINE\_FUNCTION void | [**assign\_elements**](#function-assign_elements) ([**TensorCommon**](classTensorCommon.md)&lt; OutputStorageType, OutputValidIndexSet... &gt; & tensor\_to\_fill, [**TensorCommon**](classTensorCommon.md)&lt; InputStorageType, InputValidIndexSet... &gt; const & tensor\_input) <br>_Assign the elements of a tensor to another tensor._  |
|  KOKKOS\_INLINE\_FUNCTION void | [**assign\_vector\_field\_element**](#function-assign_vector_field_element) ([**VectorField**](classVectorField.md)&lt; ElementType, IdxRangeType, VectorIndexSet&lt; Dims... &gt;, MemorySpace, LayoutStridedPolicy &gt; field, typename IdxRangeType::discrete\_element\_type idx, Vector&lt; ElementType, Dims... &gt; const & vector) <br>_Copy the elements of a vector into a vector field at a given index._  |
|  auto | [**create\_mirror\_view\_and\_copy**](#function-create_mirror_view_and_copy) (ExecSpace exec\_space, [**VectorField**](classVectorField.md)&lt; ElementType, IdxRangeType, VectorIndexSet&lt; Dims... &gt;, MemorySpace, LayoutStridedPolicy &gt; field) <br> |
|  auto | [**create\_mirror\_view\_and\_copy**](#function-create_mirror_view_and_copy) (ExecSpace exec\_space, detail::MultipatchField&lt; ddc::TypeSeq&lt; Patches... &gt;, TypeSeqInternalTypes &gt; field) <br>_Get a MultipatchField whose data is accessible from the given execution space._  |
|  auto | [**create\_transpose\_mirror**](#function-create_transpose_mirror) (ExecSpace const & execution\_space, Field&lt; ElementType, Domain, MemSpace, FieldLayoutType &gt; src) <br>_Create a data object in the requested dimension ordering using as allocations as possible. This function does not copy data._  |
|  auto | [**create\_transpose\_mirror\_view\_and\_copy**](#function-create_transpose_mirror_view_and_copy) (ExecSpace const & execution\_space, Field&lt; ElementType, Domain, MemSpace, FieldLayoutType &gt; src) <br>_If necessary transpose data into the requested dimension ordering._  |
|  auto | [**deepcopy**](#function-deepcopy) (FieldDst && dst, FieldSrc && src) <br>_Copy the contents of one_ [_**DerivField**_](classDerivField.md) _into another._ |
|  auto | [**deepcopy**](#function-deepcopy) (ExecSpace const & execution\_space, FieldDst && dst, FieldSrc && src) <br>_Copy the contents of one_ [_**DerivField**_](classDerivField.md) _into another._ |
|  auto | [**deepcopy**](#function-deepcopy) (FieldDst && dst, FieldSrc && src) <br> |
|  void | [**deepcopy**](#function-deepcopy) (detail::MultipatchField&lt; ddc::TypeSeq&lt; Patches... &gt;, TypeSeqInternalTypes1 &gt; dst, detail::MultipatchField&lt; ddc::TypeSeq&lt; Patches... &gt;, TypeSeqInternalTypes2 &gt; src) <br>_Copy the data from one MultipatchField into another._  |
|  void | [**dump\_coordinates**](#function-dump_coordinates) (ExecSpace exec\_space, DField&lt; IdxRange&lt; Grid1D &gt;, Layout, MemorySpace &gt; dump\_coord) <br>_Dump the coordinates of a field into the field._  |
|  void | [**dump\_coordinates**](#function-dump_coordinates) (ExecSpace exec\_space, Field&lt; Coord&lt; typename Grid1D::continuous\_dimension\_type &gt;, IdxRange&lt; Grid1D &gt;, Layout, MemorySpace &gt; dump\_coord) <br>_Dump the coordinates of a field into the field._  |
|  Idx&lt; GridSubSet &gt; | [**find\_first\_point\_not\_in\_superset**](#function-find_first_point_not_in_superset) (IdxRange&lt; GridSubSet &gt; const & idx\_range\_subset, IdxRange&lt; GridSuperSet &gt; const & idx\_range\_superset, ddc::Real tol=std::numeric\_limits&lt; ddc::Real &gt;::epsilon()) <br> |
|  KOKKOS\_INLINE\_FUNCTION constexpr double | [**get**](#function-get) ([**IdentityTensor**](classIdentityTensor.md)&lt; ElementType, ValidIndexSetRow, ValidIndexSetCol &gt; const & tensor) <br>_A helper function to get the value of an element of the tensor._  |
|  KOKKOS\_INLINE\_FUNCTION constexpr double | [**get**](#function-get) ([**CartesianLeviCivitaTensor**](classCartesianLeviCivitaTensor.md)&lt; ElementType, ValidIndexSet &gt; const & tensor) <br>_A helper function to get the value of an element of the tensor._  |
|  KOKKOS\_INLINE\_FUNCTION constexpr double | [**get**](#function-get) ([**LeviCivitaTensor**](classLeviCivitaTensor.md)&lt; ElementType, ValidIndexSet &gt; const & tensor) <br>_A helper function to get the value of an element of the tensor._  |
|  KOKKOS\_INLINE\_FUNCTION storage\_type::element\_type & | [**get**](#function-get) ([**TensorCommon**](classTensorCommon.md)&lt; storage\_type, ValidIndexSet... &gt; & tensor) <br>_A helper function to get a modifiable reference to an element of the tensor._  |
|  KOKKOS\_INLINE\_FUNCTION storage\_type::element\_type const & | [**get**](#function-get) ([**TensorCommon**](classTensorCommon.md)&lt; storage\_type, ValidIndexSet... &gt; const & tensor) <br>_A helper function to get an element of the tensor._  |
|  KOKKOS\_INLINE\_FUNCTION constexpr auto | [**get**](#function-get) (VectorFieldType const & field) noexcept<br> |
|  KOKKOS\_INLINE\_FUNCTION constexpr auto | [**get**](#function-get) (VectorFieldType & field) noexcept<br> |
|  KOKKOS\_INLINE\_FUNCTION CoordType | [**get\_coordinate**](#function-get_coordinate) (CoordOrIdxType const & coord\_or\_idx) <br>_Get the coordinate described by a coordinate or an index._  |
|  KOKKOS\_INLINE\_FUNCTION Idx&lt; Dims... &gt; | [**get\_idx\_from\_linear\_index**](#function-get_idx_from_linear_index) (IdxRange&lt; Dims... &gt; const & idx\_range, std::size\_t linear\_idx) <br>_Get the multi-dimensional index found at a given position in an index range._  |
|  KOKKOS\_INLINE\_FUNCTION std::size\_t | [**get\_linear\_index\_from\_idx**](#function-get_linear_index_from_idx) (IdxRange&lt; Dims... &gt; const & idx\_range, Idx&lt; Dims... &gt; const & idx) <br>_Get the position of a multi-dimensional index in an index range._  |
|  ElementType | [**get\_value\_on\_host**](#function-get_value_on_host) (ConstField&lt; ElementType, IdxRange&lt; Dims... &gt;, MemorySpace, Layout &gt; field, std::type\_identity\_t&lt; Idx&lt; Dims... &gt; &gt; const & idx) <br>_Get the value of an element of a Field from the CPU._  |
|  double | [**maximum\_distance\_between\_adjacent\_points**](#function-maximum_distance_between_adjacent_points) (IdxRange&lt; GridDim &gt; const & idx\_range) <br>_Computes the maximum distance between two adjacent points within an IdxRange._  |
|  bool | [**points\_are\_subset**](#function-points_are_subset) (IdxRange&lt; GridSubSet &gt; const & idx\_range\_subset, IdxRange&lt; GridSuperSet &gt; const & idx\_range\_superset, ddc::Real tol=std::numeric\_limits&lt; ddc::Real &gt;::epsilon()) <br> |
|  KOKKOS\_INLINE\_FUNCTION void | [**restrict\_to\_bspline\_domain**](#function-restrict_to_bspline_domain) (Coord&lt; typename BSpline::continuous\_dimension\_type &gt; & coord) <br>_Calculate the Coordinate inside the domain._  |
|  KOKKOS\_INLINE\_FUNCTION std::enable\_if\_t&lt; IDim::continuous\_dimension\_type::PERIODIC, Coord&lt; typename IDim::continuous\_dimension\_type &gt; &gt; | [**restrict\_to\_idx\_range**](#function-restrict_to_idx_range) (Coord&lt; typename IDim::continuous\_dimension\_type &gt; coord, IdxRange&lt; IDim &gt; const & idx\_range) <br>_Calculate the Coordinate inside the domain._  |
|  KOKKOS\_INLINE\_FUNCTION Coord&lt; Dims... &gt; | [**to\_coord**](#function-to_coord) ([**TensorCommon**](classTensorCommon.md)&lt; storage\_type, ddc::TypeSeq&lt; Dims... &gt; &gt; const & tensor) <br>_A helper function to convert a vector to a coordinate. This is useful in order to add a Vector to a coordinate to obtain a new coordinate (e.g. when calculating the foot of a characteristic._  |
|  IdxRangeSlice&lt; Dims... &gt; | [**to\_strided\_idx\_range**](#function-to_strided_idx_range) (IdxRange&lt; Dims... &gt; idx\_range) <br>_Convert an IdxRange to an IdxRangeSlice (with stride 1)._  |
|  std::enable\_if\_t&lt;!IDim::continuous\_dimension\_type::PERIODIC, double &gt; | [**total\_interval\_length**](#function-total_interval_length) (IdxRange&lt; IDim &gt; const & idx\_range) <br> |
|  std::enable\_if\_t&lt; IDim::continuous\_dimension\_type::PERIODIC &&ddc::is\_uniform\_point\_sampling\_v&lt; IDim &gt;, double &gt; | [**total\_interval\_length**](#function-total_interval_length) (IdxRange&lt; IDim &gt; const & idx\_range) <br> |
|  std::enable\_if\_t&lt; IDim::continuous\_dimension\_type::PERIODIC &&ddc::is\_non\_uniform\_point\_sampling\_v&lt; IDim &gt;, double &gt; | [**total\_interval\_length**](#function-total_interval_length) (IdxRange&lt; IDim &gt; const & idx\_range) <br> |




























## Public Types Documentation




### typedef apply\_template\_to\_type\_seq\_t 

_A helper to get a type sequence by applying a template to a sequence of type tags._ 
```C++
using ddcHelper::apply_template_to_type_seq_t =  typename detail::ApplyTemplateToTypeSeq<Templ, TypeSeq>::type;
```




<hr>



### typedef to\_coord\_t 

_Get a coordinate from a TypeSeq._ 
```C++
using ddcHelper::to_coord_t =  typename detail::ToCoord<ValidIndexSet>::type;
```




<hr>



### typedef type\_seq\_intersection\_t 

_A helper to find all types which are found in both TypeSeq1 and TypeSeq2._ 
```C++
using ddcHelper::type_seq_intersection_t = 
        typename detail::TypeSeqIntersection<TypeSeq1, TypeSeq2, ddc::TypeSeq<>>::type;
```




<hr>
## Public Attributes Documentation




### variable is\_coordinate\_v 

```C++
bool constexpr ddcHelper::is_coordinate_v;
```




<hr>



### variable is\_non\_uniform\_interpolation\_points\_v 

```C++
bool ddcHelper::is_non_uniform_interpolation_points_v;
```




<hr>
## Public Functions Documentation




### function assign\_elements 

_Assign the elements of a tensor to another tensor._ 
```C++
template<class InputStorageType, class OutputStorageType, class... OutputValidIndexSet, class... InputValidIndexSet>
KOKKOS_INLINE_FUNCTION void ddcHelper::assign_elements (
    TensorCommon < OutputStorageType, OutputValidIndexSet... > & tensor_to_fill,
    TensorCommon < InputStorageType, InputValidIndexSet... > const & tensor_input
) 
```



Assign the elements of the tensor tensor\_input to the corresponding positions in the tensor tensor\_to\_fill. tensor\_to\_fill may be larger than tensor\_input but cannot be smaller.




**Parameters:**


* `tensor_to_fill` The tensor whose elements will be modified. 
* `tensor_input` The tensor whose elements will be copied. 




        

<hr>



### function assign\_vector\_field\_element 

_Copy the elements of a vector into a vector field at a given index._ 
```C++
template<class ElementType, class IdxRangeType, class... Dims, class MemorySpace, class LayoutStridedPolicy>
KOKKOS_INLINE_FUNCTION void ddcHelper::assign_vector_field_element (
    VectorField < ElementType, IdxRangeType, VectorIndexSet< Dims... >, MemorySpace, LayoutStridedPolicy > field,
    typename IdxRangeType::discrete_element_type idx,
    Vector< ElementType, Dims... > const & vector
) 
```





**Parameters:**


* `field` On output, a [**VectorField**](classVectorField.md) containing the values of vector at the index idx. 
* `idx` An index to specify where the values of the Vector should be copied in the [**VectorField**](classVectorField.md). 
* `vector` A Vector to be copied in the [**VectorField**](classVectorField.md) at the index idx. 




        

<hr>



### function create\_mirror\_view\_and\_copy 

```C++
template<class ExecSpace, class ElementType, class IdxRangeType, class... Dims, class MemorySpace, class LayoutStridedPolicy>
auto ddcHelper::create_mirror_view_and_copy (
    ExecSpace exec_space,
    VectorField < ElementType, IdxRangeType, VectorIndexSet< Dims... >, MemorySpace, LayoutStridedPolicy > field
) 
```




<hr>



### function create\_mirror\_view\_and\_copy 

_Get a MultipatchField whose data is accessible from the given execution space._ 
```C++
template<class ExecSpace, class... Patches, class TypeSeqInternalTypes>
auto ddcHelper::create_mirror_view_and_copy (
    ExecSpace exec_space,
    detail::MultipatchField< ddc::TypeSeq< Patches... >, TypeSeqInternalTypes > field
) 
```



If the data of the MultipatchField is already accessible from the execution space then the field itself is returned and no copy is made. Otherwise a MultipatchFieldMem is allocated in the memory space of the execution space and the data is copied into it.




**Parameters:**


* `exec_space` The execution space from which the data should be accessible. 
* `field` The MultipatchField containing the data.



**Returns:**

Either the MultipatchField passed as argument or a MultipatchFieldMem containing a copy of its data. 





        

<hr>



### function create\_transpose\_mirror 

_Create a data object in the requested dimension ordering using as allocations as possible. This function does not copy data._ 
```C++
template<class TargetDomain, class ElementType, class Domain, class ExecSpace, class MemSpace, class FieldLayoutType>
auto ddcHelper::create_transpose_mirror (
    ExecSpace const & execution_space,
    Field< ElementType, Domain, MemSpace, FieldLayoutType > src
) 
```





**Parameters:**


* `execution_space` The execution space (Host/Device) where the code will run. 
* `src` The object to be transposed.



**Returns:**

If src is already in the correct dimension ordering, return a view on src. Otherwise return a chunk with the correct dimension ordering. 





        

<hr>



### function create\_transpose\_mirror\_view\_and\_copy 

_If necessary transpose data into the requested dimension ordering._ 
```C++
template<class TargetDomain, class ElementType, class Domain, class ExecSpace, class MemSpace, class FieldLayoutType>
auto ddcHelper::create_transpose_mirror_view_and_copy (
    ExecSpace const & execution_space,
    Field< ElementType, Domain, MemSpace, FieldLayoutType > src
) 
```





**Parameters:**


* `execution_space` The execution space (Host/Device) where the code will run. 
* `src` The object to be transposed.



**Returns:**

If src is already in the correct dimension ordering, return a view on src. Otherwise return a chunk with the correct dimension ordering in which the data from src has been copied. 





        

<hr>



### function deepcopy 

_Copy the contents of one_ [_**DerivField**_](classDerivField.md) _into another._
```C++
template<class FieldDst, class FieldSrc, std::enable_if_t< is_borrowed_deriv_field_v< FieldDst > &&is_borrowed_deriv_field_v< FieldSrc >, bool >>
auto ddcHelper::deepcopy (
    FieldDst && dst,
    FieldSrc && src
) 
```





**Parameters:**


* `dst` The [**DerivField**](classDerivField.md) where the data will be saved. 
* `src` The [**DerivField**](classDerivField.md) whose data will be copied. 




        

<hr>



### function deepcopy 

_Copy the contents of one_ [_**DerivField**_](classDerivField.md) _into another._
```C++
template<class ExecSpace, class FieldDst, class FieldSrc>
auto ddcHelper::deepcopy (
    ExecSpace const & execution_space,
    FieldDst && dst,
    FieldSrc && src
) 
```





**Parameters:**


* `execution_space` The Kokkos execution space where the copy will be carried out. 
* `dst` The [**DerivField**](classDerivField.md) where the data will be saved. 
* `src` The [**DerivField**](classDerivField.md) whose data will be copied. 




        

<hr>



### function deepcopy 

```C++
template<class FieldDst, class FieldSrc, std::enable_if_t< is_borrowed_vector_field_v< FieldDst > &&is_borrowed_vector_field_v< FieldSrc >, bool >>
auto ddcHelper::deepcopy (
    FieldDst && dst,
    FieldSrc && src
) 
```




<hr>



### function deepcopy 

_Copy the data from one MultipatchField into another._ 
```C++
template<class... Patches, class TypeSeqInternalTypes1, class TypeSeqInternalTypes2>
void ddcHelper::deepcopy (
    detail::MultipatchField< ddc::TypeSeq< Patches... >, TypeSeqInternalTypes1 > dst,
    detail::MultipatchField< ddc::TypeSeq< Patches... >, TypeSeqInternalTypes2 > src
) 
```





**Parameters:**


* `dst` The MultipatchField that the data will be copied to. 
* `src` The MultipatchField that the data will be copied from. 




        

<hr>



### function dump\_coordinates 

_Dump the coordinates of a field into the field._ 
```C++
template<class ExecSpace, class Grid1D, class Layout, class MemorySpace>
inline void ddcHelper::dump_coordinates (
    ExecSpace exec_space,
    DField< IdxRange< Grid1D >, Layout, MemorySpace > dump_coord
) 
```





**Parameters:**


* `exec_space` The execution space on which the code will run. 
* `dump_coord` The field which will contain the coordinates. 




        

<hr>



### function dump\_coordinates 

_Dump the coordinates of a field into the field._ 
```C++
template<class ExecSpace, class Grid1D, class Layout, class MemorySpace>
inline void ddcHelper::dump_coordinates (
    ExecSpace exec_space,
    Field< Coord< typename Grid1D::continuous_dimension_type >, IdxRange< Grid1D >, Layout, MemorySpace > dump_coord
) 
```





**Parameters:**


* `exec_space` The execution space on which the code will run. 
* `dump_coord` The field which will contain the coordinates. 




        

<hr>



### function find\_first\_point\_not\_in\_superset 

```C++
template<typename GridSubSet, typename GridSuperSet>
Idx< GridSubSet > ddcHelper::find_first_point_not_in_superset (
    IdxRange< GridSubSet > const & idx_range_subset,
    IdxRange< GridSuperSet > const & idx_range_superset,
    ddc::Real tol=std::numeric_limits< ddc::Real >::epsilon()
) 
```




<hr>



### function get 

_A helper function to get the value of an element of the tensor._ 
```C++
template<class... QueryIndexTag, class ElementType, class ValidIndexSetRow, class ValidIndexSetCol>
KOKKOS_INLINE_FUNCTION constexpr double ddcHelper::get (
    IdentityTensor < ElementType, ValidIndexSetRow, ValidIndexSetCol > const & tensor
) 
```





**Template parameters:**


* `QueryIndexTag` A type describing the relevant index. 



**Parameters:**


* `tensor` The tensor whose elements are examined. 



**Returns:**

The relevant element of the tensor. 





        

<hr>



### function get 

_A helper function to get the value of an element of the tensor._ 
```C++
template<class... QueryIndexTag, class ElementType, class ValidIndexSet>
KOKKOS_INLINE_FUNCTION constexpr double ddcHelper::get (
    CartesianLeviCivitaTensor < ElementType, ValidIndexSet > const & tensor
) 
```





**Template parameters:**


* `QueryIndexTag` A type describing the relevant index. 



**Parameters:**


* `tensor` The tensor whose elements are examined. 



**Returns:**

The relevant element of the tensor. 





        

<hr>



### function get 

_A helper function to get the value of an element of the tensor._ 
```C++
template<class... QueryIndexTag, class ElementType, class ValidIndexSet>
KOKKOS_INLINE_FUNCTION constexpr double ddcHelper::get (
    LeviCivitaTensor < ElementType, ValidIndexSet > const & tensor
) 
```





**Template parameters:**


* `QueryIndexTag` A type describing the relevant index. 



**Parameters:**


* `tensor` The tensor whose elements are examined. 



**Returns:**

The relevant element of the tensor. 





        

<hr>



### function get 

_A helper function to get a modifiable reference to an element of the tensor._ 
```C++
template<class... QueryIndexTag, class storage_type, class... ValidIndexSet>
KOKKOS_INLINE_FUNCTION storage_type::element_type & ddcHelper::get (
    TensorCommon < storage_type, ValidIndexSet... > & tensor
) 
```





**Template parameters:**


* `QueryIndexTag` A type describing the relevant index. 



**Parameters:**


* `tensor` The tensor whose elements are examined. 



**Returns:**

The relevant element of the tensor. 





        

<hr>



### function get 

_A helper function to get an element of the tensor._ 
```C++
template<class... QueryIndexTag, class storage_type, class... ValidIndexSet>
KOKKOS_INLINE_FUNCTION storage_type::element_type const & ddcHelper::get (
    TensorCommon < storage_type, ValidIndexSet... > const & tensor
) 
```





**Template parameters:**


* `QueryIndexTag` A type describing the relevant index. 



**Parameters:**


* `tensor` The tensor whose elements are examined. 



**Returns:**

The relevant element of the tensor. 





        

<hr>



### function get 

```C++
template<class QueryTag, class VectorFieldType, std::enable_if_t< is_vector_field_v< VectorFieldType >, bool >>
KOKKOS_INLINE_FUNCTION constexpr auto ddcHelper::get (
    VectorFieldType const & field
) noexcept
```




<hr>



### function get 

```C++
template<class QueryTag, class VectorFieldType, std::enable_if_t< is_vector_field_v< VectorFieldType >, bool >>
KOKKOS_INLINE_FUNCTION constexpr auto ddcHelper::get (
    VectorFieldType & field
) noexcept
```




<hr>



### function get\_coordinate 

_Get the coordinate described by a coordinate or an index._ 
```C++
template<class CoordType, concepts::CoordOrIdx < CoordType > CoordOrIdxType>
KOKKOS_INLINE_FUNCTION CoordType ddcHelper::get_coordinate (
    CoordOrIdxType const & coord_or_idx
) 
```





**Parameters:**


* `coord_or_idx` A coordinate or the index of a grid point.



**Template parameters:**


* `CoordType` The type of the coordinate.



**Returns:**

The coordinate itself if a coordinate was provided, otherwise the coordinate of the grid point. 





        

<hr>



### function get\_idx\_from\_linear\_index 

_Get the multi-dimensional index found at a given position in an index range._ 
```C++
template<class... Dims>
KOKKOS_INLINE_FUNCTION Idx< Dims... > ddcHelper::get_idx_from_linear_index (
    IdxRange< Dims... > const & idx_range,
    std::size_t linear_idx
) 
```



The index range is traversed in layout\_right order (the last dimension varies fastest). This is the inverse of the linearisation used to store a contiguous layout\_right Field defined on the index range.




**Parameters:**


* `idx_range` The index range. 
* `linear_idx` The position of the index in the index range (0 &lt;= linear\_idx &lt; idx\_range.size()).



**Returns:**

The index found at the position linear\_idx. 





        

<hr>



### function get\_linear\_index\_from\_idx 

_Get the position of a multi-dimensional index in an index range._ 
```C++
template<class... Dims>
KOKKOS_INLINE_FUNCTION std::size_t ddcHelper::get_linear_index_from_idx (
    IdxRange< Dims... > const & idx_range,
    Idx< Dims... > const & idx
) 
```



The index range is traversed in layout\_right order (the last dimension varies fastest). This is the linearisation used to store a contiguous layout\_right Field defined on the index range. It is the inverse of get\_idx\_from\_linear\_index.




**Parameters:**


* `idx_range` The index range. 
* `idx` The index whose position is calculated (idx\_range.contains(idx) must be true).



**Returns:**

The position of the index in the index range. 





        

<hr>



### function get\_value\_on\_host 

_Get the value of an element of a Field from the CPU._ 
```C++
template<class ElementType, class... Dims, class Layout, class MemorySpace>
ElementType ddcHelper::get_value_on_host (
    ConstField< ElementType, IdxRange< Dims... >, MemorySpace, Layout > field,
    std::type_identity_t< Idx< Dims... > > const & idx
) 
```



If the Field is stored in a memory space which is not accessible from the host (e.g. on GPU) then the element is copied to the host. Only the requested element is copied. This function should not be called in a loop; it is designed for occasional access (e.g. to read a single value for diagnostics or tests).




**Parameters:**


* `field` The field containing the element. 
* `idx` The index of the element in the field.



**Returns:**

A copy of the element on the host. 





        

<hr>



### function maximum\_distance\_between\_adjacent\_points 

_Computes the maximum distance between two adjacent points within an IdxRange._ 
```C++
template<class GridDim>
double ddcHelper::maximum_distance_between_adjacent_points (
    IdxRange< GridDim > const & idx_range
) 
```





**Parameters:**


* `idx_range` The domain on which the distance should be calculated.



**Returns:**

The maximum distance between two adjacent points. 





        

<hr>



### function points\_are\_subset 

```C++
template<typename GridSubSet, typename GridSuperSet>
bool ddcHelper::points_are_subset (
    IdxRange< GridSubSet > const & idx_range_subset,
    IdxRange< GridSuperSet > const & idx_range_superset,
    ddc::Real tol=std::numeric_limits< ddc::Real >::epsilon()
) 
```




<hr>



### function restrict\_to\_bspline\_domain 

_Calculate the Coordinate inside the domain._ 
```C++
template<class BSpline>
KOKKOS_INLINE_FUNCTION void ddcHelper::restrict_to_bspline_domain (
    Coord< typename BSpline::continuous_dimension_type > & coord
) 
```



In the case of a periodic domain, a Coordinate can sometimes be found outside the domain. In this case it is useful to be able to find the equivalent coordinate inside the domain. This function makes that possible.




**Parameters:**


* `coord` The 1D coordinate we want to compute inside the domain.



**Returns:**

The equivalent coordinate inside the domain. 





        

<hr>



### function restrict\_to\_idx\_range 

_Calculate the Coordinate inside the domain._ 
```C++
template<class IDim>
KOKKOS_INLINE_FUNCTION std::enable_if_t< IDim::continuous_dimension_type::PERIODIC, Coord< typename IDim::continuous_dimension_type > > ddcHelper::restrict_to_idx_range (
    Coord< typename IDim::continuous_dimension_type > coord,
    IdxRange< IDim > const & idx_range
) 
```



In the case of a periodic domain, a Coordinate can sometimes be found outside the domain. In this case it is useful to be able to find the equivalent coordinate inside the domain. This function makes that possible.




**Parameters:**


* `coord` The 1D coordinate we want to compute inside the domain. 
* `idx_range` The domain where the coordinate is defined.



**Returns:**

The equivalent coordinate inside the domain. 





        

<hr>



### function to\_coord 

_A helper function to convert a vector to a coordinate. This is useful in order to add a Vector to a coordinate to obtain a new coordinate (e.g. when calculating the foot of a characteristic._ 
```C++
template<class storage_type, class... Dims>
KOKKOS_INLINE_FUNCTION Coord< Dims... > ddcHelper::to_coord (
    TensorCommon < storage_type, ddc::TypeSeq< Dims... > > const & tensor
) 
```





**Parameters:**


* `tensor` The tensor to be converted. 



**Returns:**

The new coordinate. 





        

<hr>



### function to\_strided\_idx\_range 

_Convert an IdxRange to an IdxRangeSlice (with stride 1)._ 
```C++
template<ddc::concepts::discrete_dimension... Dims>
IdxRangeSlice< Dims... > ddcHelper::to_strided_idx_range (
    IdxRange< Dims... > idx_range
) 
```



Convert an IdxRange to an IdxRangeSlice. The stride is set to 1. This conversion is useful to assemble a multi-dimensional IdxRangeSlice but iterating over an IdxRangeSlice is more costly than iterating over an IdxRange.




**Parameters:**


* `idx_range` The original index range. 



**Returns:**

The equivalent index range slice. 





        

<hr>



### function total\_interval\_length 

```C++
template<class IDim>
std::enable_if_t<!IDim::continuous_dimension_type::PERIODIC, double > ddcHelper::total_interval_length (
    IdxRange< IDim > const & idx_range
) 
```



Calculate the total length of a non-periodic domain.




**Parameters:**


* `idx_range` The domain on which the length should be calculated.



**Returns:**

The length of the domain. 





        

<hr>



### function total\_interval\_length 

```C++
template<class IDim>
std::enable_if_t< IDim::continuous_dimension_type::PERIODIC &&ddc::is_uniform_point_sampling_v< IDim >, double > ddcHelper::total_interval_length (
    IdxRange< IDim > const & idx_range
) 
```



Calculate the total length of a uniform periodic domain.




**Parameters:**


* `idx_range` The domain on which the length should be calculated.



**Returns:**

The length of the domain. 





        

<hr>



### function total\_interval\_length 

```C++
template<class IDim>
std::enable_if_t< IDim::continuous_dimension_type::PERIODIC &&ddc::is_non_uniform_point_sampling_v< IDim >, double > ddcHelper::total_interval_length (
    IdxRange< IDim > const & idx_range
) 
```



Calculate the total length of a non-uniform periodic domain.




**Parameters:**


* `idx_range` The domain on which the length should be calculated.



**Returns:**

The length of the domain. 





        

<hr>

------------------------------
The documentation for this class was generated from the following file `/home/runner/work/gyselalibxx/gyselalibxx/code_branch/src/data_types/derivative_field.hpp`

