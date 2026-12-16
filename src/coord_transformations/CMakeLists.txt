# SPDX-License-Identifier: MIT

add_library("coord_transformations" INTERFACE)

target_compile_features("coord_transformations" INTERFACE cxx_std_20)

target_sources("coord_transformations"
    INTERFACE
        FILE_SET HEADERS
            FILES
                barycentric_to_cartesian.hpp
                cartesian_to_barycentric.hpp
                cartesian_to_circular.hpp
                cartesian_to_cylindrical.hpp
                cartesian_to_czarny.hpp
                circular_to_cartesian.hpp
                combined_mapping.hpp
                coord_transformation_tools.hpp
                cylindrical_to_cartesian.hpp
                czarny_to_cartesian.hpp
                discrete_mapping.hpp
                discrete_poloidal_cs_spline_mapping.hpp
                discrete_poloidal_cs_spline_mapping_builder.hpp
                geometry_pseudo_cartesian.hpp
                identity_coordinate_change.hpp
                inv_jacobian_o_point.hpp
                inverse_jacobian_matrix.hpp
                linear_coord_transform.hpp
                metric_tensor_evaluator.hpp
                newton_inverse_mapping.hpp
                orthogonal_coord_transforms.hpp
                toroidal_to_cylindrical.hpp
                vector_mapper.hpp
)

target_link_libraries("coord_transformations"
    INTERFACE
        DDC::core
        gyselalibxx::data_types
        gyselalibxx::math_tools
        gyselalibxx::utils
        gyselalibxx::multipatch_utils
)

add_library("gyselalibxx::coord_transformations" ALIAS "coord_transformations")

install(TARGETS coord_transformations EXPORT gyselalibxxTargets FILE_SET HEADERS)
