

set(test_name_gtest "multipatch_coord_transformations_tests")
add_executable("${test_name_gtest}"
        discrete_mapping.cpp
        ../spline/spline_testing_tools.cpp
        ../../main.cpp
)
target_include_directories("${test_name_gtest}"
PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/../spline
)
target_link_libraries("${test_name_gtest}"
PUBLIC
        DDC::core
        GTest::gtest
        GTest::gmock

        gyselalibxx::coord_transformations
        gyselalibxx::multipatch_geometries
        gyselalibxx::multipatch_interpolation
        gyselalibxx::multipatch_spline
        gyselalibxx::multipatch_utils
        gyselalibxx::utils
)
gtest_discover_tests("${test_name_gtest}" DISCOVERY_TIMEOUT ${GYSELALIBXX_DISCOVERY_TIMEOUT} DISCOVERY_MODE PRE_TEST)
