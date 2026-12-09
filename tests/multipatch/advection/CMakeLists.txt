set(test_name_gtest "multipatch_advection_tests")
add_executable("${test_name_gtest}"
        bsl_advection_polar_onion.cpp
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

        gyselalibxx::advection
        gyselalibxx::multipatch_geometries
        gyselalibxx::multipatch_interpolation
        gyselalibxx::multipatch_spline
        gyselalibxx::utils
)
target_compile_definitions("${test_name_gtest}" PUBLIC)
gtest_discover_tests("${test_name_gtest}" DISCOVERY_TIMEOUT ${GYSELALIBXX_DISCOVERY_TIMEOUT} DISCOVERY_MODE PRE_TEST)
