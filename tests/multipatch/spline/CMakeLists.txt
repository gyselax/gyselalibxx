

set(test_name_gtest "multipatch_spline_tests")
add_executable("${test_name_gtest}"
        constant_extrapolation_rules_onion.cpp
        multipatch_spline_builder_2d.cpp
        null_extrapolation_rules.cpp
        spline_testing_tools.cpp
        ../../main.cpp
)
target_link_libraries("${test_name_gtest}"
PUBLIC
        DDC::core
        GTest::gtest
        GTest::gmock

        gyselalibxx::multipatch_interface_derivatives
        gyselalibxx::multipatch_geometries
        gyselalibxx::multipatch_spline
        gyselalibxx::multipatch_utils
        gyselalibxx::utils
)
target_compile_definitions("${test_name_gtest}" PUBLIC)
gtest_discover_tests("${test_name_gtest}" DISCOVERY_TIMEOUT ${GYSELALIBXX_DISCOVERY_TIMEOUT} DISCOVERY_MODE PRE_TEST)
