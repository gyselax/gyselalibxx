# SPDX-License-Identifier: MIT

add_executable(unit_tests_multipatch_utils
        for_each_patch.cpp
        ../../main.cpp
)
target_link_libraries(unit_tests_multipatch_utils
PUBLIC
        DDC::core
        GTest::gtest
        GTest::gmock

        gyselalibxx::multipatch_data_types
        gyselalibxx::multipatch_utils
        gyselalibxx::utils
        gyselalibxx::multipatch_connectivity
        gyselalibxx::multipatch_geometries
)
gtest_discover_tests(unit_tests_multipatch_utils DISCOVERY_TIMEOUT ${GYSELALIBXX_DISCOVERY_TIMEOUT} DISCOVERY_MODE PRE_TEST)
