# SPDX-License-Identifier: MIT

add_library("multipatch_utils" INTERFACE)

target_compile_features("multipatch_utils" INTERFACE cxx_std_20)

target_sources("multipatch_utils"
    INTERFACE
        FILE_SET HEADERS
            FILES
                for_each_patch.hpp
                multipatch_math_tools.hpp
)

target_link_libraries("multipatch_utils"
    INTERFACE
        gyselalibxx::multipatch_data_types
        gyselalibxx::utils
)

add_library("gyselalibxx::multipatch_utils" ALIAS "multipatch_utils")

install(TARGETS multipatch_utils EXPORT gyselalibxxTargets FILE_SET HEADERS)
