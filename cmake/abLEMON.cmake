# Use the same archive as the native Bazel build.
include(FetchContent)
if(POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW)
endif()
set(ablemon_pin_file "${CMAKE_CURRENT_LIST_DIR}/../packages/ablemon.json")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${ablemon_pin_file}")
file(READ "${ablemon_pin_file}" ablemon_pin)
string(JSON ablemon_version GET "${ablemon_pin}" version)
string(JSON ablemon_sha256 GET "${ablemon_pin}" sha256)
FetchContent_Declare(ablemon
    URL "https://github.com/dmeoli/abLEMON/archive/refs/tags/${ablemon_version}.tar.gz"
    URL_HASH "SHA256=${ablemon_sha256}"
)
set(LEMON_VERSION "${ablemon_version}" CACHE STRING "abLEMON release" FORCE)
foreach(backend GLPK ILOG COIN SOPLEX)
    set(LEMON_ENABLE_${backend} OFF CACHE BOOL "Enable abLEMON's ${backend} backend")
endforeach()
FetchContent_MakeAvailable(ablemon)
