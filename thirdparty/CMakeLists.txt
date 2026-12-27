#project(thirdparty)

add_subdirectory(flute)

set(OPENBLAS OFF CACHE BOOL "Turn off OPENBLAS for Limbo")
set(INSTALL_LIMBO OFF CACHE BOOL "Turn off installation for Limbo")
set(GENERATE_DOCS OFF CACHE BOOL "Turn off documentation for Limbo")
set(ENABLE_TEST OFF CACHE BOOL "Turn off test for Limbo")
function(add_dreamplace_limbo)
    # Keep Limbo's header-only DualMinCostFlow wrapper, but skip its bundled LEMON.
    set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
    set(SOLVERS OFF)
    set(ALGORITHMS OFF)
    add_subdirectory(Limbo)
endfunction()
add_dreamplace_limbo()
add_subdirectory(munkres-cpp)
add_subdirectory(OpenTimer)
add_subdirectory(HeteroSTA)

install(
    DIRECTORY NCTUgr.ICCAD2012 DESTINATION thirdparty
    )

