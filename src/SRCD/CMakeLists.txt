# The SRCD module: spatially resolved cluster dynamics of zircaloy (BUILD_SRCD, off by default).
# It is a library of its own on MoDELib's infrastructure and depends on nothing outside this repository.
add_library(MoDELibSRCD
    ${CMAKE_CURRENT_SOURCE_DIR}/SRCDParameters.cpp
)
target_include_directories(MoDELibSRCD PUBLIC ${MoDELib_INCLUDE_DIR}/SRCD)
target_link_libraries(MoDELibSRCD PUBLIC MoDELib)
# The kernels are compared with AIMMS's bit for bit: no contraction of a multiply and an add into one rounding.
if(NOT MSVC)
    target_compile_options(MoDELibSRCD PUBLIC -ffp-contract=off)
endif()
