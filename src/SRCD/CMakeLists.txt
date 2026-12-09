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
# The mean field (SRCDMeanField.h, sec:surrogate) integrates on CVODE: SUNDIALS 7, as MoDELib's cluster dynamics finds it
# (USE_SUNDIALS, _MODEL_SUNDIALS_). Without it the module builds and the mean field is left out.
option(USE_SUNDIALS "uses SUNDIALS (CVODE), when found" ON)
if(USE_SUNDIALS)
    find_package(SUNDIALS 7.0 QUIET)
    if(SUNDIALS_FOUND)
        message(STATUS "SRCD: SUNDIALS ${SUNDIALS_VERSION}, the mean field is built")
        target_compile_definitions(MoDELibSRCD PUBLIC _MODEL_SUNDIALS_)
        set_property(GLOBAL PROPERTY SRCD_MEAN_FIELD ON)   # read by tests/srcd (find_package results are directory-scoped)
        target_link_libraries(MoDELibSRCD PUBLIC SUNDIALS::cvode SUNDIALS::nvecserial SUNDIALS::sunmatrixdense
                              SUNDIALS::sunlinsoldense)
    else()
        message(WARNING "SRCD: SUNDIALS 7 not found, so the mean field (SRCDMeanField) is not built. Install it "
                        "(apt-get install libsundials-dev, brew install sundials) or pass -DCMAKE_PREFIX_PATH=<SUNDIALS install>")
    endif()
endif()
