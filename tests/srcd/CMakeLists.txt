# The SRCD module's checks (BUILD_SRCD). Each pull request's quick validation is registered under the labels srcd
# and numerical or integration, so that `ctest --preset quick` runs it; long runs carry srcd, simulation and long.

add_executable(SRCDDerivedQuantities SRCDDerivedQuantities.cpp)
target_link_libraries(SRCDDerivedQuantities PRIVATE MoDELibSRCD)
add_executable(SRCDStateLayout SRCDStateLayout.cpp)
target_link_libraries(SRCDStateLayout PRIVATE MoDELibSRCD)
add_executable(SRCDClosureKernels SRCDClosureKernels.cpp)
target_link_libraries(SRCDClosureKernels PRIVATE MoDELibSRCD)
add_executable(SRCDBasalKernels SRCDBasalKernels.cpp)
target_link_libraries(SRCDBasalKernels PRIVATE MoDELibSRCD)
add_executable(SRCDKineticsKernels SRCDKineticsKernels.cpp)
target_link_libraries(SRCDKineticsKernels PRIVATE MoDELibSRCD)
# PR 7: a mesh read through SimplicialMesh into the quadratic space (include/SRCD/SRCDMeshes.h). MSVC's 1 MB stack is
# too small for PlanarMeshFace on the 600 nm cube, so the executable asks for 256 MB.
add_executable(SRCDMeshes SRCDMeshes.cpp)
target_link_libraries(SRCDMeshes PRIVATE MoDELibSRCD)
if(MSVC)
    target_link_options(SRCDMeshes PRIVATE /STACK:268435456)
elseif(APPLE)
    target_link_options(SRCDMeshes PRIVATE -Wl,-stack_size,0x10000000)
endif()
# PR 8: the fast step on the 100 nm mesh and the manufactured problem's cubes (include/SRCD/SRCDFastStep.h); the same
# stack as SRCDMeshes, which reads the mesh the same way.
add_executable(SRCDFastStep SRCDFastStep.cpp)
target_link_libraries(SRCDFastStep PRIVATE MoDELibSRCD)
if(MSVC)
    target_link_options(SRCDFastStep PRIVATE /STACK:268435456)
elseif(APPLE)
    target_link_options(SRCDFastStep PRIVATE -Wl,-stack_size,0x10000000)
endif()
get_property(SRCD_MEAN_FIELD GLOBAL PROPERTY SRCD_MEAN_FIELD)   # src/SRCD sets it when SUNDIALS 7 is found
if(SRCD_MEAN_FIELD)
    add_executable(SRCDMeanField SRCDMeanField.cpp)
    target_link_libraries(SRCDMeanField PRIVATE MoDELibSRCD)
    # PR 9: the march (include/SRCD/SRCDMarch.h): the fast step on the mesh and the slow step per node on CVODE, the
    # nodes over OpenMP threads where OpenMP is found (one thread otherwise); the mesh is read as SRCDFastStep reads it.
    add_executable(SRCDMarch SRCDMarch.cpp)
    target_link_libraries(SRCDMarch PRIVATE MoDELibSRCD)
    find_package(OpenMP COMPONENTS CXX)
    if(OpenMP_CXX_FOUND)
        target_link_libraries(SRCDMarch PRIVATE OpenMP::OpenMP_CXX)
    else()
        message(WARNING "SRCD: OpenMP not found, so the march's slow step runs on one thread")
    endif()
    if(MSVC)
        target_link_options(SRCDMarch PRIVATE /STACK:268435456)
    elseif(APPLE)
        target_link_options(SRCDMarch PRIVATE -Wl,-stack_size,0x10000000)
    endif()
endif()

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(NAME srcd_pr01_parameters
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/srcd/validation/validate_pr.py
                     --pr 1 --level quick --build ${CMAKE_BINARY_DIR}
                     --out ${CMAKE_CURRENT_BINARY_DIR}/validation_pr01)
    set_property(TEST srcd_pr01_parameters APPEND PROPERTY LABELS "srcd;numerical")
    set_tests_properties(srcd_pr01_parameters PROPERTIES TIMEOUT 300)
    add_test(NAME srcd_pr02_reaction_graph
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/srcd/validation/validate_pr.py
                     --pr 2 --level quick --build ${CMAKE_BINARY_DIR}
                     --out ${CMAKE_CURRENT_BINARY_DIR}/validation_pr02)
    set_property(TEST srcd_pr02_reaction_graph APPEND PROPERTY LABELS "srcd;numerical")
    set_tests_properties(srcd_pr02_reaction_graph PROPERTIES TIMEOUT 120)
    add_test(NAME srcd_pr03_closure
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/srcd/validation/validate_pr.py
                     --pr 3 --level quick --build ${CMAKE_BINARY_DIR}
                     --out ${CMAKE_CURRENT_BINARY_DIR}/validation_pr03)
    set_property(TEST srcd_pr03_closure APPEND PROPERTY LABELS "srcd;numerical")
    set_tests_properties(srcd_pr03_closure PROPERTIES TIMEOUT 600)
    add_test(NAME srcd_pr04_basal
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/srcd/validation/validate_pr.py
                     --pr 4 --level quick --build ${CMAKE_BINARY_DIR}
                     --out ${CMAKE_CURRENT_BINARY_DIR}/validation_pr04)
    set_property(TEST srcd_pr04_basal APPEND PROPERTY LABELS "srcd;numerical")
    set_tests_properties(srcd_pr04_basal PROPERTIES TIMEOUT 600)
    add_test(NAME srcd_pr05_kinetics
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/srcd/validation/validate_pr.py
                     --pr 5 --level quick --build ${CMAKE_BINARY_DIR}
                     --out ${CMAKE_CURRENT_BINARY_DIR}/validation_pr05)
    set_property(TEST srcd_pr05_kinetics APPEND PROPERTY LABELS "srcd;numerical")
    set_tests_properties(srcd_pr05_kinetics PROPERTIES TIMEOUT 1800)
    if(SRCD_MEAN_FIELD)
        add_test(NAME srcd_pr06_mean_field
                 COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/srcd/validation/validate_pr.py
                         --pr 6 --level quick --build ${CMAKE_BINARY_DIR}
                         --out ${CMAKE_CURRENT_BINARY_DIR}/validation_pr06)
        set_property(TEST srcd_pr06_mean_field APPEND PROPERTY LABELS "srcd;numerical")
        set_tests_properties(srcd_pr06_mean_field PROPERTIES TIMEOUT 600)
        add_test(NAME srcd_pr09_march
                 COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/srcd/validation/validate_pr.py
                         --pr 9 --level quick --build ${CMAKE_BINARY_DIR}
                         --out ${CMAKE_CURRENT_BINARY_DIR}/validation_pr09)
        set_property(TEST srcd_pr09_march APPEND PROPERTY LABELS "srcd;numerical")
        set_tests_properties(srcd_pr09_march PROPERTIES TIMEOUT 3600)
        # PR 11: the loop realization on the committed 100 nm cube's own state (V2 on AIMMS's state needs
        # SRCD_REPORTED_MESHES and SRCD_PR11_AIMMS_STATE and is reported not evaluated without them). PRs 10 and 12
        # read the reported meshes of PR 7 (SRCD_REPORTED_MESHES), as PRs 7 and 8 do, and are run by hand.
        add_test(NAME srcd_pr11_loop_realization
                 COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/srcd/validation/validate_pr.py
                         --pr 11 --level quick --build ${CMAKE_BINARY_DIR}
                         --out ${CMAKE_CURRENT_BINARY_DIR}/validation_pr11)
        set_property(TEST srcd_pr11_loop_realization APPEND PROPERTY LABELS "srcd;numerical")
        set_tests_properties(srcd_pr11_loop_realization PROPERTIES TIMEOUT 3600)
    else()
        message(WARNING "BUILD_SRCD: without SUNDIALS the validations of the mean field and the march (PR 6, PR 9) are not registered")
    endif()
    # PR 13: the findings for the manuscript, held to the case files they are gathered from
    add_test(NAME srcd_findings
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/srcd/validation/gather_findings.py --check)
    set_property(TEST srcd_findings APPEND PROPERTY LABELS "srcd")
    add_test(NAME srcd_pr07_meshes
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/srcd/validation/validate_pr.py
                     --pr 7 --level quick --build ${CMAKE_BINARY_DIR}
                     --out ${CMAKE_CURRENT_BINARY_DIR}/validation_pr07)
    set_property(TEST srcd_pr07_meshes APPEND PROPERTY LABELS "srcd;numerical")
    set_tests_properties(srcd_pr07_meshes PROPERTIES TIMEOUT 1200)
    add_test(NAME srcd_pr08_fast_step
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/srcd/validation/validate_pr.py
                     --pr 8 --level quick --build ${CMAKE_BINARY_DIR}
                     --out ${CMAKE_CURRENT_BINARY_DIR}/validation_pr08)
    set_property(TEST srcd_pr08_fast_step APPEND PROPERTY LABELS "srcd;numerical")
    set_tests_properties(srcd_pr08_fast_step PROPERTIES TIMEOUT 1800)
else()
    message(WARNING "BUILD_SRCD: no Python 3 interpreter, so the SRCD validations are not registered with CTest")
endif()
