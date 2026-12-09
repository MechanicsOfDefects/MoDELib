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
get_property(SRCD_MEAN_FIELD GLOBAL PROPERTY SRCD_MEAN_FIELD)   # src/SRCD sets it when SUNDIALS 7 is found
if(SRCD_MEAN_FIELD)
    add_executable(SRCDMeanField SRCDMeanField.cpp)
    target_link_libraries(SRCDMeanField PRIVATE MoDELibSRCD)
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
    else()
        message(WARNING "BUILD_SRCD: without SUNDIALS the mean field's validation (PR 6) is not registered")
    endif()
else()
    message(WARNING "BUILD_SRCD: no Python 3 interpreter, so the SRCD validations are not registered with CTest")
endif()
