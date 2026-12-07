# Isolated, reproducible fixture; preserve all inputs and logs on failure.
string(TIMESTAMP stamp "%Y%m%d%H%M%S")
string(RANDOM LENGTH 8 ALPHABET 0123456789abcdef nonce)
set(folder "${CMAKE_CURRENT_BINARY_DIR}/periodic-evolution-${CORE}-${stamp}-${nonce}")
set(log "${folder}.log")
execute_process(COMMAND "${CMAKE_COMMAND}" -E env
    OMP_NUM_THREADS=4 OMP_PROC_BIND=false BENCH_CORE_TYPE=${CORE}
    BENCH_TREE_DEPTH=2 BENCH_EVOLUTION_REGRESSION=1 BENCH_CONCENTRATION_MAX_IMAGES=64
    "${EXECUTABLE}" "${ROOT}" FMM 1 0 20 0 1 "${folder}" 6
    RESULT_VARIABLE result OUTPUT_FILE "${log}" ERROR_FILE "${log}" TIMEOUT 540)
file(READ "${log}" output)
string(REGEX MATCHALL "(EVOLUTION[^\n]*|PASS fixed-source[^\n]*|PASS periodic[^\n]*|BENCH FAILED[^\n]*)" diagnostics "${output}")
foreach(line IN LISTS diagnostics)
    message("${line}")
endforeach()
if(NOT "${result}" STREQUAL "0")
    message(FATAL_ERROR "Periodic ${CORE} evolution failed (${result}); inputs and results: ${folder}; log: ${log}")
endif()
file(REMOVE_RECURSE "${folder}")
file(REMOVE "${log}")
