cmake_minimum_required(VERSION 3.30)
get_filename_component(program "${CLI}" NAME_WE)
set(work "${CMAKE_CURRENT_BINARY_DIR}/test-${program}")
file(MAKE_DIRECTORY "${work}/results")

function(check_output expected)
    file(REMOVE "${work}/${expected}")
    execute_process(COMMAND "${CLI}" -i "${DATA}/cube.mesh" -f "${DATA}/cube.fra" -s 2 ${ARGN}
        WORKING_DIRECTORY "${work}" OUTPUT_VARIABLE log COMMAND_ERROR_IS_FATAL ANY)
    if(NOT log MATCHES "Minimum Jacobian determinant: 8[\r\n]" OR
       NOT log MATCHES "Inverted or flat tetrahedra: 0" OR
       NOT EXISTS "${work}/${expected}")
        message(FATAL_ERROR "Expected scaled cube map in ${expected}: ${log}")
    endif()
endfunction()

check_output(cube.hexex)
check_output(results/cube.hexex --out results)
check_output(custom.hexex -o custom)
check_output(custom.geogram.hexex --out custom.geogram)
check_output(explicit.hexex -o explicit.hexex --mode seamless)

# Boundary snapping distinguishes igm from seamless on this field.
set(inputs -i "${DATA}/bipyramid.mesh" -f "${DATA}/bipyramid.fra")
execute_process(COMMAND "${CLI}" ${inputs} -o default.hexex
    WORKING_DIRECTORY "${work}" COMMAND_ERROR_IS_FATAL ANY)
execute_process(COMMAND "${CLI}" ${inputs} --mode igm -o igm.hexex
    WORKING_DIRECTORY "${work}" COMMAND_ERROR_IS_FATAL ANY)
execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files default.hexex igm.hexex
    WORKING_DIRECTORY "${work}" COMMAND_ERROR_IS_FATAL ANY)

file(STRINGS "${work}/cube.hexex" lines)
list(LENGTH lines count)
if(NOT count EQUAL 16)
    message(FATAL_ERROR "Expected two counts, eight vertices and six tetrahedra")
endif()
foreach(i RANGE 10 15)
    list(GET lines ${i} row)
    separate_arguments(values UNIX_COMMAND "${row}")
    list(LENGTH values n)
    if(NOT n EQUAL 16)
        message(FATAL_ERROR "Expected four indices and twelve UVW components: ${row}")
    endif()
endforeach()
