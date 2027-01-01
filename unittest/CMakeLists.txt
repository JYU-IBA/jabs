#
#    Jaakko's Backscattering Simulator (JaBS)
#    Copyright (C) 2021 - 2026 Jaakko Julin
#
#   This program is free software; you can redistribute it and/or modify
#   it under the terms of the GNU General Public License as published by
#   the Free Software Foundation; either version 2 of the License, or
#   (at your option) any later version.
#   See LICENSE.txt for the full license.
#
set(CMAKE_C_STANDARD 99)
add_executable(script_core_test script_core_test.c)
target_link_libraries(script_core_test PRIVATE jabsscript "$<$<BOOL:${UNIX}>:m>")
add_test(NAME script_core COMMAND script_core_test WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")

add_executable(command_examples_test command_examples_test.c)
target_link_libraries(command_examples_test PRIVATE jabsobjects)
add_test(NAME command_examples COMMAND command_examples_test WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}/example") # Files loaded by examples (detector.jbs)
add_executable(completion_test completion_test.c)
target_link_libraries(completion_test PRIVATE jabsobjects)
add_test(NAME completion COMMAND completion_test WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
add_executable(lm_test lm_test.c)
target_link_libraries(lm_test PRIVATE jabsobjects)
add_test(NAME lm COMMAND lm_test WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
add_executable(check_test check_test.c)
target_link_libraries(check_test PRIVATE jabsobjects)
add_test(NAME check COMMAND check_test WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
add_executable(detector_test detector_test.c)
target_link_libraries(detector_test PRIVATE jabsobjects)
add_test(NAME detector COMMAND detector_test WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
add_executable(tpnd_test tpnd_test.c)
target_link_libraries(tpnd_test PRIVATE jabsobjects)
add_test(NAME tpnd COMMAND tpnd_test WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")

add_executable(ms_shape_test ms_shape_test.c)
target_link_libraries(ms_shape_test PRIVATE jabsobjects)
add_test(NAME ms_shape COMMAND ms_shape_test WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
