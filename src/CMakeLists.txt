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

set(CMAKE_INCLUDE_CURRENT_DIR ON)
set(CMAKE_C_STANDARD 99)

configure_file(version.h.in version.h @ONLY)
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}")
find_package(GSL 2.6 REQUIRED)
find_package(Jibal 0.3.14 REQUIRED)
find_package(LibXml2 REQUIRED)
find_package(Readline)
find_package(OpenMP)

if(WIN32)
    find_path(GETOPT_INCLUDE_DIR getopt.h)
    find_library(GETOPT_LIBRARY getopt)
endif()

if(APPLE)
    include(../rpathmagic.cmake) # Maybe a temporary fix to some library issues
endif ()

if(UNIX)
    set(JABS_PLUGINS TRUE)
    add_compile_definitions(JABS_PLUGINS)
endif ()

add_library(jabsscript STATIC
        script/units.c script/value.c script/lexer.c script/ast.c script/parser.c script/interp.c
        )
target_include_directories(jabsscript PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(jabsscript PRIVATE "$<$<BOOL:${UNIX}>:m>")

add_library(jabsobjects OBJECT
        sample.c brick.c tpnd.c ion.c simulation.c reaction.c options.c
        spectrum.c fit.c fit_params.c rotate.c detector.c jabs.c
        roughness.c  script.c  generic.c message.c aperture.c
        geostragg.c  script_command.c script_session.c script_file.c script_host.c script_props.c script_args.c script_argdef.c script_complete.c script_functions.c lm.c
        calibration.c prob_dist.c idf2jbs.c idfelementparsers.c
        idfparse.c nuclear_stopping.c stop.c des.c
        simulation_workspace.c sim_reaction.c sim_calc_params.c
        histogram.c gsl_inline.c scatint.c screening.c simulation2idf.c nlh.c ms.c pileup.c tail.c table.c
        "$<$<BOOL:${JABS_PLUGINS}>:plugin.c>"
        "$<$<BOOL:${WIN32}>:win_compat.c>"
        )
target_include_directories(jabsobjects PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}" ${GETOPT_INCLUDE_DIR})
target_link_libraries(jabsobjects
    PUBLIC jibal
    PUBLIC GSL::gsl
    PUBLIC LibXml2::LibXml2
    PUBLIC "$<$<BOOL:${UNIX}>:m>"
    PUBLIC ${GETOPT_LIBRARY} gitwatcher
    PUBLIC jabsscript
    )
if(OpenMP_C_FOUND)
    target_link_libraries(jabsobjects PUBLIC OpenMP::OpenMP_C)
endif()
if(READLINE_FOUND)
    target_link_libraries(jabsobjects PUBLIC ${Readline_LIBRARY})
    target_include_directories(jabsobjects PUBLIC ${Readline_INCLUDE_DIR})
    add_compile_definitions(_READLINE)
endif()

add_executable(jabs main.c)
target_link_libraries(jabs PRIVATE jabsobjects)

add_executable(amsel amsel.c ms.c)
target_link_libraries(amsel PRIVATE jibal PRIVATE GSL::gsl)

add_executable(ms_table EXCLUDE_FROM_ALL ms_table.c) # Generator of the multiple scattering tables in ms.c
target_link_libraries(ms_table PRIVATE GSL::gsl PRIVATE "$<$<BOOL:${UNIX}>:m>")
if(OpenMP_C_FOUND)
    target_link_libraries(ms_table PRIVATE OpenMP::OpenMP_C)
endif()

add_executable(stop_accuracy EXCLUDE_FROM_ALL
        stop_accuracy.c stop.c ion.c sample.c nuclear_stopping.c ms.c message.c roughness.c generic.c rotate.c sim_calc_params.c prob_dist.c script_argdef.c table.c
        "$<$<BOOL:${WIN32}>:win_compat.c>"
        )
target_link_libraries(stop_accuracy PRIVATE jibal PRIVATE GSL::gsl PRIVATE jabsscript PRIVATE "$<$<BOOL:${UNIX}>:m>")

install(TARGETS jabs RUNTIME DESTINATION bin)

if(0)
    if(DEBUG_MODE)
        add_subdirectory(des_table_test)
    endif()
endif()
