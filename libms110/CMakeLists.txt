cmake_minimum_required(VERSION 3.10)
project(ms110 VERSION 0.1.0 LANGUAGES C)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

option(MS110DEMOD_BUILD_EXAMPLES "Build the ms110file example" ON)
option(MS110DEMOD_BUILD_TESTS    "Build the self-test"         ON)

add_library(ms110
  src/tables.c
  src/tx.c
  src/soft.c
  src/dsp.c
  src/decode.c
  src/equalize.c
  src/chanest.c
  src/rx.c
)

target_include_directories(ms110
  PUBLIC  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
          $<INSTALL_INTERFACE:include>
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src
)

target_compile_definitions(ms110 PRIVATE _USE_MATH_DEFINES)

if(NOT MSVC)
  target_compile_options(ms110 PRIVATE -Wall -Wextra)
  find_library(M_LIB m)
  if(M_LIB)
    target_link_libraries(ms110 PUBLIC ${M_LIB})
  endif()
endif()

set_target_properties(ms110 PROPERTIES
  VERSION   ${PROJECT_VERSION}
  SOVERSION 0
  PUBLIC_HEADER include/ms110.h
)

if(MS110DEMOD_BUILD_EXAMPLES)
  add_executable(ms110file examples/ms110file.c)
  target_link_libraries(ms110file PRIVATE ms110)
endif()

if(MS110DEMOD_BUILD_TESTS)
  enable_testing()
  add_executable(test_ms110 tests/test_ms110.c)
  target_link_libraries(test_ms110 PRIVATE ms110)
  target_include_directories(test_ms110 PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
  target_compile_definitions(test_ms110 PRIVATE _USE_MATH_DEFINES)
  add_test(NAME selftest COMMAND test_ms110)

  # Differential test against the Swift reference transmitter. Needs the
  # generator's clean reference set, which lives
  # outside this repository, so it is only wired up when present.
  add_executable(ms110tx tests/ms110tx.c)
  target_link_libraries(ms110tx PRIVATE ms110)
  target_include_directories(ms110tx PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

  add_test(NAME tx_differential
           COMMAND ms110tx ${CMAKE_CURRENT_SOURCE_DIR}/../testfiles)

  add_executable(ms110loop tests/ms110loop.c)
  target_link_libraries(ms110loop PRIVATE ms110)
  target_include_directories(ms110loop PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
  add_test(NAME tx_loopback COMMAND ms110loop)

  add_executable(ms110soft tests/ms110soft.c)
  target_link_libraries(ms110soft PRIVATE ms110)
  target_include_directories(ms110soft PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

  add_executable(ms110xvi tests/ms110xvi.c tests/chansim.c)
  target_link_libraries(ms110xvi PRIVATE ms110)
  target_include_directories(ms110xvi PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

  add_executable(ms110gen tests/ms110gen.c)
  target_link_libraries(ms110gen PRIVATE ms110)
  target_include_directories(ms110gen PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

  add_executable(chandump tests/chandump.c tests/chansim.c)
  target_link_libraries(chandump PRIVATE ms110)
  target_include_directories(chandump PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

  # White-box: includes chanest.c directly, links deps but NOT the library
  add_executable(ms110dfe tests/ms110dfe.c tests/chansim.c src/dsp.c src/tables.c src/equalize.c src/decode.c src/soft.c src/tx.c)
  target_include_directories(ms110dfe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src ${CMAKE_CURRENT_SOURCE_DIR}/include)
  if(M_LIB)
    target_link_libraries(ms110dfe PRIVATE ${M_LIB})
  endif()

  add_executable(ms110diff tests/ms110diff.c)
  target_link_libraries(ms110diff PRIVATE ms110)
  target_include_directories(ms110diff PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

  # Sync-on-Data: acquire and identify a link entered mid-transmission.
  add_executable(ms110late tests/ms110late.c)
  target_link_libraries(ms110late PRIVATE ms110)
  target_include_directories(ms110late PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

  # The equalizer bench: a clean burst through a Watterson channel, scored
  # against the known transmitted symbol stream.
  add_executable(ms110chan tests/ms110chan.c tests/chansim.c)
  target_link_libraries(ms110chan PRIVATE ms110)
  target_include_directories(ms110chan PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

  set(MS110_TESTFILES "${CMAKE_CURRENT_SOURCE_DIR}/../testfiles"
      CACHE PATH "Clean reference bursts (iq/audio/tribits) for the diff test")
  if(EXISTS "${MS110_TESTFILES}/reference.txt")
    file(GLOB MS110_REF_TRIBITS "${MS110_TESTFILES}/*.tribits.txt")
    foreach(t ${MS110_REF_TRIBITS})
      string(REGEX REPLACE "\\.tribits\\.txt$" "" base "${t}")
      get_filename_component(name "${base}" NAME)
      add_test(NAME diff_${name}
               COMMAND ms110diff "${base}.iq.wav" "${t}"
                                 --expect "MS110 REFERENCE 0123456789 ")
    endforeach()
  endif()
endif()

include(GNUInstallDirs)
install(TARGETS ms110
  LIBRARY       DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE       DESTINATION ${CMAKE_INSTALL_LIBDIR}
  PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)
