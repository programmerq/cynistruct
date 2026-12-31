# cynistruct — from-scratch matrix structural-analysis (load-path) solver core.
# @design 2026-07-20 — header-only math core + CTest closed-form suite. C++17,
# warnings-as-quality (-Wall -Wextra). No external dependencies (std lib only).

cmake_minimum_required(VERSION 3.13)
project(cynistruct CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_library(loadpath INTERFACE)
target_include_directories(loadpath INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(loadpath INTERFACE cxx_std_17)

# MSVC spells the same intent /W4 (its -Wall is every informational warning),
# needs /EHsc for standard C++ exceptions, and /permissive- for standard name
# lookup; /utf-8 because the sources carry UTF-8 comments.
if(MSVC)
  add_compile_options(/W4 /EHsc /permissive- /utf-8)
else()
  add_compile_options(-Wall -Wextra)
endif()

# Warnings as errors. CI builds every lane with it on; a developer build keeps
# it off by default so a new compiler's new warning does not block local work.
option(LOADPATH_WERROR "Treat compiler warnings as errors" OFF)
if(LOADPATH_WERROR)
  if(MSVC)
    add_compile_options(/WX)
  else()
    add_compile_options(-Werror)
  endif()
endif()

# AddressSanitizer + UndefinedBehaviorSanitizer build, for the CI sanitiser
# lanes (.github/workflows/ctest.yml). Any report aborts the test.
# gcc and clang only.
option(LOADPATH_SANITIZE "Build with -fsanitize=address,undefined" OFF)
if(LOADPATH_SANITIZE AND MSVC)
  message(FATAL_ERROR "LOADPATH_SANITIZE is for gcc and clang")
endif()
if(LOADPATH_SANITIZE)
  add_compile_options(-fsanitize=address,undefined -fno-sanitize-recover=all
                      -fno-omit-frame-pointer)
  add_link_options(-fsanitize=address,undefined -fno-sanitize-recover=all)
endif()

enable_testing()

set(LOADPATH_TESTS
  test_linalg
  test_eigensolver
  test_beam_element_local
  test_transform
  test_cantilever_bending
  test_torsion
  test_propped_cantilever
  test_portal_frame
  test_equilibrium
  test_yaml_lite
  test_model_io
  test_report
  test_frame_gen
  test_loadcases
  test_case_checks
  test_mass_model
  test_scenario_cases
  test_svg_view
  test_standalone_svg
  test_span_loads
  test_partial_span_loads
  test_member_strain
  test_joint_springs
  test_joint_io
  test_diagnostics
  test_vehicle_agnostic
  test_validation_reference_cases
  test_reference_aster_ssll
  test_skew_support
  test_load_combinations
  test_skyline
  test_tapered_members
  test_joint_block
)

foreach(t ${LOADPATH_TESTS})
  add_executable(${t} tests/${t}.cpp)
  target_link_libraries(${t} PRIVATE loadpath)
  target_include_directories(${t} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  add_test(NAME ${t} COMMAND ${t})
endforeach()

# The thin CLI driver.
add_executable(loadpath_cli src/main.cpp)
target_link_libraries(loadpath_cli PRIVATE loadpath)
set_target_properties(loadpath_cli PROPERTIES OUTPUT_NAME loadpath)

# Data-integrity test: needs the on-disk path to the cited alloy table.
add_executable(test_alloys_data tests/test_alloys_data.cpp)
target_link_libraries(test_alloys_data PRIVATE loadpath)
target_include_directories(test_alloys_data PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
target_compile_definitions(test_alloys_data PRIVATE
  LOADPATH_ALLOYS_PATH="${CMAKE_CURRENT_SOURCE_DIR}/data/alloys.yaml")
add_test(NAME test_alloys_data COMMAND test_alloys_data)

# Joint-class library test: needs the on-disk path to the joint library.
add_executable(test_joint_library tests/test_joint_library.cpp)
target_link_libraries(test_joint_library PRIVATE loadpath)
target_include_directories(test_joint_library PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
target_compile_definitions(test_joint_library PRIVATE
  LOADPATH_JOINTS_PATH="${CMAKE_CURRENT_SOURCE_DIR}/data/joints.yaml")
add_test(NAME test_joint_library COMMAND test_joint_library)

# The tube-frame demo deck: needs its on-disk path.
add_executable(test_tube_frame tests/test_tube_frame.cpp)
target_link_libraries(test_tube_frame PRIVATE loadpath)
target_include_directories(test_tube_frame PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
target_compile_definitions(test_tube_frame PRIVATE
  LOADPATH_TUBE_FRAME_PATH="${CMAKE_CURRENT_SOURCE_DIR}/models/tube_frame.yaml")
add_test(NAME test_tube_frame COMMAND test_tube_frame)

add_executable(test_published_structures tests/test_published_structures.cpp)
target_link_libraries(test_published_structures PRIVATE loadpath)
target_include_directories(test_published_structures PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
target_compile_definitions(test_published_structures PRIVATE
  LOADPATH_PUBLISHED_DIR="${CMAKE_CURRENT_SOURCE_DIR}/models/published")
add_test(NAME test_published_structures COMMAND test_published_structures)

add_executable(test_shell_element tests/test_shell_element.cpp)
target_link_libraries(test_shell_element PRIVATE loadpath)
target_include_directories(test_shell_element PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
add_test(NAME test_shell_element COMMAND test_shell_element)

add_executable(test_panel_buckling tests/test_panel_buckling.cpp)
target_link_libraries(test_panel_buckling PRIVATE loadpath)
target_include_directories(test_panel_buckling PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
add_test(NAME test_panel_buckling COMMAND test_panel_buckling)

add_executable(test_buckling tests/test_buckling.cpp)
target_link_libraries(test_buckling PRIVATE loadpath)
target_include_directories(test_buckling PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
add_test(NAME test_buckling COMMAND test_buckling)

add_executable(test_frequencies tests/test_frequencies.cpp)
target_link_libraries(test_frequencies PRIVATE loadpath)
target_include_directories(test_frequencies PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
add_test(NAME test_frequencies COMMAND test_frequencies)

add_executable(test_laminate tests/test_laminate.cpp)
target_link_libraries(test_laminate PRIVATE loadpath)
target_include_directories(test_laminate PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
add_test(NAME test_laminate COMMAND test_laminate)

add_executable(test_layer_failure tests/test_layer_failure.cpp)
target_link_libraries(test_layer_failure PRIVATE loadpath)
target_include_directories(test_layer_failure PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
add_test(NAME test_layer_failure COMMAND test_layer_failure)

add_executable(test_section_shape tests/test_section_shape.cpp)
target_link_libraries(test_section_shape PRIVATE loadpath)
target_include_directories(test_section_shape PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
add_test(NAME test_section_shape COMMAND test_section_shape)

add_executable(test_member_stress tests/test_member_stress.cpp)
target_link_libraries(test_member_stress PRIVATE loadpath)
target_include_directories(test_member_stress PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
add_test(NAME test_member_stress COMMAND test_member_stress)

# Payoff/sensitivity smoke test: needs the joint library path.
add_executable(test_joint_payoff tests/test_joint_payoff.cpp)
target_link_libraries(test_joint_payoff PRIVATE loadpath)
target_include_directories(test_joint_payoff PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
target_compile_definitions(test_joint_payoff PRIVATE
  LOADPATH_JOINTS_PATH="${CMAKE_CURRENT_SOURCE_DIR}/data/joints.yaml")
add_test(NAME test_joint_payoff COMMAND test_joint_payoff)

# Cross-solver comparison against PyNite (tools/pynite_compare.py) on seeded
# random frames, plus its self-test with a defect injected on the PyNite side.
# Both exit 77 (reported as skipped) when PyNite is not installed, which is the
# case in CI; run them locally after `pip install PyNiteFEA==3.0.0`.
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
  # models/published/*.yaml must be what their generator writes.
  add_test(NAME published_decks_current
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/gen_published_decks.py --check)
  add_test(NAME pynite_compare
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/pynite_compare.py
            --loadpath $<TARGET_FILE:loadpath_cli> --frames 25)
  add_test(NAME pynite_compare_self_test
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/pynite_compare.py
            --loadpath $<TARGET_FILE:loadpath_cli> --self-test)
  set_tests_properties(pynite_compare pynite_compare_self_test
    PROPERTIES SKIP_RETURN_CODE 77)

  # Cross-solver comparison against Frame3DD (tools/frame3dd_compare.py), same
  # pattern: skipped (77) when no frame3dd binary is found, as in CI. Point
  # FRAME3DD_EXECUTABLE at a local build, or put frame3dd on PATH.
  find_program(FRAME3DD_EXECUTABLE frame3dd)
  set(_f3dd_arg)
  if(FRAME3DD_EXECUTABLE)
    set(_f3dd_arg --frame3dd ${FRAME3DD_EXECUTABLE})
  endif()
  add_test(NAME frame3dd_compare
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/frame3dd_compare.py
            --loadpath $<TARGET_FILE:loadpath_cli> ${_f3dd_arg} --frames 25)
  add_test(NAME frame3dd_compare_self_test
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/frame3dd_compare.py
            --loadpath $<TARGET_FILE:loadpath_cli> ${_f3dd_arg} --self-test)
  set_tests_properties(frame3dd_compare frame3dd_compare_self_test
    PROPERTIES SKIP_RETURN_CODE 77)
endif()
