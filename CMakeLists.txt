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

add_compile_options(-Wall -Wextra)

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
  test_mass_model
  test_scenario_cases
  test_svg_view
  test_standalone_svg
  test_span_loads
  test_joint_springs
  test_joint_io
  test_diagnostics
  test_vehicle_agnostic
  test_validation_reference_cases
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

# Payoff/sensitivity smoke test: needs the joint library path.
add_executable(test_joint_payoff tests/test_joint_payoff.cpp)
target_link_libraries(test_joint_payoff PRIVATE loadpath)
target_include_directories(test_joint_payoff PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
target_compile_definitions(test_joint_payoff PRIVATE
  LOADPATH_JOINTS_PATH="${CMAKE_CURRENT_SOURCE_DIR}/data/joints.yaml")
add_test(NAME test_joint_payoff COMMAND test_joint_payoff)
