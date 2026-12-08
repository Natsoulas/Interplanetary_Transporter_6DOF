cmake_minimum_required(VERSION 3.14)
project(sim6dof LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  add_compile_options(-Wall -Wextra -Wpedantic)
endif()

add_library(sim6dof_core
  src/attitude.cpp
  src/orbit.cpp
  src/model.cpp
  src/control.cpp
  src/allocation.cpp
  src/pwpf.cpp
  src/dynamics.cpp
  src/simulation.cpp
  src/placement.cpp
)
target_include_directories(sim6dof_core PUBLIC include)

add_executable(sim6dof apps/main.cpp)
target_link_libraries(sim6dof PRIVATE sim6dof_core)

add_executable(planet_orbits apps/planet_orbits.cpp)
target_link_libraries(planet_orbits PRIVATE sim6dof_core)

add_executable(thruster_placement apps/thruster_placement.cpp)
target_link_libraries(thruster_placement PRIVATE sim6dof_core)

enable_testing()
add_executable(sim6dof_tests tests/test_main.cpp)
target_link_libraries(sim6dof_tests PRIVATE sim6dof_core)
target_compile_definitions(sim6dof_tests PRIVATE SIM6DOF_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME sim6dof_tests COMMAND sim6dof_tests)
