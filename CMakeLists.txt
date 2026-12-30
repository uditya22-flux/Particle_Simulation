cmake_minimum_required(VERSION 3.16)
project(particle_simulation VERSION 2.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-Wall -Wextra -Wpedantic)
endif()

add_library(particle_physics STATIC
    src/particle2d.cpp
    src/particle3d.cpp
)
target_include_directories(particle_physics PUBLIC include)

add_executable(sim2d src/sim2d_main.cpp)
target_link_libraries(sim2d PRIVATE particle_physics)

add_executable(sim3d src/sim3d_main.cpp)
target_link_libraries(sim3d PRIVATE particle_physics)

add_executable(stage2 2d/stage2.cpp)

enable_testing()
add_executable(test_physics tests/test_physics.cpp)
target_link_libraries(test_physics PRIVATE particle_physics)
add_test(NAME physics_validation COMMAND test_physics)
