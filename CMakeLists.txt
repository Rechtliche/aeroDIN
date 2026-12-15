# VTOL aero solver — корневой CMake (интегратор). Windows/MSVC 2022 — основная платформа,
# Linux/GCC — для CI и проверок. Каждый модуль собирается, если его папка уже есть.
cmake_minimum_required(VERSION 3.21)
project(vtol_solver VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(VTOL_BUILD_GUI   "Собрать Qt 6 GUI" ON)
option(VTOL_BUILD_TESTS "Собрать тесты" ON)
option(VTOL_USE_OPENMP  "OpenMP в решателях" ON)

if(MSVC)
  add_compile_options(/W4 /permissive- /utf-8 /EHsc)
  add_compile_definitions(_USE_MATH_DEFINES NOMINMAX)
else()
  add_compile_options(-Wall -Wextra -Wpedantic)
endif()

if(VTOL_USE_OPENMP)
  find_package(OpenMP)
endif()

if(VTOL_BUILD_TESTS)
  enable_testing()
endif()

# Порядок важен: interfaces -> core/geom -> physics -> core -> gui -> app
# vtol::geom (core/geom) — геометрия без движка, нужна physics; vtol::core зависит от physics.
add_subdirectory(interfaces)
foreach(mod core/geom physics core gui app)
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${mod}/CMakeLists.txt)
    if(mod STREQUAL "gui" AND NOT VTOL_BUILD_GUI)
      continue()
    endif()
    add_subdirectory(${mod})
  else()
    message(STATUS "vtol: модуль '${mod}' ещё не создан — пропускаю")
  endif()
endforeach()
