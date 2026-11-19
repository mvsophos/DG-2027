cmake_minimum_required(VERSION 3.20)

project(dg-2d CXX)

set(CMAKE_CXX_STANDARD 20)

find_package(MPI REQUIRED)
include_directories(${MPI_CXX_INCLUDE_DIRS})

include_directories(. /usr/include/petsc)

if (NOT MSVC)
  set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fopenmp")
  set(DG_2D_LIBS pthread petsc gomp MPI::MPI_CXX)
endif ()

# Отключение gl-плагина hwloc: иначе PetscInitialize виснет на X11 внутри MPI_Init.
set(DG_2D_HWLOC_COMPONENTS "-gl" CACHE STRING
    "hwloc components to exclude at startup (empty string disables the fix)")

add_executable(
  dg-2d
  src/io.hpp
  src/mesh.hpp
  src/solver.hpp
  src/vector.hpp
  src/io.cpp
  src/main.cpp
  src/mesh.cpp
  src/solver.cpp
)

target_link_libraries(dg-2d ${DG_2D_LIBS})

add_executable(
  dg-2d-ns
  src/io.hpp
  src/mesh.hpp
  src/ns_solver.hpp
  src/vector.hpp
  src/io.cpp
  src/main_ns.cpp
  src/mesh.cpp
  src/ns_solver.cpp
)

target_link_libraries(dg-2d-ns ${DG_2D_LIBS})

# Отключение gl-плагина hwloc: иначе PetscInitialize виснет на X11 внутри MPI_Init.
target_compile_definitions(dg-2d PRIVATE DG_2D_HWLOC_COMPONENTS="${DG_2D_HWLOC_COMPONENTS}")
target_compile_definitions(dg-2d-ns PRIVATE DG_2D_HWLOC_COMPONENTS="${DG_2D_HWLOC_COMPONENTS}")
