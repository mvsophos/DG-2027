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

add_executable(
  dg-2d
  io.hpp
  mesh.hpp
  solver.hpp
  vector.hpp
  io.cpp
  main.cpp
  mesh.cpp
  solver.cpp
)

target_link_libraries(dg-2d ${DG_2D_LIBS})
