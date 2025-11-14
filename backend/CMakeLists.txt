cmake_minimum_required(VERSION 3.10)
project(RayleighBenardSimulator VERSION 1.0)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)



if (NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Threads REQUIRED)

set(SOLVER_SOURCES src/LBMSolver.cpp)

include_directories(${CMAKE_SOURCE_DIR}/include)


set(SOLVER_HEADERS
  include/Parameters.hpp
  include/LBMSolver.hpp
)

add_executable(simulator
  ${SOLVER_SOURCES}
  src/main.cpp
)

target_include_directories(simulator
PRIVATE `src)
target_link_libraries(simulator
PRIVATE Threads::Threads)

