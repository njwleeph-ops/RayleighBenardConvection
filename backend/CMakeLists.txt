cmake_minimum_required(VERSION 3.10)
project(RayleighBenard)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_FLAGS_RELEASE "-O3 -march=native -ffast-math -DNDEBUG")

message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "C++ Flags: ${CMAKE_CXX_FLAGS_RELEASE}")

if(APPLE)
  execute_process(
    COMMAND brew --prefix libomp
    OUTPUT_VARIABLE LIBOMP_PREFIX
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
  )

  if(LIBOMP_PREFIX)
    message(STATUS "Found Homebrew libomp at ${LIBOMP_PREFIX}")

    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Xpreprocessor -fopenmp")

    include_directories(${LIBOMP_PREFIX}/include)

    set(OpenMP_LIBRARY "${LIBOMP_PREFIX}/lib/libomp.dylib")

    set(OpenMP_FOUND TRUE)
    message(STATUS "OpenMP enabled for macOS")
  else()
    message(WARNING "OpenMP not found. Install with: brew install libomp")
    set(OpenMP_FOUND FALSE)
  endif()
else()
  find_package(OpenMP)
  if(OpenMP_CXX_FOUND)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    message(Status "OpenMP found (Linux)")
  endif()
endif()

include_directories(${CMAKE_SOURCE_DIR}/include)

set(SOURCES
  src/main.cpp
  src/LBMSolver.cpp
)

add_executable(simulate ${SOURCES})

add_executable(test 
  src/turbulent_test.cpp
)

if(OpenMP_FOUND)
  if(APPLE)
    target_link_libraries(simulate ${OpenMP_LIBRARY})
  else()
    target_link_libraries(simulate OpenMP::OpenMP_CXX)
  endif()
endif()

if(OpenMP_FOUND) 
  if(APPLE)
    target_link_libraries(test ${OpenMP_LIBRARY})
  else()
    traget_link_libraries(test OpenMP::OpenMP_CXX)
  endif()
endif()

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)