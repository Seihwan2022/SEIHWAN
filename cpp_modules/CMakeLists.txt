cmake_minimum_required(VERSION 3.12)
project(molviewer_cpp)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -march=native -ffast-math")

# Find Python and pybind11
find_package(Python COMPONENTS Interpreter Development REQUIRED)
find_package(pybind11 CONFIG REQUIRED)

# Include directories
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include)

# Source files
set(SOURCES
    src/molecule.cpp
    src/bindings.cpp
)

# Create Python module
pybind11_add_module(molviewer_cpp ${SOURCES})

# Link libraries
target_link_libraries(molviewer_cpp PRIVATE)

# Installation
install(TARGETS molviewer_cpp DESTINATION .)
