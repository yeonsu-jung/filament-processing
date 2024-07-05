cmake_minimum_required(VERSION 3.12)
project(linking)

set(CMAKE_CXX_STANDARD 17)

set(CMAKE_BUILD_TYPE Release)
set(CMAKE_CXX_FLAGS "-O3 -DNDEBUG -Wno-deprecated-declarations")
set(CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)

# Set build type and flags
# set(CMAKE_BUILD_TYPE Debug)
# set(CMAKE_CXX_FLAGS_DEBUG "-O0 -g")

# Set output directory
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# Set threading preference
set(THREADS_PREFER_PTHREAD_FLAG ON)

# Find necessary packages
# find_package(Python3 COMPONENTS Interpreter Development REQUIRED)

set(pybind11_DIR /Users/yeonsu/anaconda3/envs/jax-env/lib/python3.8/site-packages/pybind11/share/cmake/pybind11)
find_package(pybind11 REQUIRED)

set(Eigen3_DIR /opt/homebrew/Cellar/eigen/3.4.0_1/share/eigen3/cmake)
find_package(Eigen3 3.4 REQUIRED)

find_package(TBB REQUIRED)

find_package(Boost REQUIRED)

include_directories(${Boost_INCLUDE_DIRS})
include_directories(${CMAKE_SOURCE_DIR}/deps/)


# Create the pybind11 module
pybind11_add_module(filamentprocessing MODULE wrapper.cpp filamentProcessing.cpp)
# pybind11_add_module(linking MODULE linking.cpp)

# target_link_libraries(linking PRIVATE Eigen3::Eigen TBB::tbb)

# Link libraries to the pybind11 module
target_link_libraries(filamentprocessing PRIVATE Eigen3::Eigen TBB::tbb)

#