cmake_minimum_required(VERSION 3.10)
project(alignment VERSION 0.1.0)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

add_library(alignment src/alignment.cpp)

target_include_directories(alignment PUBLIC include)
