cmake_minimum_required(VERSION 3.10)
project(minimizers VERSION 0.1.0)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

add_library(minimizers src/minimizers.cpp)

target_include_directories(minimizers PUBLIC include)
target_link_libraries(minimizers PUBLIC core)
