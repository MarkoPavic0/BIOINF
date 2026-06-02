cmake_minimum_required(VERSION 3.10)
project(core_utils VERSION 0.1.0)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

add_library(core
  src/cigar.cpp
  src/parse.cpp
  src/stats.cpp
  src/minimizer_index.cpp
)

target_include_directories(core PUBLIC include)
target_link_libraries(core PUBLIC bioparser minimizers)

if(WIN32)
  target_link_libraries(core PUBLIC psapi)
endif()
