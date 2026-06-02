cmake_minimum_required(VERSION 3.10)
project(mapper)

add_executable(mapper mapper.cpp)

target_link_libraries(mapper PRIVATE alignment minimizers core)
