cmake_minimum_required(VERSION 3.16)
project(metamer-sk CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -march=native")

find_package(ZLIB REQUIRED)

add_executable(metamer-sk src/main.cpp)
target_include_directories(metamer-sk PRIVATE src)
target_link_libraries(metamer-sk PRIVATE ZLIB::ZLIB)

enable_testing()
add_executable(test_core tests/test_core.cpp)
target_include_directories(test_core PRIVATE src)
target_link_libraries(test_core PRIVATE ZLIB::ZLIB)
add_test(NAME core COMMAND test_core)
