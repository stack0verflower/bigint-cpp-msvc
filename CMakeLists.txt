cmake_minimum_required(VERSION 3.15)
project(BigInt)

set(CMAKE_CXX_STANDARD 20)

include_directories(include)

add_library(bigint src/bigint.cpp)

add_executable(main main.cpp)
target_link_libraries(main bigint)

find_package(GTest CONFIG REQUIRED)

add_executable(tests tests/test.cpp)
target_link_libraries(tests bigint GTest::gtest GTest::gtest_main)