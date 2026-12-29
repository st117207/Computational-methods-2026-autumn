cmake_minimum_required(VERSION 3.16)

project(matrix_generation
    VERSION 0.1.0
    DESCRIPTION "Library for generating test matrices"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(matrix_generation STATIC test_eigen.cpp)

target_include_directories(matrix_generation PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:include>)

if(MSVC)
    target_compile_options(matrix_generation PRIVATE /W4)
else()
    target_compile_options(matrix_generation PRIVATE -Wall -Wextra)
endif()

include(GNUInstallDirs)

install(TARGETS matrix_generation
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(FILES test_eigen.hpp DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

# --- Tests ---
include(FetchContent)

set(GOOGLETEST_VERSION 1.14.0)
FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v${GOOGLETEST_VERSION}
)

# Отключаем установку googletest в системные каталоги.
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)

FetchContent_MakeAvailable(googletest)

enable_testing()

add_executable(matrix_generation_tests tests/test_matrix_properties.cpp)

target_link_libraries(matrix_generation_tests
    PRIVATE
        matrix_generation
        GTest::gtest_main)

add_test(NAME matrix_generation_tests
         COMMAND matrix_generation_tests)