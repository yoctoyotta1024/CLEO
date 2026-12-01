# set cmake version
if(NOT DEFINED CMAKE_MINIMUM_REQUIRED_VERSION)
  cmake_minimum_required(VERSION 3.18.0)
endif()

# fetch and make GoogleTest library available
include(FetchContent)
FetchContent_Declare(
  googletest
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE
  URL https://github.com/google/googletest/archive/refs/tags/v1.17.0.tar.gz
)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

# one executable for all of CLEO's C++ unit tests
add_executable(cleo_unit_tests main.cpp test_kokkos.cpp)
target_link_libraries(cleo_unit_tests PRIVATE GTest::gtest Kokkos::kokkos)
add_test(NAME cleo_unit_tests COMMAND cleo_unit_tests)
