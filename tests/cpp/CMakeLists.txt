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
  URL_HASH SHA256=65fab701d9829d38cb77c14acdc431d2108bfdbf8979e40eb8ae567edf10b27c
)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

# one executable for all of CLEO's C++ unit tests
# to add a test: add its .cpp file to SOURCES and the CLEO library it tests to LINKLIBS
set(SOURCES
"main.cpp"
"test_kokkos.cpp"
"superdrops/collisions/test_shuffle.cpp"
)
add_executable(cleo_unit_tests ${SOURCES})

set(LINKLIBS superdrops)
target_link_libraries(cleo_unit_tests PRIVATE GTest::gtest Kokkos::kokkos ${LINKLIBS})
add_test(NAME cleo_unit_tests COMMAND cleo_unit_tests)
