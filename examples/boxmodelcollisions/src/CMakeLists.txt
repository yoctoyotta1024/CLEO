# set cmake version
if(NOT DEFINED CMAKE_MINIMUM_REQUIRED_VERSION)
  cmake_minimum_required(VERSION 3.18.0)
  # cmake_minimum_required(VERSION 3.21.1) # if using Kokkos c++ with NVC++ compiler
endif()

# set project name and print directory of this CMakeLists.txt (source directory of project)
project("boxmodelcollisions")
message(STATUS "CLEO including ${PROJECT_NAME} with PROJECT_SOURCE_DIR: ${PROJECT_SOURCE_DIR}")

# Set libraries from CLEO to link with executable
set(CLEOLIBS configuration gridboxes initialise observers runcleo superdrops zarr)

# create primary executable for CLEO uncoupled model golovin kernel box model setup
add_executable(golcolls EXCLUDE_FROM_ALL "main_golcolls.cpp")
add_executable(berrycolls EXCLUDE_FROM_ALL "main_berrycolls.cpp")
add_executable(constcoalcolls EXCLUDE_FROM_ALL "main_constcoalcolls.cpp")
add_executable(consteffhydrocolls EXCLUDE_FROM_ALL "main_consteffhydrocolls.cpp")
add_executable(long1974colls EXCLUDE_FROM_ALL "main_long1974colls.cpp")
add_executable(simmelcolls EXCLUDE_FROM_ALL "main_simmelcolls.cpp")
add_executable(lowlistcolls EXCLUDE_FROM_ALL "main_lowlistcolls.cpp")
add_executable(straubcolls EXCLUDE_FROM_ALL "main_straubcolls.cpp")
add_executable(szakallurbichcolls EXCLUDE_FROM_ALL "main_szakallurbichcolls.cpp")
add_executable(testikstraubcolls EXCLUDE_FROM_ALL "main_testikstraubcolls.cpp")

# Add directories and link libraries to target
target_link_libraries(golcolls PRIVATE cartesiandomain "${CLEOLIBS}")
target_link_libraries(berrycolls PRIVATE cartesiandomain "${CLEOLIBS}")
target_link_libraries(constcoalcolls PRIVATE cartesiandomain "${CLEOLIBS}")
target_link_libraries(consteffhydrocolls PRIVATE cartesiandomain "${CLEOLIBS}")
target_link_libraries(long1974colls PRIVATE cartesiandomain "${CLEOLIBS}")
target_link_libraries(simmelcolls PRIVATE cartesiandomain "${CLEOLIBS}")
target_link_libraries(lowlistcolls PRIVATE cartesiandomain "${CLEOLIBS}")
target_link_libraries(straubcolls PRIVATE cartesiandomain "${CLEOLIBS}")
target_link_libraries(szakallurbichcolls PRIVATE cartesiandomain "${CLEOLIBS}")
target_link_libraries(testikstraubcolls PRIVATE cartesiandomain "${CLEOLIBS}")

target_link_libraries(golcolls PRIVATE Kokkos::kokkos)
target_link_libraries(berrycolls PRIVATE Kokkos::kokkos)
target_link_libraries(constcoalcolls PRIVATE Kokkos::kokkos)
target_link_libraries(consteffhydrocolls PRIVATE Kokkos::kokkos)
target_link_libraries(long1974colls PRIVATE Kokkos::kokkos)
target_link_libraries(simmelcolls PRIVATE Kokkos::kokkos)
target_link_libraries(lowlistcolls PRIVATE Kokkos::kokkos)
target_link_libraries(straubcolls PRIVATE Kokkos::kokkos)
target_link_libraries(szakallurbichcolls PRIVATE Kokkos::kokkos)
target_link_libraries(testikstraubcolls PRIVATE Kokkos::kokkos)

# set specific C++ compiler options for target (optional)
#target_compile_options([target] PRIVATE)

# set compiler properties for target(s)
set_target_properties(golcolls PROPERTIES
  CMAKE_CXX_STANDARD_REQUIRED ON
  CMAKE_CXX_EXTENSIONS ON
  CXX_STANDARD 20)
set_target_properties(berrycolls PROPERTIES
  CMAKE_CXX_STANDARD_REQUIRED ON
  CMAKE_CXX_EXTENSIONS ON
  CXX_STANDARD 20)
set_target_properties(constcoalcolls PROPERTIES
  CMAKE_CXX_STANDARD_REQUIRED ON
  CMAKE_CXX_EXTENSIONS ON
  CXX_STANDARD 20)
set_target_properties(consteffhydrocolls PROPERTIES
  CMAKE_CXX_STANDARD_REQUIRED ON
  CMAKE_CXX_EXTENSIONS ON
  CXX_STANDARD 20)
set_target_properties(long1974colls PROPERTIES
  CMAKE_CXX_STANDARD_REQUIRED ON
  CMAKE_CXX_EXTENSIONS ON
  CXX_STANDARD 20)
set_target_properties(simmelcolls PROPERTIES
  CMAKE_CXX_STANDARD_REQUIRED ON
  CMAKE_CXX_EXTENSIONS ON
  CXX_STANDARD 20)
set_target_properties(lowlistcolls PROPERTIES
  CMAKE_CXX_STANDARD_REQUIRED ON
  CMAKE_CXX_EXTENSIONS ON
  CXX_STANDARD 20)
set_target_properties(straubcolls PROPERTIES
  CMAKE_CXX_STANDARD_REQUIRED ON
  CMAKE_CXX_EXTENSIONS ON
  CXX_STANDARD 20)
set_target_properties(szakallurbichcolls PROPERTIES
  CMAKE_CXX_STANDARD_REQUIRED ON
  CMAKE_CXX_EXTENSIONS ON
  CXX_STANDARD 20)
set_target_properties(testikstraubcolls PROPERTIES
  CMAKE_CXX_STANDARD_REQUIRED ON
  CMAKE_CXX_EXTENSIONS ON
  CXX_STANDARD 20)
