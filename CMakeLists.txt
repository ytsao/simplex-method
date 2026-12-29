cmake_minimum_required(VERSION 3.24)
cmake_policy(SET CMP0135 NEW)

project(simplex
  HOMEPAGE_URL "https://github.com/ytsao/simplex-method.git"
  LANGUAGES CXX
)

find_package(Eigen3 3.3 REQUIRED NO_MODULE)
# Optional: lets the MPS/LP reader open compressed files (*.mps.gz, *.lp.gz) directly.
find_package(ZLIB)

# Header-only solver and file readers.
add_library(sop INTERFACE)
target_include_directories(sop INTERFACE include)
target_link_libraries(sop INTERFACE Eigen3::Eigen)
target_compile_features(sop INTERFACE cxx_std_17)
if(ZLIB_FOUND)
  target_link_libraries(sop INTERFACE ZLIB::ZLIB)
  target_compile_definitions(sop INTERFACE SOP_HAVE_ZLIB)
endif()

add_executable(simplex main.cpp)
target_link_libraries(simplex PRIVATE sop)

enable_testing()
add_executable(test_parser tests/test_parser.cpp)
target_link_libraries(test_parser PRIVATE sop)
target_compile_definitions(test_parser PRIVATE SOP_EXAMPLES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/examples")
add_test(NAME parser COMMAND test_parser)

add_executable(test_simplex tests/test_simplex.cpp)
target_link_libraries(test_simplex PRIVATE sop)
add_test(NAME simplex COMMAND test_simplex)

add_executable(test_model tests/test_model.cpp)
target_link_libraries(test_model PRIVATE sop)
add_test(NAME model COMMAND test_model)

add_executable(test_network tests/test_network.cpp)
target_link_libraries(test_network PRIVATE sop)
add_test(NAME network COMMAND test_network)

add_executable(test_barrier tests/test_barrier.cpp)
target_link_libraries(test_barrier PRIVATE sop)
add_test(NAME barrier COMMAND test_barrier)
