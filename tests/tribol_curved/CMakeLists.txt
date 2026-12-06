cmake_minimum_required(VERSION 3.24)
project(TribolCurvedContactCheck LANGUAGES C CXX)

find_package(MPI REQUIRED COMPONENTS C CXX)
find_package(tribol CONFIG REQUIRED)
add_executable(check_tribol_curved check_tribol_curved.cpp)
target_compile_features(check_tribol_curved PRIVATE cxx_std_20)
target_link_libraries(check_tribol_curved PRIVATE tribol MPI::MPI_CXX)
