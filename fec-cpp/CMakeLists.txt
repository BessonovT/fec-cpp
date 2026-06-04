cmake_minimum_required(VERSION 3.14)
project(fec-cpp CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(MSVC)
    add_compile_options(/W4)
else()
    add_compile_options(-Wall -Wextra)
endif()

include_directories(include)

add_executable(test_all tests/test_all.cpp)
target_include_directories(test_all PRIVATE include)

add_executable(ldpc_ber examples/ldpc_ber.cpp)
target_include_directories(ldpc_ber PRIVATE include)

add_executable(turbo_ber examples/turbo_ber.cpp)
target_include_directories(turbo_ber PRIVATE include)

add_executable(hamming_ber examples/hamming_ber.cpp)
target_include_directories(hamming_ber PRIVATE include)

add_executable(viterbi_ber examples/viterbi_ber.cpp)
target_include_directories(viterbi_ber PRIVATE include)

add_executable(rs_ber examples/rs_ber.cpp)
target_include_directories(rs_ber PRIVATE include)

add_executable(polar_ber examples/polar_ber.cpp)
target_include_directories(polar_ber PRIVATE include)

# Register the test suite with CTest.
enable_testing()
add_test(NAME test_all COMMAND test_all)
# test_all returns non-zero if any check fails, which CTest treats as failure.