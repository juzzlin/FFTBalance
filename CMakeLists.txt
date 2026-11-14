cmake_minimum_required(VERSION 3.20)
project(FFTBalance LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(BUILD_TESTS "Build unit tests" ON)

# Use pkg-config to find libsndfile and fftw3
find_package(PkgConfig REQUIRED)
pkg_check_modules(SNDFILE REQUIRED sndfile)
pkg_check_modules(FFTW3 REQUIRED fftw3)

# Core library shared by the application and the unit tests
set(LIBRARY_NAME fft_balance_lib)
add_library(${LIBRARY_NAME} STATIC application.cpp fft_balance.cpp)
target_include_directories(${LIBRARY_NAME} PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${SNDFILE_INCLUDE_DIRS}
    ${FFTW3_INCLUDE_DIRS}
)
target_link_directories(${LIBRARY_NAME} PUBLIC
    ${SNDFILE_LIBRARY_DIRS}
    ${FFTW3_LIBRARY_DIRS}
)
target_link_libraries(${LIBRARY_NAME} PUBLIC
    ${SNDFILE_LIBRARIES}
    ${FFTW3_LIBRARIES}
)
target_compile_options(${LIBRARY_NAME} PRIVATE -Wall -Wextra -O2)

set(BINARY_NAME fft_balance)
add_executable(${BINARY_NAME} main.cpp)
target_link_libraries(${BINARY_NAME} PRIVATE ${LIBRARY_NAME})
target_compile_options(${BINARY_NAME} PRIVATE -Wall -Wextra -O2)

install(TARGETS ${BINARY_NAME}
    DESTINATION bin
)

if(BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
