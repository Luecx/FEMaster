cmake_minimum_required(VERSION 3.24)
project(SpectraShiftSelection LANGUAGES CXX)

include(FetchContent)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Same dependency versions as FEMaster, without building any FEMaster code.
FetchContent_Declare(eigen
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG 5.0.1
    GIT_SHALLOW TRUE
    SOURCE_SUBDIR _no_cmake)
FetchContent_Declare(spectra
    GIT_REPOSITORY https://github.com/yixuan/spectra.git
    GIT_TAG v1.2.0
    GIT_SHALLOW TRUE
    SOURCE_SUBDIR _no_cmake)
FetchContent_MakeAvailable(eigen spectra)

add_executable(spectra_shift_selection main.cpp)
target_include_directories(spectra_shift_selection SYSTEM PRIVATE
    "${eigen_SOURCE_DIR}"
    "${spectra_SOURCE_DIR}/include")

enable_testing()
add_test(NAME spectra_shift_selection COMMAND spectra_shift_selection)

add_executable(spectra_shift_benchmark benchmark.cpp)
target_include_directories(spectra_shift_benchmark SYSTEM PRIVATE
    "${eigen_SOURCE_DIR}"
    "${spectra_SOURCE_DIR}/include")
