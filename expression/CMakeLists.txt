add_executable(expression_tests tests/main.cpp tests/tensor.cpp tests/condensation.cpp)
target_compile_features(expression_tests PRIVATE cxx_std_20)

# Graphs are built and analysed in constant evaluation (compile()). Large
# elements need larger constexpr limits than the compiler defaults.
set(FEM_EXPRESSION_CONSTEXPR_OPTIONS
    $<$<CXX_COMPILER_ID:GNU>:-fconstexpr-ops-limit=4000000000>
    $<$<CXX_COMPILER_ID:GNU>:-fconstexpr-loop-limit=1000000000>
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-fconstexpr-depth=100000>
    $<$<CXX_COMPILER_ID:Clang,AppleClang>:-fconstexpr-steps=4000000000>
    $<$<CXX_COMPILER_ID:MSVC>:/constexpr:steps4000000000>
    $<$<CXX_COMPILER_ID:MSVC>:/constexpr:depth100000>)
target_compile_options(expression_tests PRIVATE ${FEM_EXPRESSION_CONSTEXPR_OPTIONS})

# Kernels of each element. The shell graphs are large; one translation unit
# per graph lets them compile in parallel
set(expression_solid_kernels benchmark/solid/kernels.cpp)
set(expression_shell_kernels
    benchmark/shell/kernels_reference.cpp
    benchmark/shell/kernels_element.cpp
    benchmark/shell/kernels_eas_local.cpp
    benchmark/shell/kernels_eas_element.cpp)

foreach(element IN ITEMS solid shell)
    add_executable(expression_${element} benchmark/${element}/compare.cpp ${expression_${element}_kernels})
    target_compile_features(expression_${element} PRIVATE cxx_std_20)
    target_compile_options(expression_${element} PRIVATE ${FEM_EXPRESSION_CONSTEXPR_OPTIONS})
    target_include_directories(expression_${element} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/benchmark/${element}")
    target_link_libraries(expression_${element} PRIVATE Eigen3::Eigen)
    target_compile_definitions(expression_${element} PRIVATE EIGEN_DONT_PARALLELIZE
        $<$<BOOL:${FEMASTER_FAST_EIGEN_COMPILE}>:EIGEN_UNROLLING_LIMIT=50>
        $<$<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>,$<CONFIG:MinSizeRel>>:EIGEN_NO_DEBUG>)
endforeach()
target_compile_definitions(expression_shell PRIVATE FEM_EXPRESSION_MAX_NODES=8192)
