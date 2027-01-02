add_executable(expression_tests tests/main.cpp tests/tensor.cpp tests/condensation.cpp)
target_compile_features(expression_tests PRIVATE cxx_std_20)
# Only the small regression tests still exercise the constexpr evaluator.
# The element generators build graphs at build time, outside constant evaluation.
set(FEM_EXPRESSION_CONSTEXPR_OPTIONS
    $<$<CXX_COMPILER_ID:GNU>:-fconstexpr-ops-limit=4000000000>
    $<$<CXX_COMPILER_ID:GNU>:-fconstexpr-loop-limit=1000000000>
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-fconstexpr-depth=100000>
    $<$<CXX_COMPILER_ID:Clang,AppleClang>:-fconstexpr-steps=4000000000>
    $<$<CXX_COMPILER_ID:MSVC>:/constexpr:steps4000000000>
    $<$<CXX_COMPILER_ID:MSVC>:/constexpr:depth100000>)
target_compile_options(expression_tests PRIVATE ${FEM_EXPRESSION_CONSTEXPR_OPTIONS})

foreach(element IN ITEMS solid shell)
    add_executable(expression_${element}_codegen benchmark/${element}/codegen.cpp)
    target_compile_features(expression_${element}_codegen PRIVATE cxx_std_20)
    if(element STREQUAL "shell")
        target_compile_definitions(expression_${element}_codegen PRIVATE FEM_EXPRESSION_MAX_NODES=8192)
    endif()

    set(generated "${CMAKE_CURRENT_BINARY_DIR}/${element}_generated.cpp")
    add_custom_command(OUTPUT "${generated}"
        COMMAND $<TARGET_FILE:expression_${element}_codegen> "${generated}"
        DEPENDS expression_${element}_codegen
        VERBATIM)
    add_executable(expression_${element} benchmark/${element}/compare.cpp "${generated}")
    target_compile_features(expression_${element} PRIVATE cxx_std_20)
    target_include_directories(expression_${element} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/benchmark/${element}")
    target_link_libraries(expression_${element} PRIVATE Eigen3::Eigen)
    target_compile_definitions(expression_${element} PRIVATE EIGEN_DONT_PARALLELIZE
        $<$<BOOL:${FEMASTER_FAST_EIGEN_COMPILE}>:EIGEN_UNROLLING_LIMIT=50>
        $<$<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>,$<CONFIG:MinSizeRel>>:EIGEN_NO_DEBUG>)
endforeach()

# No expression graph or generated code is required by this opt-in benchmark.
add_executable(kinematic_shell benchmark/shell/compare.cpp
    benchmark/shell/quantity_rotation.cpp
    ../src/math/so3.cpp ../src/math/vec_util.cpp)
target_compile_features(kinematic_shell PRIVATE cxx_std_20)
target_link_libraries(kinematic_shell PRIVATE Eigen3::Eigen)
target_compile_definitions(kinematic_shell PRIVATE
    FEM_KINEMATIC_QUANTITIES_BENCHMARK DOUBLE_PRECISION EIGEN_DONT_PARALLELIZE
    $<$<BOOL:${FEMASTER_FAST_EIGEN_COMPILE}>:EIGEN_UNROLLING_LIMIT=50>
    $<$<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>,$<CONFIG:MinSizeRel>>:EIGEN_NO_DEBUG>)
