#One static library per subsystem folder, plus one for the driver files at the top. Folders
#include each other's headers in both directions, so the libraries reference each other in
#cycles; the NoSpherA2Core aggregate at the end links them as one group.
set(NOSPHERA2_CORE_FOLDERS base wfn integration tsc xcw salted nbo analysis properties gpu)
#Every folder is on the include path, so an include names the file alone, as in the flat folder.
set(NOSPHERA2_CORE_INCLUDE_DIRS "${CMAKE_CURRENT_SOURCE_DIR}")
foreach(_dir ${NOSPHERA2_CORE_FOLDERS})
    list(APPEND NOSPHERA2_CORE_INCLUDE_DIRS "${CMAKE_CURRENT_SOURCE_DIR}/${_dir}")
endforeach()
file(GLOB NOSPHERA2_CORE_SOURCES_driver CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp" "${CMAKE_CURRENT_SOURCE_DIR}/*.h")
foreach(_dir ${NOSPHERA2_CORE_FOLDERS})
    file(GLOB_RECURSE NOSPHERA2_CORE_SOURCES_${_dir} CONFIGURE_DEPENDS
        "${CMAKE_CURRENT_SOURCE_DIR}/${_dir}/*.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/${_dir}/*.h"
        "${CMAKE_CURRENT_SOURCE_DIR}/${_dir}/*.hpp")
endforeach()

#The two GPU host files are for particular builds only. The shim stands in for the HIP
#runtime wherever HIP kernels are compiled in; the dispatcher exists only when both backends
#are, since it defines the global entry points that a single backend's objects define
#themselves.
if(NOT NOSPHERA2_USE_HIP)
    list(FILTER NOSPHERA2_CORE_SOURCES_gpu EXCLUDE REGEX "[/\\\\]hip_runtime_shim\\.cpp$")
endif()
if(NOT (NOSPHERA2_USE_CUDA AND NOSPHERA2_USE_HIP))
    list(FILTER NOSPHERA2_CORE_SOURCES_gpu EXCLUDE REGEX "[/\\\\]gpu_dispatch\\.cpp$")
endif()

#One source, two languages: nvcc takes it as CUDA, hipcc as HIP. On an MSVC host the HIP
#route compiles them by hand further down (NOSPHERA2_HIP_CLANG, see the top-level HIP block),
#so they are kept out of the target's own sources there.
#
#A fat build (both backends) has to compile each of them twice within one target, and a
#source file has one LANGUAGE. So the HIP compile of a fat build goes through a one-line
#.hip file in the build tree that includes the .cu: the extension makes it HIP to CMake, the
#include makes it the same text, and the depfile keeps a kernel edit rebuilding both halves.
set(NOSPHERA2_CORE_GPU_SOURCES
    "${CMAKE_CURRENT_SOURCE_DIR}/gpu/sf_gpu.cu"
    "${CMAKE_CURRENT_SOURCE_DIR}/gpu/itensor_gpu.cu"
    "${CMAKE_CURRENT_SOURCE_DIR}/gpu/xcw_grid_gpu.cu"
    "${CMAKE_CURRENT_SOURCE_DIR}/gpu/salted_gpu.cu"
    "${CMAKE_CURRENT_SOURCE_DIR}/gpu/grid_gpu.cu"
    "${CMAKE_CURRENT_SOURCE_DIR}/gpu/blas_gpu.cu"
    "${CMAKE_CURRENT_SOURCE_DIR}/gpu/aux_density_gpu.cu"
    "${CMAKE_CURRENT_SOURCE_DIR}/gpu/spherical_density_gpu.cu"
    "${CMAKE_CURRENT_SOURCE_DIR}/gpu/esp_gpu.cu"
    "${CMAKE_CURRENT_SOURCE_DIR}/gpu/basin_field_gpu.cu")
if(NOSPHERA2_USE_CUDA)
    list(APPEND NOSPHERA2_CORE_SOURCES_gpu ${NOSPHERA2_CORE_GPU_SOURCES})
endif()
if(NOSPHERA2_USE_HIP AND NOT NOSPHERA2_HIP_CLANG)
    if(NOSPHERA2_USE_CUDA)
        foreach(_src ${NOSPHERA2_CORE_GPU_SOURCES})
            get_filename_component(_name "${_src}" NAME_WE)
            set(_hip "${CMAKE_CURRENT_BINARY_DIR}/hip/${_name}.hip")
            file(CONFIGURE OUTPUT "${_hip}" CONTENT "#include \"${_src}\"\n" @ONLY)
            list(APPEND NOSPHERA2_CORE_SOURCES_gpu "${_hip}")
        endforeach()
    else()
        list(APPEND NOSPHERA2_CORE_SOURCES_gpu ${NOSPHERA2_CORE_GPU_SOURCES})
        set_source_files_properties(${NOSPHERA2_CORE_GPU_SOURCES} PROPERTIES LANGUAGE HIP)
    endif()
endif()

#Basis Set Generator:
set(
    NOSPHERA2_BASIS_SET_DIRECTORY
    "${PROJECT_SOURCE_DIR}/BasisSetGenerator/basis_sets"
)

set(
    NOSPHERA2_GENERATED_BASIS_SOURCE
    "${PROJECT_SOURCE_DIR}/Src/basis_data.cpp"
)

# The generated source depends on the CSVs it is generated FROM, not only on the
# converter that reads them.
#
# Without this the rule only ever fired when BasisSetConverter itself was rebuilt,
# so adding or editing a basis set left a stale basis_data.cpp in place - and it
# is .gitignore'd, so nothing in the repository showed a difference either. That
# is how this checkout ended up with 98 basis sets against 117 CSVs: STO-3G was
# missing, and every XCW test failed with "Basis set sto-3g not defined" until the
# file was deleted by hand.
#
# CONFIGURE_DEPENDS re-globs at build time, so a NEW csv triggers a reconfigure;
# naming the files in DEPENDS below covers an EDITED one. Both are needed - the
# glob alone would not notice a change to a file already in the list.
file(
    GLOB NOSPHERA2_BASIS_SET_FILES
    CONFIGURE_DEPENDS
    "${NOSPHERA2_BASIS_SET_DIRECTORY}/*.csv"
)

if(NOT NOSPHERA2_BASIS_SET_FILES)
    # Not fatal: the converter target would already be missing if the submodule
    # were absent. But silence here means a stale basis_data.cpp again, so say so.
    message(WARNING
        "No .csv basis sets found in ${NOSPHERA2_BASIS_SET_DIRECTORY} - "
        "basis_data.cpp will not regenerate when basis sets change. "
        "Is the BasisSetGenerator submodule checked out?"
    )
endif()

#A cross build (Windows ARM64 from x64) cannot run the converter it builds; it takes one built for the host.
if(CMAKE_CROSSCOMPILING)
    set(NOSPHERA2_HOST_BASIS_CONVERTER "" CACHE FILEPATH "BasisSetConverter built for the build host")
    if(NOT EXISTS "${NOSPHERA2_HOST_BASIS_CONVERTER}")
        message(FATAL_ERROR "Cross build needs a host BasisSetConverter at '${NOSPHERA2_HOST_BASIS_CONVERTER}': "
            "cmake --preset release-windows && cmake --build --preset release-windows --target BasisSetConverter")
    endif()
    set(_basis_converter "${NOSPHERA2_HOST_BASIS_CONVERTER}")
    set(_basis_converter_dep "${NOSPHERA2_HOST_BASIS_CONVERTER}")
else()
    set(_basis_converter "$<TARGET_FILE:BasisSetConverter>")
    set(_basis_converter_dep BasisSetConverter)
endif()

add_custom_command(
    OUTPUT
        "${NOSPHERA2_GENERATED_BASIS_SOURCE}"

    COMMAND
        "${_basis_converter}"
        "${NOSPHERA2_BASIS_SET_DIRECTORY}"
        "${PROJECT_SOURCE_DIR}/Src"

    DEPENDS
        "${_basis_converter_dep}"
        ${NOSPHERA2_BASIS_SET_FILES}

    WORKING_DIRECTORY
        "${PROJECT_SOURCE_DIR}/BasisSetGenerator"

    COMMENT
        "Generating basis_data.cpp"

    VERBATIM
)

#Generator end....

#The commit goes into the build-date line (banner.cpp); read at every build, not at configure,
#so a tree built again after a commit or checkout cannot carry the old hash.
find_package(Git QUIET)
set(NOSPHERA2_GIT_COMMIT_HEADER "${CMAKE_CURRENT_BINARY_DIR}/generated/git_commit.h")
add_custom_target(
    NoSpherA2GitCommit
    COMMAND "${CMAKE_COMMAND}" "-DGIT_EXECUTABLE=${GIT_EXECUTABLE}" "-DSRC=${PROJECT_SOURCE_DIR}"
            "-DOUT=${NOSPHERA2_GIT_COMMIT_HEADER}" -P "${PROJECT_SOURCE_DIR}/cmake/GitCommit.cmake"
    BYPRODUCTS "${NOSPHERA2_GIT_COMMIT_HEADER}"
    VERBATIM
)

#What the app, the DLL and the tests need as much as the core does: language level, include
#path and the libraries the core calls into.
add_library(NoSpherA2CoreUsage INTERFACE)
target_compile_features(
    NoSpherA2CoreUsage
    INTERFACE
        cxx_std_20
)
list(TRANSFORM NOSPHERA2_CORE_INCLUDE_DIRS PREPEND "$<BUILD_INTERFACE:" OUTPUT_VARIABLE _core_include_dirs)
list(TRANSFORM _core_include_dirs APPEND ">")
target_include_directories(
    NoSpherA2CoreUsage
    INTERFACE
        ${_core_include_dirs}
        "$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Src>"
)
target_compile_definitions(
    NoSpherA2CoreUsage
    # occ is built without OpenMP and parallelises with TBB; its header templates
    # instantiated in these OpenMP-compiled units would otherwise run Eigen's
    # OpenMP gemm inside every TBB worker. Here so the app and the tests match.
    INTERFACE
        EIGEN_DONT_PARALLELIZE
)

#What only the core's own sources are compiled with. Each folder library links it PRIVATE,
#so the definitions stay inside the core and only its link dependencies reach the binaries.
add_library(NoSpherA2CoreBuild INTERFACE)
target_compile_definitions(NoSpherA2CoreBuild INTERFACE NOSPHERA2_BASIS_DATA_SEPARATE)
target_include_directories(NoSpherA2CoreBuild INTERFACE "${CMAKE_CURRENT_BINARY_DIR}/generated")

#basis_data.cpp is generated into Src and compiled with the wavefunction code that reads it.
list(APPEND NOSPHERA2_CORE_SOURCES_wfn "${NOSPHERA2_GENERATED_BASIS_SOURCE}")
foreach(_lib driver ${NOSPHERA2_CORE_FOLDERS})
    add_library(NoSpherA2Core_${_lib} STATIC ${NOSPHERA2_CORE_SOURCES_${_lib}})
    nosphera2_enable_optimizations(NoSpherA2Core_${_lib})
    target_link_libraries(NoSpherA2Core_${_lib} PUBLIC NoSpherA2CoreUsage PRIVATE NoSpherA2CoreBuild)
endforeach()
#IPO gives the HIP sources -flto=thin too; ROCm's clang writes bitcode of its own LLVM, which the lld 19 linking the library need not read
if(NOSPHERA2_USE_HIP AND NOT NOSPHERA2_HIP_CLANG)
    set_property(TARGET NoSpherA2Core_gpu PROPERTY INTERPROCEDURAL_OPTIMIZATION_RELEASE FALSE)
endif()
add_dependencies(NoSpherA2Core_driver NoSpherA2GitCommit)

#One precompiled header, built once and reused; the GPU library builds its own, as its
#CUDA, HIP and Objective-C++ sources have no counterpart in the base library.
target_precompile_headers(
    NoSpherA2Core_base
    PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}/pch.h"
)
target_precompile_headers(
    NoSpherA2Core_gpu
    PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}/pch.h"
)
foreach(_lib driver wfn integration tsc xcw salted nbo analysis properties)
    target_precompile_headers(NoSpherA2Core_${_lib} REUSE_FROM NoSpherA2Core_base)
endforeach()

if(MSVC)
    set_source_files_properties("${CMAKE_CURRENT_SOURCE_DIR}/xcw/structure_factors.cpp" PROPERTIES COMPILE_OPTIONS "/bigobj")
endif()

#Host code sees NOSPHERA2_USE_GPU and nothing else; which backend a kernel object is built
#for is told to that compile alone, by language, so that a fat build can hand the CUDA
#compiles one namespace and the HIP compiles the other (gpu_api.h).
if(NOSPHERA2_USE_CUDA OR NOSPHERA2_USE_HIP)
    target_compile_definitions(NoSpherA2CoreBuild INTERFACE NOSPHERA2_USE_GPU)
endif()
if(NOSPHERA2_USE_CUDA AND NOSPHERA2_USE_HIP)
    target_compile_definitions(NoSpherA2CoreBuild INTERFACE
        $<$<COMPILE_LANGUAGE:CUDA>:NOSPHERA2_GPU_BACKEND_NS=nosphera2_cuda>
        $<$<COMPILE_LANGUAGE:HIP>:NOSPHERA2_GPU_BACKEND_NS=nosphera2_hip>)
    message(STATUS "Fat GPU build: CUDA and HIP kernels in one binary")
endif()

if(NOSPHERA2_USE_CUDA)
    target_compile_definitions(NoSpherA2CoreBuild INTERFACE $<$<COMPILE_LANGUAGE:CUDA>:NOSPHERA2_USE_CUDA>)
    set_target_properties(NoSpherA2Core_gpu PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
    #The library's nvcc -dlink -dlto pulls no LTO members out of this archive, so on Linux its
    #device link came out empty and libNoSpherA2.so missed __cudaRegisterLinkedBinary_*.
    #The archive resolves its own device code; the Windows build links fine without it.
    if(NOT MSVC)
        set_target_properties(NoSpherA2Core_gpu PROPERTIES CUDA_RESOLVE_DEVICE_SYMBOLS ON)
    endif()
    #No cuBLAS to link, delay-load or ship: the GEMMs are ours. cudart is static. cuBLAS can
    #still be opened by name at run time under -gpu_cublas, which needs no more from the
    #build than the major version to look for.
    target_compile_definitions(NoSpherA2CoreBuild INTERFACE
        NOSPHERA2_CUDART_MAJOR=${CUDAToolkit_VERSION_MAJOR})
    if(NOSPHERA2_CUTLASS_INCLUDE)
        target_include_directories(NoSpherA2CoreBuild SYSTEM INTERFACE
            $<$<COMPILE_LANGUAGE:CUDA>:${NOSPHERA2_CUTLASS_INCLUDE}>)
        target_compile_definitions(NoSpherA2CoreBuild INTERFACE $<$<COMPILE_LANGUAGE:CUDA>:NOSPHERA2_HAVE_CUTLASS>)
        #CUTLASS pulls in cuda/std, which refuses to compile under MSVC's traditional
        #preprocessor, and calls constexpr host functions from host-device ones.
        target_compile_options(NoSpherA2CoreBuild INTERFACE
            $<$<COMPILE_LANGUAGE:CUDA>:--expt-relaxed-constexpr>
            $<$<COMPILE_LANGUAGE:CUDA>:-diag-suppress=20013,20015>)
        if(MSVC)
            target_compile_options(NoSpherA2CoreBuild INTERFACE
                $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=/Zc:preprocessor>)
        endif()
    endif()
endif()

if(NOSPHERA2_USE_HIP)
    find_package(hip REQUIRED)
    target_compile_definitions(NoSpherA2CoreBuild INTERFACE $<$<COMPILE_LANGUAGE:HIP>:NOSPHERA2_USE_HIP>)
    #The runtime shim is ordinary C++ that needs the HIP headers for the prototypes it
    #defines - the headers only, not hip::host, whose link interface is the runtime library
    #this file exists to avoid.
    set_source_files_properties("${CMAKE_CURRENT_SOURCE_DIR}/gpu/hip_runtime_shim.cpp" PROPERTIES
        INCLUDE_DIRECTORIES "${hip_INCLUDE_DIR}"
        COMPILE_DEFINITIONS "__HIP_PLATFORM_AMD__=1")
    if(NOT WIN32)
        target_link_libraries(NoSpherA2CoreBuild INTERFACE ${CMAKE_DL_LIBS})
    endif()
    if(NOSPHERA2_HIP_CLANG)
        #MSVC host: each .cu becomes an object through ROCm's clang, with the same runtime
        #library as the rest of the build (-fms-runtime-lib=static is clang's /MT), and the object
        #joins the archive like one cl.exe produced. The depfile keeps a header edit
        #rebuilding the kernels under Ninja; the launcher is sccache when the CI sets it.
        #MSVC 14.52 <cmath> makes isgreater & co. constexpr under clang; implicit host+device
        #constexpr then clashes with the HIP device overloads.
        set(_hip_arch_flags "")
        foreach(_arch ${CMAKE_HIP_ARCHITECTURES})
            list(APPEND _hip_arch_flags "--offload-arch=${_arch}")
        endforeach()
        set(_hip_ns_flags "")
        set(_hip_inc_flags "")
        foreach(_dir ${NOSPHERA2_CORE_INCLUDE_DIRS})
            list(APPEND _hip_inc_flags -I "${_dir}")
        endforeach()
        if(NOSPHERA2_USE_CUDA)
            set(_hip_ns_flags "-DNOSPHERA2_GPU_BACKEND_NS=nosphera2_hip")
        endif()
        foreach(_src ${NOSPHERA2_CORE_GPU_SOURCES})
            get_filename_component(_name "${_src}" NAME_WE)
            set(_obj "${CMAKE_CURRENT_BINARY_DIR}/hip/${_name}.obj")
            add_custom_command(
                OUTPUT "${_obj}"
                COMMAND ${CMAKE_HIP_COMPILER_LAUNCHER} "${NOSPHERA2_HIP_CLANG}"
                    -x hip ${_hip_arch_flags} -std=c++17 -Xclang -fno-cuda-host-device-constexpr
                    "$<IF:$<CONFIG:Debug>,-O0,-O3>" "$<$<CONFIG:Debug>:-g>"
                    "-fms-runtime-lib=$<IF:$<CONFIG:Debug>,static_dbg,static>"
                    -DNOSPHERA2_USE_GPU -DNOSPHERA2_USE_HIP -D__HIP_PLATFORM_AMD__=1 ${_hip_ns_flags}
                    ${_hip_inc_flags} -I "${PROJECT_SOURCE_DIR}/Src"
                    -isystem "${hip_INCLUDE_DIR}"
                    -MD -MF "${_obj}.d" -c "${_src}" -o "${_obj}"
                DEPFILE "${_obj}.d"
                DEPENDS "${_src}"
                COMMENT "hip ${_name}.cu"
                VERBATIM COMMAND_EXPAND_LISTS)
            target_sources(NoSpherA2Core_gpu PRIVATE "${_obj}")
        endforeach()
        #No hip::host: its link interface is amdhip64.lib, and the point of the shim is that
        #nothing imports that DLL.
    endif()
    #On the CMake HIP language route the compiler finds the HIP headers next to itself and
    #defines the platform macro; hip::device would hand -x hip to every C++ source (which a
    #gcc host answers with "language hip not recognized") and hip::host would link the
    #runtime, so neither is used. CMAKE_HIP_RUNTIME_LIBRARY NONE in the top-level file keeps
    #the language itself from linking it.
endif()

if(APPLE)
    find_library(
        NOSPHERA2_ACCELERATE_FRAMEWORK
        Accelerate
        REQUIRED
    )
    #Apple silicon runs the XCW I tensor on the GPU through Metal Performance Shaders. The
    #kernels are compiled at run time, so only the frameworks are needed here; an Intel Mac
    #has no unified memory and keeps the CPU path.
    if(NOSPHERA2_USE_METAL)
        enable_language(OBJCXX)
        target_sources(NoSpherA2Core_gpu PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/gpu/itensor_metal.mm")
        set_source_files_properties("${CMAKE_CURRENT_SOURCE_DIR}/gpu/itensor_metal.mm"
            PROPERTIES COMPILE_OPTIONS "-fobjc-arc" SKIP_PRECOMPILE_HEADERS ON)
        target_compile_definitions(NoSpherA2CoreBuild INTERFACE NOSPHERA2_USE_METAL)
        target_link_libraries(NoSpherA2CoreBuild INTERFACE "-framework Metal" "-framework MetalPerformanceShaders" "-framework Foundation")
    endif()
    target_link_libraries(NoSpherA2CoreBuild INTERFACE ${NOSPHERA2_ACCELERATE_FRAMEWORK})
    target_link_libraries(NoSpherA2CoreUsage INTERFACE OpenMP::OpenMP_CXX)
    target_compile_definitions(
        NoSpherA2CoreBuild
        INTERFACE
            ACCELERATE_NEW_LAPACK
    )
    #macOS ucontext.h refuses to compile without _XOPEN_SOURCE, and only with it does ucontext_t carry
    #the storage getcontext writes the registers into. It has to be set before the first system
    #header, and the PCH (stdlib.h -> sys/signal.h) would define ucontext_t without that storage first.
    set_source_files_properties("${CMAKE_CURRENT_SOURCE_DIR}/base/fiber_loop.cpp"
        PROPERTIES SKIP_PRECOMPILE_HEADERS ON COMPILE_DEFINITIONS "_XOPEN_SOURCE=700;_DARWIN_C_SOURCE")
elseif(NOSPHERA2_OPENBLAS)
    target_link_libraries(NoSpherA2CoreUsage INTERFACE nosphera2_openblas)
else()
    target_link_libraries(
        NoSpherA2CoreUsage
        INTERFACE
            MKL::MKL
    )
endif()

target_link_libraries(
    NoSpherA2CoreUsage
    INTERFACE
        libcint::libcint
        occ_main
        featomic::static
)

#What the app, the DLL and the tests link. GNU ld reads each archive once, in order, so the
#cycles between the folder libraries need a group it rescans; link.exe and Apple's ld go back
#over all archives by themselves.
set(NOSPHERA2_CORE_LIBS)
foreach(_lib driver properties analysis nbo salted xcw tsc integration wfn base gpu)
    list(APPEND NOSPHERA2_CORE_LIBS NoSpherA2Core_${_lib})
endforeach()
add_library(NoSpherA2Core INTERFACE)
if(CMAKE_LINK_GROUP_USING_RESCAN_SUPPORTED)
    string(JOIN "," _core_group ${NOSPHERA2_CORE_LIBS})
    target_link_libraries(NoSpherA2Core INTERFACE NoSpherA2CoreUsage "$<LINK_GROUP:RESCAN,${_core_group}>")
else()
    target_link_libraries(NoSpherA2Core INTERFACE NoSpherA2CoreUsage ${NOSPHERA2_CORE_LIBS})
endif()

add_library(
    NoSpherA2::Core
    ALIAS
    NoSpherA2Core
)
