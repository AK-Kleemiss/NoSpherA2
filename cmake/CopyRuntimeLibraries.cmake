include_guard(GLOBAL)

function(nosphera2_copy_runtime_libraries target)
    if(NOT TARGET "${target}")
        message(FATAL_ERROR
            "nosphera2_copy_runtime_libraries(): "
            "target '${target}' does not exist"
        )
    endif()

    # Android: OpenMP and OpenBLAS are linked statically; there is nothing to copy
    if(ANDROID)
        return()
    endif()

    if(NOT DEFINED MICROMAMBA_ENV_PREFIX)
        message(FATAL_ERROR
            "MICROMAMBA_ENV_PREFIX is not defined"
        )
    endif()

    # Select the OpenMP runtime provided by the Micromamba environment.
    if(WIN32 AND NOSPHERA2_OPENBLAS)
        # ARM64: vcomp is OpenMP and comes with the VC redistributable; the DLL to ship is OpenBLAS
        set(_openmp_source
            "${NOSPHERA2_OPENBLAS_DLL}"
        )
    elseif(WIN32)
        # bite links this libiomp5md too (its BITE_OPENMP_RUNTIME_DLL property)
        set(_openmp_source
            "${MICROMAMBA_ENV_PREFIX}/Library/bin/libiomp5md.dll"
        )
    elseif(UNIX AND NOSPHERA2_OPENBLAS)
        # aarch64: ship OpenBLAS and the gfortran runtime its LAPACK needs (clang's libomp below)
        set(_openmp_source
            "${MICROMAMBA_ENV_PREFIX}/lib/libopenblas.so.0"
        )
        set(_extra_runtime_source
            "${MICROMAMBA_ENV_PREFIX}/lib/libgfortran.so.5"
        )
        set(_runtime_rpath
            "$ORIGIN"
        )
    elseif(APPLE)
        set(_openmp_source
            "${MICROMAMBA_ENV_PREFIX}/lib/libomp.dylib"
        )
        set(_runtime_rpath
            "@loader_path"
        )
    elseif(UNIX)
        set(_openmp_source
            "${MICROMAMBA_ENV_PREFIX}/lib/libiomp5.so"
        )
        set(_runtime_rpath
            "$ORIGIN"
        )
    else()
        message(FATAL_ERROR
            "Unsupported platform: ${CMAKE_SYSTEM_NAME}"
        )
    endif()

    # ArmPL is linked statically and OpenMP is the compiler's (libomp below, vcomp): no runtime of its own
    if(NOSPHERA2_ARMPL)
        unset(_openmp_real_source)
        unset(_extra_runtime_source)
        if(NOSPHERA2_ARMPL_DLL)
            # Windows Debug links the ArmPL DLL instead (see CMakeLists.txt)
            set(_extra_runtime_source "${NOSPHERA2_ARMPL_DLL}")
        endif()
    elseif(NOT EXISTS "${_openmp_source}")
        message(FATAL_ERROR
            "OpenMP runtime does not exist: ${_openmp_source}"
        )
    else()
        # The source may be a symlink. Copy the actual file while retaining the
        # public runtime filename, such as libiomp5.so.
        get_filename_component(
            _openmp_destination_name
            "${_openmp_source}"
            NAME
        )

        file(
            REAL_PATH
            "${_openmp_source}"
            _openmp_real_source
        )
    endif()

    # Windows searches the executable directory automatically.
    if(DEFINED _runtime_rpath)
        set_target_properties(
            "${target}"
            PROPERTIES
                BUILD_WITH_INSTALL_RPATH TRUE
                INSTALL_RPATH "${_runtime_rpath}"
                INSTALL_RPATH_USE_LINK_PATH FALSE
        )
    endif()

    # OpenMP: copy the real file under its public runtime name.
    if(DEFINED _openmp_real_source)
        add_custom_command(
            TARGET "${target}"
            POST_BUILD
            COMMAND
                "${CMAKE_COMMAND}" -E copy_if_different
                "${_openmp_real_source}"
                "$<TARGET_FILE_DIR:${target}>/${_openmp_destination_name}"
            COMMENT
                "Copying the OpenMP runtime for ${target}"
            VERBATIM
        )
    endif()

    # clang's -fopenmp links LLVM's libomp where gcc's linked the system libgomp, and no distribution
    # installs libomp by default: it travels with the binary
    if(UNIX AND NOT APPLE AND NOSPHERA2_OPENBLAS AND CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
        set(_libomp "${MICROMAMBA_ENV_PREFIX}/lib/libomp.so")
        if(NOT EXISTS "${_libomp}")
            execute_process(COMMAND "${CMAKE_CXX_COMPILER}" -print-file-name=libomp.so.5
                OUTPUT_VARIABLE _libomp OUTPUT_STRIP_TRAILING_WHITESPACE)
        endif()
        if(NOT IS_ABSOLUTE "${_libomp}")
            message(FATAL_ERROR "libomp not found in ${MICROMAMBA_ENV_PREFIX}/lib; rerun cmake -P scripts/BootstrapMicromamba.cmake")
        endif()
        list(APPEND _extra_runtime_source "${_libomp}")
    endif()

    foreach(_extra IN LISTS _extra_runtime_source)
        get_filename_component(_extra_destination_name "${_extra}" NAME)
        file(REAL_PATH "${_extra}" _extra_real_source)
        add_custom_command(
            TARGET "${target}"
            POST_BUILD
            COMMAND
                "${CMAKE_COMMAND}" -E copy_if_different
                "${_extra_real_source}"
                "$<TARGET_FILE_DIR:${target}>/${_extra_destination_name}"
            VERBATIM
        )
    endforeach()

    # No CUDA or ROCm runtime is copied. cuBLAS was the only one that ever needed to be, and
    # shipping it cost half a gigabyte for two GEMM calls; gemm_gpu.cuh replaced it.
endfunction()