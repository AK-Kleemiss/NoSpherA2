include_guard(GLOBAL)

# ---------------------------------------------------------------------------
# setup_micromamba_environment()
#
# Creates a shared micromamba environment, normally under:
#
#   <project>/.mambaenv/
#
# Usage:
#
#   setup_micromamba_environment(
#       ENVIRONMENT_FILE "${CMAKE_SOURCE_DIR}/environment.yaml"
#   )
#
# Optional arguments:
#
#   PREFIX             Environment installation directory
#   ROOT_PREFIX        Micromamba package cache/root directory
#   DOWNLOAD_DIRECTORY Micromamba executable directory
#   MICROMAMBA_VERSION Version such as "2.3.0"; defaults to "latest"
#   FORCE_UPDATE       Always run micromamba install
#   MAMBA_PLATFORM     Platform to build the env for
#   EXPORT_PREFIX_VARIABLE Used in MacOS builds featuring different architectures
#
# Exported cache variables:
#
#   MICROMAMBA_EXECUTABLE
#   MICROMAMBA_ROOT_PREFIX
#   MICROMAMBA_ENV_PREFIX
#
# This module intentionally does not modify PATH, CMAKE_PREFIX_PATH,
# Python3_EXECUTABLE, CARGO_EXE, RUSTC, or other build settings. These should
# be supplied through CMakePresets.json.
# ---------------------------------------------------------------------------

function(setup_micromamba_environment)
    set(options
        FORCE_UPDATE
    )

    set(one_value_arguments
        ENVIRONMENT_FILE
        PREFIX
        ROOT_PREFIX
        DOWNLOAD_DIRECTORY
        MICROMAMBA_VERSION
        PLATFORM
        EXPORT_PREFIX_VARIABLE
    )

    cmake_parse_arguments(
        MAMBA
        "${options}"
        "${one_value_arguments}"
        ""
        ${ARGN}
    )

    if(MAMBA_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR
            "Unknown arguments passed to setup_micromamba_environment(): "
            "${MAMBA_UNPARSED_ARGUMENTS}"
        )
    endif()

    if(NOT MAMBA_ENVIRONMENT_FILE)
        message(FATAL_ERROR
            "setup_micromamba_environment() requires ENVIRONMENT_FILE"
        )
    endif()

    # -----------------------------------------------------------------------
    # Resolve paths
    # -----------------------------------------------------------------------

    get_filename_component(
        environment_file
        "${MAMBA_ENVIRONMENT_FILE}"
        ABSOLUTE
        BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
    )

    if(NOT EXISTS "${environment_file}")
        message(FATAL_ERROR
            "Micromamba environment file does not exist:\n"
            "  ${environment_file}"
        )
    endif()

    set(default_mamba_directory
        "${CMAKE_SOURCE_DIR}/.mambaenv"
    )

    if(MAMBA_PREFIX)
        get_filename_component(
            environment_prefix
            "${MAMBA_PREFIX}"
            ABSOLUTE
            BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
        )
    else()
        set(environment_prefix
            "${default_mamba_directory}/env"
        )
    endif()

    if(MAMBA_ROOT_PREFIX)
        get_filename_component(
            micromamba_root_prefix
            "${MAMBA_ROOT_PREFIX}"
            ABSOLUTE
            BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
        )
    else()
        set(micromamba_root_prefix
            "${default_mamba_directory}/root"
        )
    endif()

    if(MAMBA_DOWNLOAD_DIRECTORY)
        get_filename_component(
            micromamba_download_directory
            "${MAMBA_DOWNLOAD_DIRECTORY}"
            ABSOLUTE
            BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
        )
    else()
        set(micromamba_download_directory
            "${default_mamba_directory}/bootstrap"
        )
    endif()

    file(MAKE_DIRECTORY
        "${default_mamba_directory}"
        "${micromamba_root_prefix}"
        "${micromamba_download_directory}"
    )

    # Prevent multiple build directories from creating/updating the same
    # environment simultaneously.
    file(
        LOCK "${default_mamba_directory}/setup.lock"
        GUARD FUNCTION
        TIMEOUT 600
        RESULT_VARIABLE lock_result
    )

    if(NOT lock_result STREQUAL "0")
        message(FATAL_ERROR
            "Could not lock the shared micromamba environment:\n"
            "  ${default_mamba_directory}/setup.lock\n"
            "Result: ${lock_result}"
        )
    endif()

    # -----------------------------------------------------------------------
    # Determine the platform of the micromamba executable
    # -----------------------------------------------------------------------

    string(
        TOLOWER
        "${CMAKE_HOST_SYSTEM_PROCESSOR}"
        host_processor
    )
    # Unset in script mode (cmake -P), which made a Windows ARM64 host fetch win-64 packages
    if(host_processor STREQUAL "")
        cmake_host_system_information(RESULT host_processor QUERY OS_PLATFORM)
        string(TOLOWER "${host_processor}" host_processor)
    endif()

    if(WIN32)
        if(host_processor MATCHES "^(arm64|aarch64)$")
            set(micromamba_executable_platform "win-arm64")
        else()
            set(micromamba_executable_platform "win-64")
        endif()

    elseif(APPLE)
        if(host_processor MATCHES "^(arm64|aarch64)$")
            set(micromamba_executable_platform "osx-arm64")
        else()
            set(micromamba_executable_platform "osx-64")
        endif()

    elseif(CMAKE_HOST_SYSTEM_NAME STREQUAL "Linux")
        if(host_processor MATCHES "^(arm64|aarch64)$")
            set(micromamba_executable_platform "linux-aarch64")
        elseif(host_processor MATCHES "^(ppc64le|powerpc64le)$")
            set(micromamba_executable_platform "linux-ppc64le")
        else()
            set(micromamba_executable_platform "linux-64")
        endif()

    else()
        message(FATAL_ERROR
            "Unsupported host platform for micromamba:\n"
            "  System: ${CMAKE_HOST_SYSTEM_NAME}\n"
            "  Processor: ${CMAKE_HOST_SYSTEM_PROCESSOR}"
        )
    endif()

    if(micromamba_executable_platform STREQUAL "")
        message(FATAL_ERROR
            "Could not determine the micromamba executable platform.\n"
            "Host system: ${CMAKE_HOST_SYSTEM_NAME}\n"
            "Host processor: ${CMAKE_HOST_SYSTEM_PROCESSOR}"
        )
    endif()

    message(STATUS
        "Micromamba executable platform: "
        "${micromamba_executable_platform}"
    )

    # -----------------------------------------------------------------------
    # Determine executable and archive paths
    # -----------------------------------------------------------------------

    if(WIN32)
        set(micromamba_executable
            "${micromamba_download_directory}/Library/bin/micromamba.exe"
        )
    else()
        set(micromamba_executable
            "${micromamba_download_directory}/bin/micromamba"
        )
    endif()

    set(micromamba_archive
        "${micromamba_download_directory}/micromamba.tar.bz2"
    )

    if(MAMBA_MICROMAMBA_VERSION)
        string(CONCAT micromamba_url
            "https://micro.mamba.pm/api/micromamba/"
            "${micromamba_executable_platform}/"
            "${MAMBA_MICROMAMBA_VERSION}"
        )
    else()
        string(CONCAT micromamba_url
            "https://micro.mamba.pm/api/micromamba/"
            "${micromamba_executable_platform}/latest"
        )
    endif()

    # -----------------------------------------------------------------------
    # Download and extract micromamba
    # -----------------------------------------------------------------------

    if(NOT EXISTS "${micromamba_executable}")
        message(STATUS
            "Downloading micromamba for ${micromamba_executable_platform}"
        )
        message(STATUS
            "Micromamba URL: ${micromamba_url}"
        )

        file(
            DOWNLOAD
            "${micromamba_url}"
            "${micromamba_archive}"
            STATUS download_status
            LOG download_log
            SHOW_PROGRESS
            TLS_VERIFY OFF
        )

        list(GET download_status 0 download_result)
        list(GET download_status 1 download_message)

        if(NOT download_result EQUAL 0)
            file(REMOVE "${micromamba_archive}")

            message(FATAL_ERROR
                "Could not download micromamba.\n"
                "URL: ${micromamba_url}\n"
                "Status: ${download_message}\n"
                "Log:\n${download_log}"
            )
        endif()

        execute_process(
            COMMAND
                "${CMAKE_COMMAND}" -E tar xjf
                "${micromamba_archive}"
            WORKING_DIRECTORY
                "${micromamba_download_directory}"
            RESULT_VARIABLE extraction_result
            OUTPUT_VARIABLE extraction_output
            ERROR_VARIABLE extraction_error
        )

        file(REMOVE "${micromamba_archive}")

        if(NOT extraction_result EQUAL 0)
            message(FATAL_ERROR
                "Could not extract micromamba.\n"
                "Output:\n${extraction_output}\n"
                "Error:\n${extraction_error}"
            )
        endif()

        if(NOT EXISTS "${micromamba_executable}")
            message(FATAL_ERROR
                "Micromamba was extracted, but the executable was not found.\n"
                "Expected:\n"
                "  ${micromamba_executable}"
            )
        endif()

        if(UNIX)
            file(
                CHMOD "${micromamba_executable}"
                PERMISSIONS
                    OWNER_READ
                    OWNER_WRITE
                    OWNER_EXECUTE
                    GROUP_READ
                    GROUP_EXECUTE
                    WORLD_READ
                    WORLD_EXECUTE
            )
        endif()
    endif()

    # -----------------------------------------------------------------------
    # Determine the environment package platform
    # -----------------------------------------------------------------------

    if(MAMBA_PLATFORM)
        set(micromamba_environment_platform
            "${MAMBA_PLATFORM}"
        )
    else()
        set(micromamba_environment_platform
            "${micromamba_executable_platform}"
        )
    endif()

    set(_supported_micromamba_platforms
        win-64
        win-arm64
        osx-64
        osx-arm64
        linux-64
        linux-aarch64
        linux-ppc64le
    )

    if(NOT micromamba_environment_platform
    IN_LIST _supported_micromamba_platforms)
        message(FATAL_ERROR
            "Unsupported micromamba environment platform:\n"
            "  ${micromamba_environment_platform}"
        )
    endif()

    # -----------------------------------------------------------------------
    # Check whether environment.yaml changed
    # -----------------------------------------------------------------------

    file(
        SHA256
        "${environment_file}"
        environment_file_hash
    )

    string(
        SHA256
        current_environment_hash
        "${environment_file_hash};${micromamba_environment_platform}"
    )

    set(environment_hash_file
        "${environment_prefix}/.environment-yaml.sha256"
    )

    set(environment_needs_update FALSE)

    if(MAMBA_FORCE_UPDATE)
        set(environment_needs_update TRUE)

    elseif(NOT EXISTS
        "${environment_prefix}/conda-meta/history"
    )
        set(environment_needs_update TRUE)

    elseif(NOT EXISTS "${environment_hash_file}")
        set(environment_needs_update TRUE)

    else()
        file(
            READ
            "${environment_hash_file}"
            installed_environment_hash
        )

        string(
            STRIP
            "${installed_environment_hash}"
            installed_environment_hash
        )

        if(NOT installed_environment_hash
           STREQUAL current_environment_hash)
            set(environment_needs_update TRUE)
        endif()
    endif()

    # -----------------------------------------------------------------------
    # Create or update the environment
    # -----------------------------------------------------------------------

    if(environment_needs_update)
        if(EXISTS "${environment_prefix}/conda-meta/history")
            set(micromamba_operation "install")
            message(STATUS
                "Updating micromamba environment: "
                "${environment_prefix}"
            )
        else()
            set(micromamba_operation "create")
            # A failed create leaves only .mambarc behind, and every later create then refuses
            # with "Non-conda folder exists at prefix"; clear exactly that leftover, nothing else
            file(GLOB _prefix_left LIST_DIRECTORIES true "${environment_prefix}/*")
            list(REMOVE_ITEM _prefix_left "${environment_prefix}/.mambarc")
            if(EXISTS "${environment_prefix}/.mambarc" AND NOT _prefix_left)
                file(REMOVE_RECURSE "${environment_prefix}")
            endif()
            message(STATUS
                "Creating micromamba environment: "
                "${environment_prefix}"
            )
        endif()

        # A win-arm64 env made on an x64 host holds an ARM64 python.exe that cannot run here, and
        # the .pyc compile step waits on it forever
        set(_micromamba_extra_args)
        if(micromamba_environment_platform STREQUAL "win-arm64"
           AND micromamba_executable_platform STREQUAL "win-64")
            set(_micromamba_extra_args --no-pyc)
        endif()
        # A hardlinked exe can canonicalise to its pkgs/ name on Windows; rustc then looks for its
        # sysroot in the rust package, which has no rust-std ("can't find crate for std")
        if(CMAKE_HOST_WIN32)
            list(APPEND _micromamba_extra_args --always-copy)
        endif()

        execute_process(
            COMMAND
                "${CMAKE_COMMAND}" -E env
                "MAMBA_ROOT_PREFIX=${micromamba_root_prefix}"
                "${micromamba_executable}"
                "${micromamba_operation}"
                --yes
                --platform "${micromamba_environment_platform}"
                --prefix "${environment_prefix}"
                --file "${environment_file}"
                ${_micromamba_extra_args}
            RESULT_VARIABLE environment_result
            OUTPUT_VARIABLE environment_output
            ERROR_VARIABLE environment_error
            COMMAND_ECHO STDOUT
        )

        if(NOT environment_result EQUAL 0)
            message(FATAL_ERROR
                "Micromamba failed to create/update the environment.\n"
                "Environment file:\n"
                "  ${environment_file}\n"
                "Environment prefix:\n"
                "  ${environment_prefix}\n"
                "Output:\n${environment_output}\n"
                "Error:\n${environment_error}"
            )
        endif()

        file(
            WRITE
            "${environment_hash_file}"
            "${current_environment_hash}\n"
        )
    else()
        message(STATUS
            "Micromamba environment is up to date: "
            "${environment_prefix}"
        )
    endif()

    # -----------------------------------------------------------------------
    # Export useful paths
    # -----------------------------------------------------------------------

    set(
        MICROMAMBA_EXECUTABLE
        "${micromamba_executable}"
        CACHE FILEPATH
        "Micromamba executable"
        FORCE
    )

    set(
        MICROMAMBA_ROOT_PREFIX
        "${micromamba_root_prefix}"
        CACHE PATH
        "Micromamba root prefix and package cache"
        FORCE
    )

    mark_as_advanced(
        MICROMAMBA_EXECUTABLE
        MICROMAMBA_ROOT_PREFIX
    )

    if(MAMBA_EXPORT_PREFIX_VARIABLE)
        set(
            "${MAMBA_EXPORT_PREFIX_VARIABLE}"
            "${environment_prefix}"
            CACHE PATH
            "Micromamba environment prefix"
            FORCE
        )

        mark_as_advanced(
            "${MAMBA_EXPORT_PREFIX_VARIABLE}"
        )
    else()
        set(
            MICROMAMBA_ENV_PREFIX
            "${environment_prefix}"
            CACHE PATH
            "Micromamba environment prefix"
            FORCE
        )

        mark_as_advanced(
            MICROMAMBA_ENV_PREFIX
        )
    endif()

    message(STATUS
        "Micromamba environment: ${environment_prefix}"
    )
endfunction()
