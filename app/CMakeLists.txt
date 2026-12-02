file(
    GLOB NOSPHERA2_APP_SOURCES
    CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/*.cc"
    "${CMAKE_CURRENT_SOURCE_DIR}/*.cxx"
)

add_executable(
    NoSpherA2
    ${NOSPHERA2_APP_SOURCES}
)

nosphera2_isa_check(NoSpherA2)

if(WIN32)
    target_sources(
        NoSpherA2
        PRIVATE
            "${CMAKE_CURRENT_SOURCE_DIR}/resources/Resource.rc"
    )

    target_include_directories(
        NoSpherA2
        PRIVATE
            "${CMAKE_CURRENT_SOURCE_DIR}/resources"
    )
endif()

target_compile_features(
    NoSpherA2
    PRIVATE
        cxx_std_20
)

set_target_properties(
    NoSpherA2
    PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY
            "${CMAKE_BINARY_DIR}/bin"
        #NoSpherA2.pdb is the library's
        PDB_NAME NoSpherA2_exe
)

#DUSK's basis sets beside the executable (eqc::use_packaged_basis_dir); build/bin is what the distro script zips
add_custom_command(TARGET NoSpherA2 POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory_if_different "${DUSK_BASIS_DIR}" "$<TARGET_FILE_DIR:NoSpherA2>/basis"
    VERBATIM)

#Everywhere but Android the exe is only a launcher for the shared library (main.cpp), which it
#loads at run time from its own directory; the library target copies the runtimes into bin.
#No nosphera2_enable_optimizations for it: on macOS that links OpenMP::OpenMP_CXX, which gave
#the launcher a libomp import and the build's absolute rpath, so a shipped copy did not start
if(NOT ANDROID)
    add_dependencies(NoSpherA2 NoSpherA2Dll)
    target_link_libraries(NoSpherA2 PRIVATE ${CMAKE_DL_LIBS})
    #its iostream init is GLIBCXX_3.4.32 under GCC 14; RHEL 9 stops at 3.4.29
    if(LINUX)
        target_link_options(NoSpherA2 PRIVATE -static-libstdc++)
    endif()
    return()
endif()

target_compile_definitions(NoSpherA2 PRIVATE NOS_STATIC_APP)
nosphera2_enable_optimizations(NoSpherA2)

target_link_libraries(
    NoSpherA2
    PRIVATE
        NoSpherA2::Core
)

nosphera2_copy_runtime_libraries(NoSpherA2)

if(NOSPHERA2_USE_HIP)
    #A static library with HIP objects makes CMake link this with the HIP compiler and
    #the --offload-arch list, and clang then unbundles every object on the line - a plain
    #host object comes out empty, so main() goes missing. The kernels carry their own
    #fat binaries (no separable compilation), so the C++ linker is all that is needed.
    set_target_properties(NoSpherA2 PROPERTIES LINKER_LANGUAGE CXX)
endif()
