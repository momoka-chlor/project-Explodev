cmake_minimum_required(VERSION 3.18)
project(Explodev LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(MSVC)
    add_compile_options($<$<COMPILE_LANGUAGE:CXX>:/utf-8> $<$<COMPILE_LANGUAGE:CXX>:/fp:precise>)
endif()

add_library(starcore STATIC
    src/star.cpp
    src/checkpoint.cpp
    src/custom_star.cpp
    src/mesh_functions.cpp
    src/pre_ms.cpp
    src/neutrinos.cpp
    src/nuc.cpp
    src/eos.cpp
    src/tables.cpp
    src/table_performance.cpp
    src/opacity.cpp
    src/conduction.cpp
    src/mixing.cpp
    src/presets.cpp
    src/winds.cpp
)
set_property(TARGET starcore PROPERTY POSITION_INDEPENDENT_CODE ON)
target_include_directories(starcore PUBLIC src)
find_package(Threads REQUIRED)
target_link_libraries(starcore PUBLIC Threads::Threads)
if(WIN32)
    target_link_libraries(starcore PUBLIC psapi)
endif()
option(EXPLODEV_ENABLE_LTO "Optional checked interprocedural optimization (no fast-math)" OFF)
if(EXPLODEV_ENABLE_LTO)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT _ipo OUTPUT _ipo_reason LANGUAGES CXX)
    if(NOT _ipo)
        message(FATAL_ERROR "Requested LTO unavailable: ${_ipo_reason}")
    endif()
    set_property(TARGET starcore PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)
endif()


# Portable fallback: never require OpenMP on a toolchain that cannot link
# its runtime. Use the standard MSVC vcomp redistributable when available.
option(EXPLODEV_ENABLE_OPENMP "Build the persistent OpenMP evolution backend" ON)
set(EXPLODEV_OPENMP_BUILT OFF)
set(EXPLODEV_OPENMP_DLLS "")
if(EXPLODEV_ENABLE_OPENMP)
    if(ANDROID AND CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        # NDK Clang ships libomp; prefer its static runtime in the JNI library
        # so the APK does not require a separately packaged libomp.so.
        include(CheckCXXSourceCompiles)
        set(_saved_required_flags "${CMAKE_REQUIRED_FLAGS}")
        set(CMAKE_REQUIRED_FLAGS "${CMAKE_REQUIRED_FLAGS} -fopenmp -static-openmp")
        check_cxx_source_compiles("#include <omp.h>
int main() { return omp_get_max_threads() < 1; }" EXPLODEV_NDK_OPENMP_LINKS)
        set(CMAKE_REQUIRED_FLAGS "${_saved_required_flags}")
        if(EXPLODEV_NDK_OPENMP_LINKS)
            target_compile_options(starcore PRIVATE -fopenmp)
            target_link_options(starcore INTERFACE -fopenmp -static-openmp)
            set(EXPLODEV_OPENMP_BUILT ON)
        endif()
    else()
        find_package(OpenMP QUIET COMPONENTS CXX)
        if(OpenMP_CXX_FOUND)
            set(EXPLODEV_OPENMP_BUILT ON)
            if(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
                # VS presets ship native executables and the matching Java runtime.
                # Stage the OpenMP DLL from the same architecture's VC redist.
                set(CMAKE_INSTALL_OPENMP_LIBRARIES TRUE)
                set(CMAKE_INSTALL_SYSTEM_RUNTIME_LIBS_SKIP TRUE)
                set(CMAKE_INSTALL_SYSTEM_RUNTIME_LIBS_NO_WARNINGS TRUE)
                include(InstallRequiredSystemLibraries)
                foreach(_dll IN LISTS CMAKE_INSTALL_SYSTEM_RUNTIME_LIBS)
                    get_filename_component(_name "${_dll}" NAME)
                    if(_name MATCHES "^vcomp[0-9]+[.]dll$")
                        list(APPEND EXPLODEV_OPENMP_DLLS "${_dll}")
                    endif()
                endforeach()
                if(NOT EXPLODEV_OPENMP_DLLS OR NOT OpenMP_CXX_FLAGS STREQUAL "/openmp")
                    set(EXPLODEV_OPENMP_BUILT OFF)
                    set(EXPLODEV_OPENMP_DLLS "")
                    message(WARNING "Explodev: portable MSVC vcomp runtime not located; using std::thread")
                endif()
            endif()
            if(EXPLODEV_OPENMP_BUILT)
                target_link_libraries(starcore PUBLIC OpenMP::OpenMP_CXX)
            endif()
        endif()
    endif()
    if(EXPLODEV_OPENMP_BUILT)
        target_compile_definitions(starcore PRIVATE EXPLODEV_HAVE_OPENMP=1)
        message(STATUS "Explodev: persistent OpenMP backend enabled")
    else()
        message(WARNING "Explodev: OpenMP unavailable; retaining std::thread backend")
    endif()
endif()

if(ANDROID)
    add_library(starjni SHARED src/jni.cpp)
    target_link_libraries(starjni PRIVATE starcore)
else()
    add_executable(explodev src/main.cpp)
    target_link_libraries(explodev PRIVATE starcore)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/Explodev_Console.txt")
    add_custom_command(TARGET explodev POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            "${CMAKE_CURRENT_SOURCE_DIR}/Explodev_Console.txt" "$<TARGET_FILE_DIR:explodev>"
        VERBATIM)
    endif()
    foreach(_dll IN LISTS EXPLODEV_OPENMP_DLLS)
        add_custom_command(TARGET explodev POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different "${_dll}" "$<TARGET_FILE_DIR:explodev>"
            VERBATIM)
    endforeach()
    # Manifest is empty if the fallback is built; packaging never copies stale DLLs.
    file(WRITE "${CMAKE_BINARY_DIR}/explodev-openmp-runtime.txt" "")
    foreach(_dll IN LISTS EXPLODEV_OPENMP_DLLS)
        get_filename_component(_name "${_dll}" NAME)
        file(APPEND "${CMAKE_BINARY_DIR}/explodev-openmp-runtime.txt" "${_name}\n")
    endforeach()

endif()

if(WIN32)
    if(CMAKE_VS_PLATFORM_NAME STREQUAL "ARM64" OR
       (NOT CMAKE_VS_PLATFORM_NAME AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(ARM64|arm64|aarch64)$"))
        set(EXPLODEV_WINDOWS_SUFFIX AArch64)
    elseif(CMAKE_VS_PLATFORM_NAME STREQUAL "x64" OR
           (NOT CMAKE_VS_PLATFORM_NAME AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(AMD64|amd64|x86_64)$"))
        set(EXPLODEV_WINDOWS_SUFFIX x64)
    else()
        message(FATAL_ERROR "Select an x64 or ARM64 native Windows toolchain.")
    endif()
    target_sources(explodev PRIVATE src/windows_arch.cpp)
    target_link_libraries(explodev PRIVATE user32)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/desktop/Explodev.java" AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/branding/windows_icon.rc")
    enable_language(RC)
    add_executable(explodev_launcher WIN32 src/windows_launcher.cpp src/windows_arch.cpp branding/windows_icon.rc)
    target_include_directories(explodev_launcher PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/branding")
    target_sources(explodev PRIVATE branding/windows_icon.rc)
    target_include_directories(explodev PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/branding")
    set_target_properties(explodev_launcher PROPERTIES OUTPUT_NAME "Explodev_${EXPLODEV_WINDOWS_SUFFIX}")
    target_link_libraries(explodev_launcher PRIVATE user32 bcrypt)
    if(MINGW)
        target_link_options(explodev_launcher PRIVATE -municode)
    endif()
    endif()
    if(MINGW)
        target_link_options(explodev PRIVATE -municode)
    endif()
endif()

# Desktop MP4 encoder. Windows uses Media Foundation first. If OpenH264 and
# minimp4 are present at build time, they are compiled as a software fallback.
# Linux desktop uses that software backend when the dependencies are installed.
if(NOT ANDROID)
    option(EXPLODEV_ENABLE_OPENH264 "Enable OpenH264 + minimp4 software MP4 backend" ON)
    set(OPENH264_ROOT "" CACHE PATH "OpenH264 installation prefix")

    if(EXPLODEV_ENABLE_OPENH264)
        find_path(OPENH264_INCLUDE_DIR
            NAMES wels/codec_api.h
            HINTS "${OPENH264_ROOT}/include"
            PATH_SUFFIXES include)
        find_library(OPENH264_LIBRARY
            NAMES openh264 wels
            HINTS "${OPENH264_ROOT}/lib" "${OPENH264_ROOT}/lib64")
        if(NOT MINIMP4_INCLUDE_DIR)
            find_path(MINIMP4_INCLUDE_DIR
                NAMES minimp4.h
                HINTS "${CMAKE_SOURCE_DIR}/third_party/minimp4")
        endif()
    endif()

    set(EXPLODEV_HAVE_OPENH264 FALSE)
    if(EXPLODEV_ENABLE_OPENH264 AND OPENH264_INCLUDE_DIR AND
       OPENH264_LIBRARY AND MINIMP4_INCLUDE_DIR)
        set(EXPLODEV_HAVE_OPENH264 TRUE)
    endif()

    if((WIN32 OR EXPLODEV_HAVE_OPENH264) AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tools/video_encoder.cpp")
        add_executable(explodev_video_encoder tools/video_encoder.cpp)
        set_target_properties(explodev_video_encoder PROPERTIES
            OUTPUT_NAME explodev-video-encoder)
        if(WIN32)
            target_compile_definitions(explodev_video_encoder PRIVATE
                EXPLODEV_HAVE_MEDIA_FOUNDATION=1)
            target_link_libraries(explodev_video_encoder PRIVATE
                mfplat mfreadwrite mfuuid ole32)
            if(MINGW)
                target_link_options(explodev_video_encoder PRIVATE -municode)
            endif()
        endif()
        if(EXPLODEV_HAVE_OPENH264)
            target_compile_definitions(explodev_video_encoder PRIVATE
                EXPLODEV_HAVE_OPENH264=1)
            target_include_directories(explodev_video_encoder PRIVATE
                "${OPENH264_INCLUDE_DIR}" "${MINIMP4_INCLUDE_DIR}")
            target_link_libraries(explodev_video_encoder PRIVATE
                "${OPENH264_LIBRARY}")
        elseif(WIN32)
            message(STATUS
                "OpenH264/minimp4 not found: Windows Media Foundation is enabled; software fallback is not built.")
        endif()
    else()
        message(STATUS
            "Desktop MP4 encoder not built: install OpenH264 and provide minimp4.h to enable the software backend.")
    endif()
endif()

option(BUILD_TESTING "Build portable numerical and console regression tests" OFF)
if(BUILD_TESTING AND NOT ANDROID AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/r20_portability.cpp")
    enable_testing()
    add_executable(r20_portability tests/r20_portability.cpp)
    target_link_libraries(r20_portability PRIVATE starcore)
    add_test(NAME r20_portability COMMAND r20_portability)
endif()
