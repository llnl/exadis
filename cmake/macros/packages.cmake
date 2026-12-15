#---------------------------------------------------------
# ExaDiS packages
#
# EXADIS_PACKAGES is a list of packages compiled into ExaDiS,
# given as names of directories under packages/, or as absolute
# paths to package directories located anywhere. Entries can be
# separated by semicolons or commas, and "all" selects every
# package directory found under packages/, e.g.
#
#   -DEXADIS_PACKAGES="particle_apb;/path/to/my_package"
#   -DEXADIS_PACKAGES=all
#
# Files found in a package directory:
#   force_*.h     registered force contributions (EXADIS_FORCE),
#                 added to the GLOBAL_MODEL force list
#   mobility_*.h  registered mobility laws (EXADIS_MOBILITY)
#   pybind_*.h    python bindings (EXADIS_FORCE_BINDING, ...),
#                 compiled into the pyexadis module
#   package.cmake optional cmake script included at configure time,
#                 in which EXADIS_PACKAGE_NAME and EXADIS_PACKAGE_DIR
#                 are defined (e.g. to check options or dependencies)
#   CMakeLists.txt optional cmake build script, added with add_subdirectory
#                 after the exadis and pyexadis targets are defined, e.g. to
#                 build package executables or add sources to pyexadis with
#                 target_sources(pyexadis PRIVATE ...)
#
# Defines:
#   EXADIS_PACKAGE_NAMES  names of the enabled packages
#   EXADIS_PACKAGE_DIRS   absolute directories of the enabled packages
#---------------------------------------------------------

set(_exadis_packages_doc
    "List of ExaDiS packages to build (names of directories under packages/, absolute paths, or all)")
if(DEFINED EXADIS_PACKAGES AND NOT "${EXADIS_PACKAGES}" STREQUAL "$CACHE{EXADIS_PACKAGES}")
    # A normal variable (e.g. set in a cmake/sys.cmake.* file) takes precedence.
    # Without this, set(CACHE) would discard it when the cache entry is first
    # created (policy CMP0126 is OLD with cmake_minimum_required < 3.21).
    set(EXADIS_PACKAGES "${EXADIS_PACKAGES}" CACHE STRING "${_exadis_packages_doc}" FORCE)
else()
    set(EXADIS_PACKAGES "" CACHE STRING "${_exadis_packages_doc}")
endif()

set(EXADIS_PACKAGES_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/packages")

string(REPLACE "," ";" _exadis_pkgs "${EXADIS_PACKAGES}")

if(_exadis_pkgs STREQUAL "all")
    set(_exadis_pkgs "")
    file(GLOB _exadis_candidates LIST_DIRECTORIES true "${EXADIS_PACKAGES_ROOT}/*")
    foreach(_dir IN LISTS _exadis_candidates)
        get_filename_component(_name "${_dir}" NAME)
        if(IS_DIRECTORY "${_dir}" AND NOT _name MATCHES "^(\\.|__)")
            list(APPEND _exadis_pkgs "${_dir}")
        endif()
    endforeach()
endif()

set(EXADIS_PACKAGE_NAMES "")
set(EXADIS_PACKAGE_DIRS "")
foreach(_pkg IN LISTS _exadis_pkgs)
    string(STRIP "${_pkg}" _pkg)
    if(_pkg STREQUAL "")
        continue()
    endif()
    if(IS_ABSOLUTE "${_pkg}")
        set(_dir "${_pkg}")
    else()
        set(_dir "${EXADIS_PACKAGES_ROOT}/${_pkg}")
    endif()
    get_filename_component(_dir "${_dir}" REALPATH)
    if(NOT IS_DIRECTORY "${_dir}")
        message(FATAL_ERROR "EXADIS_PACKAGES: package '${_pkg}' not found (${_dir})")
    endif()
    get_filename_component(_name "${_dir}" NAME)
    if(NOT _name MATCHES "^[A-Za-z_][A-Za-z0-9_]*$")
        message(FATAL_ERROR "EXADIS_PACKAGES: invalid package directory name '${_name}' "
                            "(must be a valid C/python identifier)")
    endif()
    if(_dir IN_LIST EXADIS_PACKAGE_DIRS)
        continue()
    endif()
    if(_name IN_LIST EXADIS_PACKAGE_NAMES)
        message(FATAL_ERROR "EXADIS_PACKAGES: two packages are named '${_name}'")
    endif()
    list(APPEND EXADIS_PACKAGE_NAMES "${_name}")
    list(APPEND EXADIS_PACKAGE_DIRS "${_dir}")
endforeach()

# Package configuration scripts, included once all the enabled
# packages are known so that they can check their dependencies
foreach(_dir IN LISTS EXADIS_PACKAGE_DIRS)
    get_filename_component(_name "${_dir}" NAME)
    message(STATUS "ExaDiS package enabled: ${_name} (${_dir})")
    if(EXISTS "${_dir}/package.cmake")
        set(EXADIS_PACKAGE_NAME "${_name}")
        set(EXADIS_PACKAGE_DIR "${_dir}")
        include("${_dir}/package.cmake")
    endif()
endforeach()
unset(EXADIS_PACKAGE_NAME)
unset(EXADIS_PACKAGE_DIR)

# exadis_package_headers(<var> <glob>): collect the headers matching
# <glob> (e.g. force_*.h) in the enabled package directories
function(exadis_package_headers var pattern)
    set(headers "")
    foreach(dir IN LISTS EXADIS_PACKAGE_DIRS)
        file(GLOB tmp CONFIGURE_DEPENDS "${dir}/${pattern}")
        list(APPEND headers ${tmp})
    endforeach()
    set(${var} ${headers} PARENT_SCOPE)
endfunction()

# exadis_write_if_changed(<file> <content>): write a file only if its
# content changed, so that it can be used as a build dependency that
# triggers regeneration when e.g. the list of enabled packages changes
function(exadis_write_if_changed file content)
    if(EXISTS "${file}")
        file(READ "${file}" old)
        if(old STREQUAL content)
            return()
        endif()
    endif()
    file(WRITE "${file}" "${content}")
endfunction()
