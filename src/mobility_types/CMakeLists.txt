
SET(SOURCES
)

target_sources(exadis PRIVATE ${SOURCES})

# Set directories to scan to register mobilities
set(MOBILITY_SEARCH_DIRS
    "${CMAKE_CURRENT_SOURCE_DIR}"
)

# Gather headers for build dependencies
set(MOBILITY_HEADERS "")
foreach(d IN LISTS MOBILITY_SEARCH_DIRS)
    file(GLOB tmp CONFIGURE_DEPENDS "${d}/mobility_*.h")
    list(APPEND MOBILITY_HEADERS ${tmp})
endforeach()
# Mobilities registered by the enabled packages (EXADIS_PACKAGES)
exadis_package_headers(PACKAGE_MOBILITY_HEADERS "mobility_*.h")
list(APPEND MOBILITY_HEADERS ${PACKAGE_MOBILITY_HEADERS})
list(REMOVE_DUPLICATES MOBILITY_HEADERS)

# Record the list of headers so that the mobility list is regenerated
# when headers are added or removed (e.g. packages enabled/disabled)
set(MOBILITY_HEADERS_STAMP "${CMAKE_CURRENT_BINARY_DIR}/mobility_headers.txt")
exadis_write_if_changed("${MOBILITY_HEADERS_STAMP}" "${MOBILITY_HEADERS}")

# Generate global mobility header at build time using CMake script mode
set(MOBILITY_LIST_OUT "${CMAKE_CURRENT_BINARY_DIR}/mobility_global_list.h")
add_custom_command(
    OUTPUT "${MOBILITY_LIST_OUT}"
    COMMAND ${CMAKE_COMMAND}
            "-DMOBILITY_HEADERS=${MOBILITY_HEADERS}"
            "-DROOT_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
            "-DOUT_FILE=${MOBILITY_LIST_OUT}"
            -P ${EXADIS_MACROS_DIR}/generate_mobility_list.cmake
    DEPENDS ${MOBILITY_HEADERS} "${MOBILITY_HEADERS_STAMP}"
    COMMENT "Generating mobility_global_list.h from mobility_*.h registrations"
    VERBATIM
)

add_custom_target(generate_mobility_list DEPENDS "${MOBILITY_LIST_OUT}")

add_dependencies(exadis generate_mobility_list)

set_property(TARGET exadis APPEND PROPERTY 
    EXADIS_GENERATED_HEADERS "${MOBILITY_LIST_OUT}"
)
