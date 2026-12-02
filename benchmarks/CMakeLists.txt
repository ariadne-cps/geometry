set(BENCHMARKS benchmark_affine_remainder)

if(NOT TARGET benchmarks)
    add_custom_target(benchmarks)
endif()

# Geometry's standalone library bundles the Geometry and its functional dependencies
# object targets. Benchmarking is an INTERFACE target in consumer builds;
# its Logging implementations are not otherwise linked into the
# executable. Include only their object targets not already bundled by
# ariadne-geometry to avoid duplicate definitions, especially on Windows.
get_target_property(_benchmark_logging_objects
    logging ARIADNE_PROJECT_OBJECT_TARGETS)
get_target_property(_geometry_objects
    geometry ARIADNE_PROJECT_OBJECT_TARGETS)
if(NOT _benchmark_logging_objects OR NOT _geometry_objects)
    message(FATAL_ERROR "Benchmarking requires registered Geometry/Logging objects")
endif()
foreach(_object IN LISTS _geometry_objects)
    list(REMOVE_ITEM _benchmark_logging_objects "${_object}")
endforeach()

foreach(BENCHMARK IN LISTS BENCHMARKS)
    add_executable(${BENCHMARK} ${BENCHMARK}.cpp)
    target_link_libraries(${BENCHMARK} PRIVATE
        ariadne-geometry geometry ariadne-benchmarking)
    foreach(_object IN LISTS _benchmark_logging_objects)
        target_sources(${BENCHMARK} PRIVATE
            $<TARGET_OBJECTS:${_object}>)
    endforeach()
endforeach()

add_dependencies(benchmarks ${BENCHMARKS})
