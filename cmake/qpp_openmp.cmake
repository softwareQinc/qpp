# OpenMP support

option(QPP_ENABLE_OPENMP "Enable OpenMP support" ON)
option(QPP_REQUIRE_OPENMP "Require OpenMP support" OFF)

if(QPP_REQUIRE_OPENMP AND NOT QPP_ENABLE_OPENMP)
  message(FATAL_ERROR "OpenMP is required but disabled")
endif()

if(QPP_ENABLE_OPENMP)
  if(QPP_REQUIRE_OPENMP)
    find_package(OpenMP 3.0 REQUIRED COMPONENTS CXX)
  else()
    find_package(OpenMP 3.0 COMPONENTS CXX)
  endif()

  if(OpenMP_CXX_FOUND)
    target_compile_definitions(${QPP_TARGET} INTERFACE QPP_ENABLE_OPENMP)

    target_link_libraries(${QPP_TARGET} INTERFACE OpenMP::OpenMP_CXX)

    message(STATUS "OpenMP version: ${OpenMP_CXX_VERSION}")
    message(STATUS "OpenMP flags: ${OpenMP_CXX_FLAGS}")
    message(STATUS "OpenMP libraries: ${OpenMP_CXX_LIBRARIES}")
  else()
    message(
      WARNING
        "OpenMP support requested, but OpenMP (>=3.0) not found - building without parallel support"
    )
  endif()
endif()
