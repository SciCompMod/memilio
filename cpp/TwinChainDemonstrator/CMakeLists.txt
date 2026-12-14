set(JULIA_BUNDLE "${CMAKE_CURRENT_SOURCE_DIR}/julia_lib")

add_executable(hospital_model hospital_model.cpp)
target_include_directories(hospital_model PRIVATE "${JULIA_BUNDLE}/include")
target_link_directories(hospital_model PRIVATE "${JULIA_BUNDLE}/lib")
target_link_libraries(hospital_model PRIVATE memilio abm juliatestpkg)
target_compile_options(hospital_model PRIVATE ${MEMILIO_CXX_FLAGS_ENABLE_WARNING_ERRORS})

set_target_properties(hospital_model PROPERTIES
    BUILD_RPATH   "${JULIA_BUNDLE}/lib;${JULIA_BUNDLE}/lib/julia"
    INSTALL_RPATH "${JULIA_BUNDLE}/lib;${JULIA_BUNDLE}/lib/julia")

if(NOT TARGET pybind11::embed)
    option(MEMILIO_USE_BUNDLED_PYBIND11 "Use pybind11 bundled with this library." ON)
    if(MEMILIO_USE_BUNDLED_PYBIND11)
        include(FetchContent)
        FetchContent_Declare(pybind11
            GIT_REPOSITORY https://github.com/pybind/pybind11
            GIT_TAG v3.0.0
        )
        FetchContent_MakeAvailable(pybind11)
    else()
        find_package(pybind11 REQUIRED)
    endif()
endif()

add_executable(care_home_demonstrator care_home_demonstrator.cpp)
target_link_libraries(care_home_demonstrator PRIVATE memilio abm pybind11::embed)
target_include_directories(care_home_demonstrator PRIVATE "${JULIA_BUNDLE}/include")
target_compile_options(care_home_demonstrator PRIVATE ${MEMILIO_CXX_FLAGS_ENABLE_WARNING_ERRORS})

add_custom_command(TARGET care_home_demonstrator POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory
            ${CMAKE_CURRENT_SOURCE_DIR}/python
            $<TARGET_FILE_DIR:care_home_demonstrator>/python)
