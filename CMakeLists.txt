cmake_minimum_required(VERSION 3.21)

# Move-r: the move-r and move-rb indexes, their command-line tools and tests. If Move-r is added by another project, only its library is built.
project (move-r LANGUAGES C CXX)

cmake_policy(SET CMP0048 NEW)
set(CMAKE_POLICY_DEFAULT_CMP0048 NEW)

# string-utils (unless the project that added Move-r already provides it)
if(NOT TARGET string_utils)
  file(GLOB move_r_string_utils_contents "${CMAKE_CURRENT_SOURCE_DIR}/external/string-utils/*")

  if(move_r_string_utils_contents STREQUAL "")
    find_package(Git REQUIRED)
    message(STATUS "Downloading the git submodule external/string-utils")
    execute_process(COMMAND "${GIT_EXECUTABLE}" submodule update --init -- external/string-utils
      WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
  endif()

  # the prefix of the options and environment variables (MOVE_R_MARCH_NATIVE, MOVE_R_TMPDIR, ...); they also apply
  # to the submodules added below
  if(PROJECT_IS_TOP_LEVEL)
    set(STRING_UTILS_PREFIX MOVE_R)
    include("${CMAKE_CURRENT_SOURCE_DIR}/external/string-utils/cmake/settings.cmake")
  endif()

  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/external/string-utils" EXCLUDE_FROM_ALL)
endif()

# options: the command-line tools are ON if Move-r is the top-level project; the tests are OFF unless they are
# switched on. The global build options are defined in external/string-utils/cmake/.
option(MOVE_R_BUILD_MOVE_R_CLI     "Build the move-r command line tools" ${PROJECT_IS_TOP_LEVEL})
option(MOVE_R_BUILD_MOVE_RB_CLI    "Build the move-rb command line tools" ${PROJECT_IS_TOP_LEVEL})
option(MOVE_R_BUILD_TOOLS_CLI      "Build the shared command line tools (gen-patterns, gen-repetitive-text, print-data-structures)" ${PROJECT_IS_TOP_LEVEL})
option(MOVE_R_BUILD_TESTS "Build tests" OFF)

# download the missing submodules: the own components, sparse-map and libdeflate without their submodules (string-utils downloads
# the libraries it provides)
set(move_r_component_submodules external/move-data-structure external/rlz-ref external/pfp-rlbwt
  external/sparse-map external/libdeflate)

string_utils_fetch_submodules("${CMAKE_CURRENT_SOURCE_DIR}" PATHS ${move_r_component_submodules})

# the libraries of string-utils beyond its core that are used here
string_utils_add_components(libsais gtl emhash)

############################# move-r dependencies #############################

# OpenMP, sdsl, libsais, ips4o, ips2ra, malloc_count etc. are provided by string-utils

# sparse-map
add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/external/sparse-map/" EXCLUDE_FROM_ALL)

# libdeflate (the compression of the BAM output of move-rb locate)
set(LIBDEFLATE_BUILD_SHARED_LIB OFF CACHE BOOL "" FORCE)
set(LIBDEFLATE_BUILD_GZIP OFF CACHE BOOL "" FORCE)
add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/external/libdeflate" EXCLUDE_FROM_ALL)

# move-data-structure (unless the project that added Move-r already provides it)
if(NOT TARGET move_data_structure)
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/external/move-data-structure" EXCLUDE_FROM_ALL)
endif()

# pfp-rlbwt (used by the construction mode _pfp)
if(NOT TARGET pfp_rlbwt)
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/external/pfp-rlbwt" EXCLUDE_FROM_ALL)
endif()

# rlz-ref (unless the project that added Move-r already provides it)
if(NOT TARGET rlz_ref)
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/external/rlz-ref" EXCLUDE_FROM_ALL)
endif()

############################# move-r #############################

# the headers of Move-r without its compiled parts (for programs that only use include/misc and include/data_structures)
add_library(move_r_headers INTERFACE)
target_include_directories(move_r_headers INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/include/")
target_link_libraries(move_r_headers INTERFACE string_utils pfp_rlbwt)

# move-r
add_library(move_r INTERFACE)
target_link_libraries(move_r INTERFACE move_r_headers libsais libsais40 gtl emhash move_data_structure rlz_ref
  sparse_map)

# the prefix-free parsing of a text with an integer alphabet (see include/move_r/construction/pfp_integer.hpp)
add_library(move_r_pfp_integer STATIC src/pfp_integer.cpp)
target_include_directories(move_r_pfp_integer PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include/")
target_link_libraries(move_r_pfp_integer PRIVATE string_utils sparse_map pfp_rlbwt)
target_link_libraries(move_r INTERFACE move_r_pfp_integer)

# the components of the library, each an interface target that a program links if it uses it: move_r (move_r and its
# construction), move_rb (move_rb and its construction) and move_rb_apm (the approximate pattern matching of move_rb)
add_library(move_rb INTERFACE)
target_link_libraries(move_rb INTERFACE move_r)
add_library(move_rb_apm INTERFACE)
target_link_libraries(move_rb_apm INTERFACE move_rb libdeflate_static)
set(move_r_components move_r move_rb move_rb_apm)

# explicit instantiations of all profiles of the indexes (the option MOVE_R_EXTERN_TEMPLATES, whose value string-utils
# stores in STRING_UTILS_EXTERN_TEMPLATES); each translation unit instantiates one group of members for all index
# types (see src/instantiations.cpp), and each component has a library of the translation units of its groups, which
# is only built if a program links the component
if(STRING_UTILS_EXTERN_TEMPLATES)
  # adds the library <component>_instantiations of src/instantiations.cpp compiled once per part in ARGN; it is linked
  # by the component and links the instantiations of the components in deps
  function(move_r_add_instantiations component deps)
    set(objects "")

    foreach(part IN LISTS ARGN)
      string(TOLOWER "move_r_instantiations_${part}" part_target)
      add_library(${part_target} OBJECT EXCLUDE_FROM_ALL src/instantiations.cpp)
      target_compile_definitions(${part_target} PRIVATE MOVE_R_INSTANTIATION_PART_${part})
      target_include_directories(${part_target} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include/")
      target_link_libraries(${part_target} PRIVATE string_utils libsais libsais40 gtl emhash move_data_structure
        rlz_ref sparse_map pfp_rlbwt)
      list(APPEND objects $<TARGET_OBJECTS:${part_target}>)
    endforeach()

    add_library(${component}_instantiations STATIC EXCLUDE_FROM_ALL ${objects})
    target_link_libraries(${component}_instantiations PRIVATE string_utils move_data_structure rlz_ref sparse_map
      move_r_pfp_integer pfp_rlbwt ${deps})
    target_link_libraries(${component} INTERFACE ${component}_instantiations)
  endfunction()

  # the programs only need the declarations of the members compiled in the instantiation libraries
  target_compile_definitions(move_r INTERFACE MOVE_R_DECLARATIONS_ONLY)

  move_r_add_instantiations(move_r ""
    MOVE_R MOVE_R_CONSTRUCTION_TEXT MOVE_R_CONSTRUCTION_MOVE MOVE_R_CONSTRUCTION_SA_RLZ SORT TEXT_OPS)
  move_r_add_instantiations(move_rb move_r_instantiations MOVE_RB_1 MOVE_RB_2 MOVE_RB_BUILD_1 MOVE_RB_BUILD_2)
  move_r_add_instantiations(move_rb_apm move_rb_instantiations MOVE_RB_APM_1 MOVE_RB_APM_2)
endif()

# adds an executable (see string_utils_add_executable) that is linked against move_r and the libraries in ARGN (e.g.,
# further components, see move_r_components)
function(move_r_add_tool name src outdir)
  string_utils_add_executable(${name} "${src}" "${outdir}" move_r ${ARGN})
endfunction()

############################# move-r cli #############################

# a command-line tool whose modes are implemented in translation units in cli/<dir>/ that are compiled in parallel
# (see cli/<dir>/modes.hpp)
# (components: the components it links besides move_r, see move_r_components)
function(move_r_add_cli name dir components)
  list(TRANSFORM ARGN PREPEND "cli/${dir}/" OUTPUT_VARIABLE sources)
  list(TRANSFORM sources APPEND ".cpp")
  move_r_add_tool(${name} "${sources}" "${CMAKE_BINARY_DIR}/cli/" ${components})
endfunction()

if(MOVE_R_BUILD_MOVE_R_CLI)
  move_r_add_cli(move-r move-r "" main build query revert extract matching docs info)
endif()

if(MOVE_R_BUILD_MOVE_RB_CLI)
  move_r_add_cli(move-rb move-rb "move_rb;move_rb_apm" main build query revert extract info docs mems match_stats)
endif()

if(MOVE_R_BUILD_TOOLS_CLI)
  # these tools use only the headers of Move-r (see move_r_headers)
  foreach(tool gen-patterns gen-repetitive-text)
    string_utils_add_executable(${tool} cli/tools/${tool}.cpp "${CMAKE_BINARY_DIR}/cli/" move_r_headers)
  endforeach()

  move_r_add_tool(print-data-structures cli/tools/print-data-structures.cpp "${CMAKE_BINARY_DIR}/cli/"
    ${move_r_components})
  # compiled without optimization
  target_compile_options(print-data-structures PRIVATE -O0)
endif()

############################# move-r tests #############################

if(MOVE_R_BUILD_TESTS)
  # googletest and the test helpers (test-fuzz.hpp, test-inputs.hpp, test-references.hpp) are provided by string-utils
  include(GoogleTest)
  enable_testing()
  string_utils_add_components(tests)

  # compiles tests/<src> with the definitions in ARGN into the object library <target> and appends its objects to the
  # list <objects>
  function(move_r_add_test_part objects target src)
    add_library(${target} OBJECT "tests/${src}")
    target_compile_definitions(${target} PRIVATE ${ARGN})
    target_link_libraries(${target} PRIVATE move_r string_utils_test)
    set(${objects} ${${objects}} $<TARGET_OBJECTS:${target}> PARENT_SCOPE)
  endfunction()

  # tests/test-move-r-instantiations.cpp is compiled once per input type (see TEST_MOVE_R_VERIFY_SUPPORT_OF_ITERATION
  # in tests/test-move-r-common.hpp)
  set(test_move_r_objects "")

  foreach(sym char uint8_t int8_t uint32_t int32_t)
    move_r_add_test_part(test_move_r_objects "test_move_r_instantiations_${sym}" test-move-r-instantiations.cpp
      TEST_MOVE_R_SYMBOL=${sym})
  endforeach()

  # tests/test-move-rb-instantiations.cpp is compiled once per support (see TEST_MOVE_RB_CYCLE_INPUT_TYPES in
  # tests/test-move-rb-common.hpp)
  set(test_move_rb_objects "")

  foreach(supp _locate_move _locate_rlzsa _count _locate_one)
    move_r_add_test_part(test_move_rb_objects "test_move_rb_instantiations${supp}" test-move-rb-instantiations.cpp
      TEST_MOVE_RB_SUPPORT=${supp})
    target_link_libraries("test_move_rb_instantiations${supp}" PRIVATE libdeflate_static)
  endforeach()

  # every object library also compiles the sources of the interface libraries (malloc_count); from a static library,
  # the linker takes only the objects that define missing symbols
  foreach(s move_r move_rb)
    add_library(test_${s}_instantiations STATIC ${test_${s}_objects})
    target_link_libraries(test_${s}_instantiations PRIVATE move_r string_utils_test)
  endforeach()

  foreach(s move-r move-rb data-structures edit-distance-matrix)
    move_r_add_tool("test-${s}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test-${s}.cpp"
      "${CMAKE_BINARY_DIR}/tests/" string_utils_test)
    gtest_discover_tests("test-${s}")

    # MinGW: GCC defines the function that initializes an inline thread_local variable in every object file
    if(MINGW)
      target_link_options("test-${s}" PRIVATE LINKER:--allow-multiple-definition)
    endif()
  endforeach()

  target_link_libraries(test-move-r PRIVATE test_move_r_instantiations)
  target_link_libraries(test-move-rb PRIVATE test_move_rb_instantiations move_rb move_rb_apm)

  foreach(s move-r move-rb data-structures edit-distance-matrix)
    set_target_properties("test-${s}" PROPERTIES INTERPROCEDURAL_OPTIMIZATION OFF)
  endforeach()
endif()

############################# silence the dependencies #############################

# disable the warnings of the external libraries
set(move_r_external_targets sparse_map libdeflate_static)

string_utils_mark_system(${move_r_external_targets})
string_utils_silence_warnings(${move_r_external_targets})
