cmake_minimum_required(VERSION 3.10)
project(denovogear-bb C CXX)

set(PROJ_NAME "denovogear-bb")
set(PROJ_VERSION "0.5.2-bb")

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()

# Optional pieces -----------------------------------------------------------
# bb_paired (the beta-binomial tumor/normal caller) fits alpha/beta in R through
# RInside/Rcpp, so it needs R. Without it the classic DNG modes still build.
set(WITH_BB_PAIRED AUTO CACHE STRING "Build the bb_paired mode (needs R, Rcpp, RInside): AUTO, ON or OFF")
set_property(CACHE WITH_BB_PAIRED PROPERTY STRINGS AUTO ON OFF)
# bb_paired runs mpileup through bam_mpileup() from a modified samtools-0.1.18
# (samtools-0.1.18-denovogearbb-mod/libbam.a) that is not part of this repo.
set(SAMTOOLS_MOD_LIB "" CACHE FILEPATH
    "Path to the modified samtools libbam.a providing bam_mpileup() (optional)")
set(BBFIT_R_SCRIPT "" CACHE FILEPATH
    "Path to BBFit.R (defines bbFit(k, n)); default is the original 2013 lab path")

add_definitions(-DHAVE_CONFIG_H
  "-DPACKAGE_STRING=\"${PROJ_NAME} ${PROJ_VERSION}\"")

if(CMAKE_COMPILER_IS_GNUCC)
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Wall")
endif()
if(CMAKE_COMPILER_IS_GNUCXX)
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall")
endif()

find_package(ZLIB REQUIRED)
find_package(Threads)

add_subdirectory(newmat)
add_subdirectory(utils)

set(DNG_SOURCES
  denovogear.cc
  snpLike.cc indelLike.cc pairLike.cc
  makeLookup.cc
  phaser.cc
  pedParser.cc
  bcf2Qcall.cc bcf2Paired.cc
  DNGCaller.cc
)

# Locate R / Rcpp / RInside via Rscript ------------------------------------
set(_bb_ok OFF)
if(NOT WITH_BB_PAIRED STREQUAL "OFF")
  find_program(RSCRIPT_EXECUTABLE Rscript)
  if(RSCRIPT_EXECUTABLE)
    execute_process(COMMAND ${RSCRIPT_EXECUTABLE} -e "cat(R.home('include'))"
                    OUTPUT_VARIABLE R_INCLUDE_DIR ERROR_QUIET)
    execute_process(COMMAND ${RSCRIPT_EXECUTABLE} -e "cat(R.home('lib'))"
                    OUTPUT_VARIABLE R_LIB_DIR ERROR_QUIET)
    execute_process(COMMAND ${RSCRIPT_EXECUTABLE} -e "cat(system.file(package='Rcpp'))"
                    OUTPUT_VARIABLE RCPP_DIR ERROR_QUIET)
    execute_process(COMMAND ${RSCRIPT_EXECUTABLE} -e "cat(system.file(package='RInside'))"
                    OUTPUT_VARIABLE RINSIDE_DIR ERROR_QUIET)
    find_library(R_LIBRARY R HINTS ${R_LIB_DIR})
    find_library(RINSIDE_LIBRARY RInside HINTS ${RINSIDE_DIR}/lib)
    if(R_INCLUDE_DIR AND R_LIBRARY AND RCPP_DIR AND RINSIDE_DIR AND RINSIDE_LIBRARY)
      set(_bb_ok ON)
    endif()
  endif()
  if(NOT _bb_ok AND WITH_BB_PAIRED STREQUAL "ON")
    message(FATAL_ERROR "WITH_BB_PAIRED=ON but R/Rcpp/RInside were not found "
      "(install r-base-dev r-cran-rcpp r-cran-rinside)")
  endif()
endif()

if(_bb_ok)
  message(STATUS "bb_paired: enabled (R ${R_LIBRARY}, RInside ${RINSIDE_LIBRARY})")
  list(APPEND DNG_SOURCES BBPaired.cc AlphaBeta.cc rinside.BBFit.cc)
  if(SAMTOOLS_MOD_LIB)
    message(STATUS "bb_paired: linking bam_mpileup from ${SAMTOOLS_MOD_LIB}")
  else()
    message(STATUS "bb_paired: SAMTOOLS_MOD_LIB not set, bam_mpileup is a stub "
      "(run with --skip_mpileup true and precomputed mpileup files)")
    list(APPEND DNG_SOURCES bam_mpileup_stub.c)
  endif()
else()
  message(STATUS "bb_paired: disabled (R/RInside not found or WITH_BB_PAIRED=OFF)")
endif()

add_executable(denovogear-bb ${DNG_SOURCES})
target_include_directories(denovogear-bb BEFORE PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/utils" "${CMAKE_CURRENT_SOURCE_DIR}/newmat")
target_link_libraries(denovogear-bb newmat dngutils ZLIB::ZLIB m)
if(Threads_FOUND)
  target_link_libraries(denovogear-bb Threads::Threads)
endif()

if(_bb_ok)
  target_compile_definitions(denovogear-bb PRIVATE DNG_WITH_BB_PAIRED)
  if(BBFIT_R_SCRIPT)
    target_compile_definitions(denovogear-bb PRIVATE "BBFIT_R_SCRIPT=\"${BBFIT_R_SCRIPT}\"")
  endif()
  target_include_directories(denovogear-bb PRIVATE
    ${R_INCLUDE_DIR} ${RCPP_DIR}/include ${RINSIDE_DIR}/include)
  if(SAMTOOLS_MOD_LIB)
    target_link_libraries(denovogear-bb ${SAMTOOLS_MOD_LIB})
  endif()
  target_link_libraries(denovogear-bb ${RINSIDE_LIBRARY} ${R_LIBRARY})
endif()

install(TARGETS denovogear-bb RUNTIME DESTINATION bin)

option(BUILD_TESTING "Build the golden-output regression tests" ON)
if(BUILD_TESTING)
  enable_testing()
  add_subdirectory(tests)
endif()
