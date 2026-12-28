# Golden-output regression tests: `ctest` (or `make test`) from the build dir.
add_executable(vcf2bcf1 tools/vcf2bcf1.c)
add_executable(sam2bam tools/sam2bam.c)
foreach(t vcf2bcf1 sam2bam)
  target_include_directories(${t} PRIVATE "${PROJECT_SOURCE_DIR}/utils")
  target_link_libraries(${t} dngutils ZLIB::ZLIB m)
endforeach()

set(DNG_TEST_CASES
  usage
  dnm_auto_trio dnm_XS_trio dnm_XD_trio dnm_auto_pair
  dnm_auto_both_params dnm_auto_trio_novcf
  phaser phaser_small_window)
if(NOT _bb_ok)
  list(APPEND DNG_TEST_CASES bb_paired_disabled)
endif()

foreach(c ${DNG_TEST_CASES})
  add_test(NAME ${c}
    COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/run_case.sh"
            $<TARGET_FILE:denovogear-bb> $<TARGET_FILE:vcf2bcf1> $<TARGET_FILE:sam2bam> ${c})
endforeach()
