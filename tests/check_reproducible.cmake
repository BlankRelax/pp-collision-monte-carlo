# Runs ppmc for ctest (the cli_reproducible tests in CMakeLists.txt) twice with one seed and once
# with another, and requires that the same seed gives the same results byte for byte, the printout
# (bar the run time) and every CSV file, and that the other seed changes every one of them. The
# README promises that a seed fixes the events, and nothing else checks it end to end, nor that
# --seed is used at all. The CSV files must also be exactly the ones section 5 of the README
# names for the process, seven for Drell-Yan and four for dijets, which nothing else pins: the
# other tests look only at the printout, and the plotting step of the CI workflow counts the
# PNGs without naming them. The program's path comes in as -DPPMC=<path>, the process as
# -DPROCESS=<dy|dijet>, and the runs write under -DOUT=<dir>, which is cleared first.
if(NOT PPMC OR NOT PROCESS OR NOT OUT)
  message(FATAL_ERROR "usage: cmake -DPPMC=<ppmc> -DPROCESS=<dy|dijet> -DOUT=<dir> -P check_reproducible.cmake")
endif()

function(run_ppmc seed dir)
  file(REMOVE_RECURSE "${dir}")
  execute_process(COMMAND "${PPMC}" --process ${PROCESS} --events 2000 --seed ${seed} --show 2 --quiet --out "${dir}"
                  RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "ppmc --process ${PROCESS} --seed ${seed} exited with ${status}:\n${out}${err}")
  endif()
  # The run time and the output directory are the only lines allowed to differ between two
  # runs of the same seed.
  string(REGEX REPLACE " Run time +: [^\n]*\n" "" out "${out}")
  string(REGEX REPLACE "Histograms written to [^\n]*\n" "" out "${out}")
  file(WRITE "${dir}/stdout.txt" "${out}")
endfunction()

run_ppmc(7 "${OUT}/seed7")
run_ppmc(7 "${OUT}/seed7_again")
run_ppmc(8 "${OUT}/seed8")

# The run must have written the printout and exactly the CSV files the README names, no more.
if(PROCESS STREQUAL "dy")
  set(expected dy_mass dy_rapidity dy_ptZ dy_muon_pt dy_muon_eta dy_costheta dy_afb_mass)
else()
  set(expected dijet_pt dijet_mass dijet_rapidity dijet_chi)
endif()
list(TRANSFORM expected APPEND .csv)
list(APPEND expected stdout.txt)
list(SORT expected)
file(GLOB files RELATIVE "${OUT}/seed7" "${OUT}/seed7/*")
list(SORT files)
if(NOT files STREQUAL expected)
  message(FATAL_ERROR "expected ppmc --process ${PROCESS} to write ${expected} in ${OUT}/seed7, found: ${files}")
endif()
foreach(file ${files})
  execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files "${OUT}/seed7/${file}" "${OUT}/seed7_again/${file}"
                  RESULT_VARIABLE differs OUTPUT_QUIET ERROR_QUIET)
  if(differs)
    message(FATAL_ERROR "two runs with --seed 7 differ in ${file}")
  endif()
  execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files "${OUT}/seed7/${file}" "${OUT}/seed8/${file}"
                  RESULT_VARIABLE differs OUTPUT_QUIET ERROR_QUIET)
  if(NOT differs)
    message(FATAL_ERROR "--seed 8 gave the same ${file} as --seed 7")
  endif()
endforeach()
