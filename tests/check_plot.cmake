# Runs ppmc and scripts/plot.py for ctest (the cli_plot test in CMakeLists.txt) and requires that
# the script turns the CSV histograms of a 2,000-event run of each process into PNG files, the
# eleven that section 5 of the README names, each after its CSV file, written to the second
# directory the script takes; and that a CSV file in the directory that is not a ppmc histogram is
# passed over with a word about it and no PNG, as section 5 promises. The CI workflow feeds the
# smoke runs' CSV files to the script and counts the PNGs, but nothing ran the script under ctest,
# so a local build could pass every test and fail the plot step, and nothing put a stray file in
# its way. The program's path comes in as -DPPMC=<path>, the interpreter's as -DPYTHON=<path>, the
# script's as -DPLOT=<path>, and the runs write under -DOUT=<dir>, which is cleared first.
if(NOT PPMC OR NOT PYTHON OR NOT PLOT OR NOT OUT)
  message(FATAL_ERROR "usage: cmake -DPPMC=<ppmc> -DPYTHON=<python> -DPLOT=<plot.py> -DOUT=<dir> -P check_plot.cmake")
endif()

file(REMOVE_RECURSE "${OUT}")
foreach(process dy dijet)
  execute_process(COMMAND "${PPMC}" --process ${process} --events 2000 --quiet --show 0 --out "${OUT}/csv"
                  RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "ppmc --process ${process} exited with ${status}:\n${out}${err}")
  endif()
endforeach()
# A CSV file of another kind in the same directory, such as a reader's own notes on the runs.
file(WRITE "${OUT}/csv/notes.csv" "run,events\ndefault,2000\n")

execute_process(COMMAND "${PYTHON}" "${PLOT}" "${OUT}/csv" "${OUT}/png"
                RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "plot.py exited with ${status}:\n${out}${err}")
endif()
if(NOT out MATCHES "skipping [^\n]*notes\\.csv: not a ppmc histogram")
  message(FATAL_ERROR "plot.py did not say that it passed over notes.csv:\n${out}${err}")
endif()

# Exactly the eleven PNGs, one for each histogram section 5 names, and none for the stray file.
set(expected dy_mass dy_rapidity dy_ptZ dy_muon_pt dy_muon_eta dy_costheta dy_afb_mass
             dijet_pt dijet_mass dijet_rapidity dijet_chi)
list(TRANSFORM expected APPEND .png)
list(SORT expected)
file(GLOB files RELATIVE "${OUT}/png" "${OUT}/png/*")
list(SORT files)
if(NOT files STREQUAL expected)
  message(FATAL_ERROR "expected plot.py to write ${expected} in ${OUT}/png, found: ${files}")
endif()
