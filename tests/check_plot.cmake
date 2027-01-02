# Runs ppmc and scripts/plot.py for ctest (the cli_plot test in CMakeLists.txt) and requires that
# the script turns the CSV histograms of a 2,000-event run of each process into PNG files, the
# eleven that section 5 of the README names, each after its CSV file, written to the second
# directory the script takes; and that a CSV file in the directory that is not a ppmc histogram is
# passed over with a word about it and no PNG, as section 5 promises. The Drell-Yan run takes a
# 20-200 GeV window: with 2,000 events its asymmetry file then has bins whose events all fell on
# one side, +-1 with the error 2/n, and bins with no events, 0 +- 0, which the script must draw
# with their error bars and leave out, as section 5 says, without a warning on the error stream
# (the test makes sure the file holds both kinds). The CI workflow feeds the smoke runs' CSV files
# to the script and counts the PNGs, but nothing ran the script under ctest, so a local build
# could pass every test and fail the plot step, and nothing put a stray file in its way. The
# program's path comes in as -DPPMC=<path>, the interpreter's as -DPYTHON=<path>, the script's as
# -DPLOT=<path>, and the runs write under -DOUT=<dir>, which is cleared first.
if(NOT PPMC OR NOT PYTHON OR NOT PLOT OR NOT OUT)
  message(FATAL_ERROR "usage: cmake -DPPMC=<ppmc> -DPYTHON=<python> -DPLOT=<plot.py> -DOUT=<dir> -P check_plot.cmake")
endif()

file(REMOVE_RECURSE "${OUT}")
set(dy_options --mmin 20 --mmax 200)
set(dijet_options)
foreach(process dy dijet)
  execute_process(COMMAND "${PPMC}" --process ${process} ${${process}_options} --events 2000 --quiet --show 0 --out "${OUT}/csv"
                  RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "ppmc --process ${process} ${${process}_options} exited with ${status}:\n${out}${err}")
  endif()
endforeach()
# The asymmetry file must hold both kinds of bin the script has to cope with: one with no events,
# 0,0, and one with events on one side only, +-1 with an error above 0 (9 and 4 of the 30 here).
file(STRINGS "${OUT}/csv/dy_afb_mass.csv" afb_rows REGEX "^[-0-9.e+]+,")
set(empty_bins "${afb_rows}")
list(FILTER empty_bins INCLUDE REGEX ",0,0$")
set(one_sided_bins "${afb_rows}")
list(FILTER one_sided_bins INCLUDE REGEX "^[^,]*,[^,]*,-?1,")
list(FILTER one_sided_bins EXCLUDE REGEX ",0$")
list(LENGTH empty_bins n_empty)
list(LENGTH one_sided_bins n_one_sided)
if(n_empty EQUAL 0 OR n_one_sided EQUAL 0)
  message(FATAL_ERROR "dy_afb_mass.csv of the 20-200 GeV run was to hold bins with no events and bins with events on one side only, found ${n_empty} and ${n_one_sided}:\n${afb_rows}")
endif()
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
# No warning on the error stream, such as matplotlib's about a value it cannot draw. (A note of
# its own, that it is building its font cache, is not one.)
if(err MATCHES "Warning|Error|Traceback")
  message(FATAL_ERROR "plot.py warned or failed on the error stream:\n${err}")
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
