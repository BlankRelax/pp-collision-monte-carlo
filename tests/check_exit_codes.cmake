# Runs ppmc for ctest (the cli_exit_codes test in CMakeLists.txt) and requires that its exit status
# tells a failed run from a finished one, which is all a script running the program has to go by:
# 1 for a refused option, for an --out that cannot be a directory and for a run whose CSV files
# cannot be written, and 0 for a run that drew a warning but ran; and that every message goes to
# the error stream, not into the printout. No other test can see this: once a
# PASS_REGULAR_EXPRESSION is set ctest ignores the exit status and reads the two streams as one, so
# only the 0 of --help was checked (tests/check_help.cmake). The program's path comes in as
# -DPPMC=<path>, and the runs write under -DOUT=<dir>, which is cleared first.
if(NOT PPMC OR NOT OUT)
  message(FATAL_ERROR "usage: cmake -DPPMC=<ppmc> -DOUT=<dir> -P check_exit_codes.cmake")
endif()

# Runs ppmc with the options that follow and requires the exit status `expected`; that `on_stderr`
# appears on the error stream and nowhere in the printout; and that the printout matches `printed`
# and does not match `not_printed`. Any of the three patterns may be empty.
function(expect_run expected on_stderr printed not_printed)
  execute_process(COMMAND "${PPMC}" ${ARGN} RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
  list(JOIN ARGN " " command)
  if(NOT status EQUAL expected)
    message(FATAL_ERROR "ppmc ${command} exited with ${status}, expected ${expected}:\n${out}${err}")
  endif()
  if(on_stderr AND NOT err MATCHES "${on_stderr}")
    message(FATAL_ERROR "ppmc ${command} did not report '${on_stderr}' on the error stream:\n${out}${err}")
  endif()
  if(on_stderr AND out MATCHES "${on_stderr}")
    message(FATAL_ERROR "ppmc ${command} put '${on_stderr}' in the printout instead of on the error stream:\n${out}")
  endif()
  if(printed AND NOT out MATCHES "${printed}")
    message(FATAL_ERROR "ppmc ${command} did not print '${printed}':\n${out}${err}")
  endif()
  if(not_printed AND out MATCHES "${not_printed}")
    message(FATAL_ERROR "ppmc ${command} printed '${not_printed}':\n${out}${err}")
  endif()
endfunction()

file(REMOVE_RECURSE "${OUT}")

# A refused option: the reason on the error stream, no run, status 1.
expect_run(1 "--events must be positive" "" "Results" --events 0)
# An --out that cannot be a directory (here this script): refused before any event is generated.
expect_run(1 "cannot create output directory" "" "Results"
           --events 100 --quiet --show 0 --out "${CMAKE_CURRENT_LIST_FILE}")
# A run whose first CSV file cannot be written, because a directory stands where it would go: the
# results are printed first, so they are not lost, then the file is reported, the closing line
# does not claim that the histograms were written, and the status is 1.
file(MAKE_DIRECTORY "${OUT}/clash/dy_mass.csv")
expect_run(1 "cannot open .*dy_mass.csv" "Results" "Histograms written"
           --events 100 --quiet --show 0 --out "${OUT}/clash")
# A warning is not an error: an option of the other process is reported on the error stream and
# the run completes with status 0.
expect_run(0 "warning: --kt is a Drell-Yan option" "Histograms written" ""
           --process dijet --kt 5 --events 100 --quiet --show 0 --out "${OUT}/warned")
