# Runs `ppmc --help` for ctest (the cli_help test in CMakeLists.txt) and requires that it exits
# with 0, prints the usage and names every option in it. A plain add_test cannot ask for all of
# that: once a PASS_REGULAR_EXPRESSION is set ctest ignores the exit code, and without one it
# cannot look for the text. The program's path comes in as -DPPMC=<path>.
execute_process(COMMAND "${PPMC}" --help RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "ppmc --help exited with ${status} instead of 0:\n${out}${err}")
endif()
if(NOT out MATCHES "Usage: ppmc \\[options\\]")
  message(FATAL_ERROR "ppmc --help did not print the usage:\n${out}${err}")
endif()
if(out MATCHES "Results")
  message(FATAL_ERROR "ppmc --help ran a simulation instead of stopping at the usage:\n${out}")
endif()
# Every option parseArgsOrThrow() accepts, each on a line of its own in the usage.
foreach(option --process --events --seed --sqrts --out --show --quiet --check-pdf --help
               --mmin --mmax --kt --ptmin --ymax)
  if(NOT out MATCHES "\n  ${option} ")
    message(FATAL_ERROR "ppmc --help does not list ${option}:\n${out}")
  endif()
endforeach()
