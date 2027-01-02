cmake_minimum_required(VERSION 3.14)
project(ppmc VERSION 1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

# -Wshadow is not part of -Wall -Wextra, but MSVC's /W4 reports a local that hides
# another (C4456); asking GCC and Clang for it too keeps the three compilers in step.
if(MSVC)
  add_compile_options(/W4)
else()
  add_compile_options(-Wall -Wextra -Wpedantic -Wshadow)
endif()

# The physics, as a library shared by the program and the tests.
add_library(ppmc_core
  src/PDF.cpp
  src/DrellYan.cpp
  src/QCDDijet.cpp
  src/Histogram.cpp)
target_include_directories(ppmc_core PUBLIC include)

# The command-line event generator.
add_executable(ppmc src/main.cpp)
target_link_libraries(ppmc PRIVATE ppmc_core)
# GCC 8 keeps std::filesystem in a separate library (GCC 9 folded it into libstdc++).
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
  target_link_libraries(ppmc PRIVATE stdc++fs)
endif()

# Physics self-tests: run with `ctest` from the build directory.
enable_testing()
add_executable(test_physics tests/test_physics.cpp)
target_link_libraries(test_physics PRIVATE ppmc_core)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9)
  target_link_libraries(test_physics PRIVATE stdc++fs) # the CSV test writes to the temporary directory
endif()
add_test(NAME physics COMMAND test_physics)

# An --out path that cannot be a directory (here an existing file) must be reported
# before any events are generated, not crash the program after the run.
add_test(NAME cli_bad_output_dir COMMAND ppmc --out ${CMAKE_CURRENT_SOURCE_DIR}/CMakeLists.txt)
set_tests_properties(cli_bad_output_dir PROPERTIES
  PASS_REGULAR_EXPRESSION "cannot create output directory"
  FAIL_REGULAR_EXPRESSION "Results")

# A --ptmin where the one-loop alpha_s(pT) is no longer small (it diverges at the Landau
# pole) must be refused, not turned into an absurd cross section.
add_test(NAME cli_ptmin_too_low COMMAND ppmc --process dijet --ptmin 0.05)
set_tests_properties(cli_ptmin_too_low PROPERTIES
  PASS_REGULAR_EXPRESSION "--ptmin must be at least"
  FAIL_REGULAR_EXPRESSION "Results")

# A pair of muons weighs at least twice the muon mass, 0.2113 GeV: a mass window below that
# holds only events that cannot happen and must be refused, not given a cross section.
add_test(NAME cli_mmin_below_muon_pair COMMAND ppmc --mmin 0.1 --mmax 0.2)
set_tests_properties(cli_mmin_below_muon_pair PROPERTIES
  PASS_REGULAR_EXPRESSION "--mmin must be at least 0.211317 GeV"
  FAIL_REGULAR_EXPRESSION "Results")

# Command-line validation: a negative --show and an option without its value are errors
# reported through the normal path, --events accepts exponent form, --check-pdf runs
# without the run options, and an option of the other process draws a warning.
add_test(NAME cli_show_negative COMMAND ppmc --show -1)
set_tests_properties(cli_show_negative PROPERTIES
  PASS_REGULAR_EXPRESSION "--show must not be negative"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_missing_value COMMAND ppmc --out)
set_tests_properties(cli_missing_value PROPERTIES
  PASS_REGULAR_EXPRESSION "missing value for --out"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_events_exponent COMMAND ppmc --events 1e3 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
# The values that the number parsing must refuse rather than quietly bend: a seed with a minus
# sign (std::stoull would wrap it to 2^64 - 1 and run), an event count that is not a whole
# number (truncated otherwise), one beyond 2^63 (undefined behaviour in the conversion) and
# one of 0 (every cross section would be 0/0); and a misspelt option or process.
add_test(NAME cli_seed_negative COMMAND ppmc --seed -1)
set_tests_properties(cli_seed_negative PROPERTIES
  PASS_REGULAR_EXPRESSION "invalid value '-1' for --seed"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_events_fraction COMMAND ppmc --events 2.5)
set_tests_properties(cli_events_fraction PROPERTIES
  PASS_REGULAR_EXPRESSION "invalid value '2.5' for --events"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_events_too_many COMMAND ppmc --events 1e19)
set_tests_properties(cli_events_too_many PROPERTIES
  PASS_REGULAR_EXPRESSION "invalid value '1e19' for --events"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_events_zero COMMAND ppmc --events 0)
set_tests_properties(cli_events_zero PROPERTIES
  PASS_REGULAR_EXPRESSION "--events must be positive"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_unknown_option COMMAND ppmc --event 10)
set_tests_properties(cli_unknown_option PROPERTIES
  PASS_REGULAR_EXPRESSION "unknown option --event"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_unknown_process COMMAND ppmc --process wz)
set_tests_properties(cli_unknown_process PROPERTIES
  PASS_REGULAR_EXPRESSION "unknown process 'wz'"
  FAIL_REGULAR_EXPRESSION "Results")
# The other values the run options refuse: a --sqrts of 0, a mass window that is upside down or
# reaches --sqrts (no pair heavier than the collision exists), a negative --kt, a --ptmin of half
# --sqrts or more (two such partons would outweigh the beams) and a --ymax of 0.
add_test(NAME cli_sqrts_zero COMMAND ppmc --sqrts 0)
set_tests_properties(cli_sqrts_zero PROPERTIES
  PASS_REGULAR_EXPRESSION "--sqrts must be positive"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_mass_window_upside_down COMMAND ppmc --mmin 100 --mmax 50)
set_tests_properties(cli_mass_window_upside_down PROPERTIES
  PASS_REGULAR_EXPRESSION "need 0 < --mmin < --mmax < --sqrts"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_mass_window_at_sqrts COMMAND ppmc --mmax 13000)
set_tests_properties(cli_mass_window_at_sqrts PROPERTIES
  PASS_REGULAR_EXPRESSION "need 0 < --mmin < --mmax < --sqrts"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_kt_negative COMMAND ppmc --kt -1)
set_tests_properties(cli_kt_negative PROPERTIES
  PASS_REGULAR_EXPRESSION "--kt must not be negative"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_ptmin_half_sqrts COMMAND ppmc --process dijet --ptmin 6500)
set_tests_properties(cli_ptmin_half_sqrts PROPERTIES
  PASS_REGULAR_EXPRESSION "need 2\\*--ptmin < --sqrts"
  FAIL_REGULAR_EXPRESSION "Results")
add_test(NAME cli_ymax_zero COMMAND ppmc --process dijet --ymax 0)
set_tests_properties(cli_ymax_zero PROPERTIES
  PASS_REGULAR_EXPRESSION "--ymax must be positive"
  FAIL_REGULAR_EXPRESSION "Results")
# --help must print the usage, naming every option, and exit with 0, so that a script can tell
# it from an error. The exit code is ignored once a PASS_REGULAR_EXPRESSION is set, so a CMake
# script runs the program and checks both (tests/check_help.cmake).
add_test(NAME cli_help COMMAND ${CMAKE_COMMAND} -DPPMC=$<TARGET_FILE:ppmc> -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_help.cmake)
set_tests_properties(cli_events_exponent PROPERTIES PASS_REGULAR_EXPRESSION "Events  : 1000 ")
# --check-pdf must print the sum rules and momentum fractions section 4 of the README quotes, to the
# four decimals shown: 2 net up quarks, 1 net down quark, no net strangeness and 100 % of the
# momentum, the u and d rows (valence and sea together) at 25.7 % and 12.6 %, 3.5 % for each of ubar,
# dbar, s and sbar and 47.7 % for the gluon. The integrals are fixed by the shape constants, and
# the physics test checks them to 1e-6, so the digits are the same on every platform.
add_test(NAME cli_check_pdf_only COMMAND ppmc --check-pdf --mmin 200)
set_tests_properties(cli_check_pdf_only PROPERTIES
  PASS_REGULAR_EXPRESSION "PDF sum rules.*\\(u - ubar\\) dx = 2\\.0000 .*\\(d - dbar\\) dx = 1\\.0000 .*\\(s - sbar\\) dx = 0\\.0000 .* u : 0\\.2572.* d : 0\\.1259.* ubar : 0\\.0350.* dbar : 0\\.0350.* s : 0\\.0350.* sbar : 0\\.0350.* g : 0\\.4769.* total : 1\\.0000 "
  FAIL_REGULAR_EXPRESSION "need 0 <")
add_test(NAME cli_ignored_option COMMAND ppmc --process dijet --kt 5 --events 1e3 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_ignored_option PROPERTIES
  PASS_REGULAR_EXPRESSION "warning: --kt is a Drell-Yan option and is ignored for --process dijet")
# An ignored option must stay ignored: a dijet run with a mass window that is not a valid
# histogram range (the Drell-Yan checks do not run for dijets) must still complete.
add_test(NAME cli_dijet_ignores_mass_window COMMAND ppmc --process dijet --mmin 100 --mmax 50 --events 1e3 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_dijet_ignores_mass_window PROPERTIES PASS_REGULAR_EXPRESSION "Histograms written")

# Just above the dijet threshold no event lands inside the phase space; the summary must
# say so instead of printing the weight efficiency 0/0 as nan. The rapidities are drawn only
# as far as a parton above --ptmin can go, so the threshold must be close: with --ptmin
# 49.99 0.5 % of the points land inside, with 49.9999999 none of 100,000.
add_test(NAME cli_no_event_in_phase_space COMMAND ppmc --process dijet --sqrts 100 --ptmin 49.9999999 --events 1e3 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_no_event_in_phase_space PROPERTIES
  PASS_REGULAR_EXPRESSION "Weight efficiency <w>/max: none, no event fell inside the phase space")

# The dimuon rapidity plot must reach the kinematic limit of the lightest pair in the window,
# |y| = ln(sqrt(s) / M) = 8.09 for 4 GeV at 13 TeV, rounded up to 9, not stop at the default 6.
add_test(NAME cli_dy_rapidity_range COMMAND ppmc --mmin 4 --mmax 12 --events 1e3 --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_dy_rapidity_range PROPERTIES PASS_REGULAR_EXPRESSION " -9\\.00 \\| ")

# The ranges of all the Drell-Yan plots, as section 6 of the README promises them (the muon pT
# plot to M_max/2 + 5K and at least 75 GeV, the pT(mu mu) plot to 5K and at least 5 GeV, the
# rapidity plot to its kinematic limit and at least 6, the muon eta plot 2 more), are read back
# from the CSV files by tests/check_histogram_ranges.cmake: for a wide window with a strong kick,
# and for the default window without one, where every range sits at its floor. The dijet plots
# follow the cuts (the parton pT plot from --ptmin to 8 times it, the mass plot from 2 to 20 times
# it, the rapidity plot to +-ymax, chi from 1 to 30), checked at --ptmin 100 --ymax 3.
add_test(NAME cli_histogram_ranges
         COMMAND ${CMAKE_COMMAND} -DPPMC=$<TARGET_FILE:ppmc> -DOUT=${CMAKE_CURRENT_BINARY_DIR}/histogram_ranges
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_histogram_ranges.cmake)

# The event printout (--show) runs in no other test: they all pass --show 0 or stop before the
# first event. The first event of each process must come out as section 5 of the README shows
# it, line by line: the subprocess, the weight line, the column header, the two incoming
# partons with their four-momentum and pT, the two outgoing particles with their rapidity as
# well, and the momentum balance. A Drell-Yan event carries the toy kT kick and says so; a
# dijet event balances exactly and must not. (The line break is \r\n on Windows.)
set(event_record_lines
  "    weight = [0-9.]+e[-+][0-9]+ pb,  x1 = [0-9.]+(e-[0-9]+)?,  x2 = [0-9.]+(e-[0-9]+)?,  Q = [0-9.]+ GeV"
  "    name  status +E +px +py +pz +pT +y"
  "    [a-z]+ +in +[-0-9.]+ +[-0-9.]+ +[-0-9.]+ +[-0-9.]+ +[0-9.]+"
  "    [a-z]+ +in +[-0-9.]+ +[-0-9.]+ +[-0-9.]+ +[-0-9.]+ +[0-9.]+"
  "    [a-z+-]+ +out +[-0-9.]+ +[-0-9.]+ +[-0-9.]+ +[-0-9.]+ +[0-9.]+ +[-0-9.]+"
  "    [a-z+-]+ +out +[-0-9.]+ +[-0-9.]+ +[-0-9.]+ +[-0-9.]+ +[0-9.]+ +[-0-9.]+"
  "    momentum balance \\(in - out\\): \\([-0-9.]+, [-0-9.]+, [-0-9.]+, [-0-9.]+\\)")
string(JOIN "\r?\n" event_record "  Event [0-9]+:  CHANNEL" ${event_record_lines})
string(REPLACE "CHANNEL" "[a-z]+ [a-z]+ -> gamma\\*/Z -> mu mu" dy_event_record "${event_record}")
string(REPLACE "CHANNEL" "[a-z' ]+ -> [a-z' ]+" dijet_event_record "${event_record}")
add_test(NAME cli_show_event_dy COMMAND ppmc --events 10 --show 1 --quiet --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_show_event_dy PROPERTIES
  PASS_REGULAR_EXPRESSION "${dy_event_record}\r?\n    \\(non-zero because of the toy kT kick")
add_test(NAME cli_show_event_dijet COMMAND ppmc --process dijet --events 10 --show 1 --quiet --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_show_event_dijet PROPERTIES
  PASS_REGULAR_EXPRESSION "${dijet_event_record}"
  FAIL_REGULAR_EXPRESSION "toy kT kick")
# --show prints the first N events that fell inside the phase space, each numbered by its place in
# the run: a point outside it has weight 0 and no particles to show. Of 20 dijet events above a 6 TeV
# cut only events 0 and 3 land inside (10 % of the points), so asking for 10 must print exactly those
# two records, and no "Event 1" or "Event 2". Nothing checked --show for more than one event, nor
# what becomes of the points outside.
add_test(NAME cli_show_inside_phase_space COMMAND ppmc --process dijet --ptmin 6000 --events 20 --show 10 --quiet --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_show_inside_phase_space PROPERTIES
  PASS_REGULAR_EXPRESSION "  Event 0:  .*  Event 3:  .* Points inside phase space: 10 %"
  FAIL_REGULAR_EXPRESSION "Event 1:;Event 2:")

# The README promises that a seed fixes the events, so that a run can be repeated, and no test
# checked it end to end, nor that --seed changes anything: tests/check_reproducible.cmake runs
# each process twice with one seed and once with another, and requires the printout (bar the
# run time) and every CSV file to be byte-identical for the first pair and different for the
# second.
foreach(process dy dijet)
  add_test(NAME cli_reproducible_${process}
           COMMAND ${CMAKE_COMMAND} -DPPMC=$<TARGET_FILE:ppmc> -DPROCESS=${process}
                   -DOUT=${CMAKE_CURRENT_BINARY_DIR}/reproducible_${process}
                   -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_reproducible.cmake)
endforeach()

# The numbers the README quotes must be the program's: the default run's results in section 5
# (the cross section, the part a detector sees, the acceptance, A_FB and the Run 2 event
# counts), the default dijet run's (its cross section, in microbarns, and every one of its
# eight shares with its error, largest first) and the toy columns of the comparison
# table in section 8 (66 < M < 116 GeV at 13 and 7 TeV, and the shares of the two leading
# dijet subprocesses, each with the error that follows from its sums of weights and squared
# weights), along with both default runs' points inside the phase space and weight
# efficiency, the two lines on the sampling that section 5 explains and nothing else read. The
# seed fixes the events on every platform and the physics agrees to rounding, so the printed
# digits agree everywhere. The runs pass --quiet and --show 0, so no text histogram (whose
# title line carries "[y = ") and no event record may appear: nothing else checked that
# either option does anything.
add_test(NAME cli_readme_default_dy COMMAND ppmc --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_readme_default_dy PROPERTIES
  PASS_REGULAR_EXPRESSION " kT kick : 2 GeV .* Total cross section     : 1\\.067 \\+- 0\\.0015 nb.* Seen by a detector      : 430 \\+- 1\\.5 pb .* Detector acceptance     : 40\\.3 \\+- 0\\.1 %.* A_FB = 0\\.0709 \\+- 0\\.0026.*: 1\\.493e\\+08 muon pairs, 6\\.020e\\+07 of them seen.* Points inside phase space: 100 %.* Weight efficiency <w>/max: 0\\.4023 "
  FAIL_REGULAR_EXPRESSION "First few events;\\[y = ")
add_test(NAME cli_readme_atlas_window_13tev COMMAND ppmc --mmin 66 --mmax 116 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_readme_atlas_window_13tev PROPERTIES
  PASS_REGULAR_EXPRESSION "Total cross section     : 1\\.052 \\+- 0\\.0015 nb.* Seen by a detector      : 426 \\+- 1\\.5 pb "
  FAIL_REGULAR_EXPRESSION "First few events;\\[y = ")
add_test(NAME cli_readme_atlas_window_7tev COMMAND ppmc --mmin 66 --mmax 116 --sqrts 7000 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_readme_atlas_window_7tev PROPERTIES
  PASS_REGULAR_EXPRESSION "Total cross section     : 601\\.5 \\+- 0\\.88 pb"
  FAIL_REGULAR_EXPRESSION "First few events;\\[y = ")
set(dijet_share_lines
  " Share of the cross section by subprocess:"
  "     gg -> gg              54\\.1 \\+- 0\\.1 %"
  "     qg -> qg              38\\.0 \\+- 0\\.1 %"
  "     qq' -> qq'             3\\.9 \\+- 0\\.05 %"
  "     gg -> q qbar           1\\.6 \\+- 0\\.04 %"
  "     qq -> qq               1\\.1 \\+- 0\\.03 %"
  "     q qbar -> q qbar       1\\.0 \\+- 0\\.03 %"
  "     q qbar -> gg           0\\.1 \\+- 0\\.01 %"
  "     q qbar -> q' qbar'     0\\.1 \\+- 0\\.008 %"
  " Points inside phase space: 96\\.83 %")
string(JOIN "\r?\n" dijet_shares ${dijet_share_lines})
add_test(NAME cli_readme_default_dijet COMMAND ppmc --process dijet --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_readme_default_dijet PROPERTIES
  PASS_REGULAR_EXPRESSION "Total cross section     : 11\\.09 \\+- 0\\.021 ub \\(microbarn\\)\r?\n${dijet_shares}\r?\n Weight efficiency <w>/max: 0\\.2904 "
  FAIL_REGULAR_EXPRESSION "First few events;\\[y = ")
# The headers of both default runs and the first event of the Drell-Yan one, as section 5 shows
# them, line by line and digit for digit (tests/check_readme_record.cmake): cli_show_event_dy pins
# the record's layout and the tests above the results, but the record's numbers, the first thing a
# reader compares with a terminal of their own, and the two headers were pinned nowhere.
add_test(NAME cli_readme_record
         COMMAND ${CMAKE_COMMAND} -DPPMC=$<TARGET_FILE:ppmc> -DOUT=${CMAKE_CURRENT_BINARY_DIR}/cli_output
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_readme_record.cmake)
# The two things to try in section 6 that promise a result: at the Run 3 energy of 13.6 TeV the
# Z rate rises 4 % above the default run's 1.067 nb, to 1.109 nb, and above a pT cut of 500 GeV
# qg -> qg, at 46.6 %, overtakes gg -> gg, at 40.6 %, so the list of shares, largest first, must
# open with those two in that order. Nothing checked either claim before.
add_test(NAME cli_readme_run3_energy COMMAND ppmc --sqrts 13600 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_readme_run3_energy PROPERTIES
  PASS_REGULAR_EXPRESSION "Total cross section     : 1\\.109 \\+- 0\\.0015 nb"
  FAIL_REGULAR_EXPRESSION "First few events;\\[y = ")
add_test(NAME cli_readme_high_pt_jets COMMAND ppmc --process dijet --ptmin 500 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_readme_high_pt_jets PROPERTIES
  PASS_REGULAR_EXPRESSION " Share of the cross section by subprocess:\r?\n     qg -> qg +46\\.6 \\+- 0\\.2 %\r?\n     gg -> gg +40\\.6 \\+- 0\\.2 %"
  FAIL_REGULAR_EXPRESSION "First few events;\\[y = ")

# The two ends of the unit ladder, which the runs above do not reach: jets above the lowest cut,
# 5 GeV, are an 18 mb process (a quarter of all inelastic pp collisions, section 4) and a 1-5 TeV
# muon pair an 8.5 fb one, printed in millibarns and femtobarns. The printout read 1.831e+04 ub
# and 0.008548 pb while microbarns and picobarns were the largest and smallest unit it knew.
add_test(NAME cli_readme_millibarn COMMAND ppmc --process dijet --ptmin 5 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_readme_millibarn PROPERTIES
  PASS_REGULAR_EXPRESSION "Total cross section     : 18\\.31 \\+- 0\\.021 mb \\(millibarn\\)")
add_test(NAME cli_readme_femtobarn COMMAND ppmc --mmin 1000 --mmax 5000 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_readme_femtobarn PROPERTIES
  PASS_REGULAR_EXPRESSION "Total cross section     : 8\\.548 \\+- 0\\.02 fb.* Seen by a detector      : 7\\.348 \\+- 0\\.019 fb ")

# The header of a Drell-Yan run names the width of the toy kick, which moves the muons and so
# shapes the muon plots and the fiducial numbers: 2 GeV in the default run (pinned above with its
# results) and "off" with --kt 0. Before, it was the one setting that bore on the results and
# went unnamed.
add_test(NAME cli_kick_off COMMAND ppmc --kt 0 --events 100 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/cli_output)
set_tests_properties(cli_kick_off PROPERTIES PASS_REGULAR_EXPRESSION " kT kick : off")

# The exit status, which is all a script running ppmc has to go by, and which none of the tests
# above can see: once a PASS_REGULAR_EXPRESSION is set ctest ignores it and reads the printout and
# the error stream as one, so only the 0 of --help was checked (cli_help). tests/check_exit_codes.cmake
# requires 1 from a refused option, from an --out that cannot be a directory and from a run whose
# CSV files cannot be written (a directory stands where the first would go; the results are printed
# first, so they are not lost), 0 from a run that only drew a warning, and every message on the
# error stream rather than in the printout.
add_test(NAME cli_exit_codes
         COMMAND ${CMAKE_COMMAND} -DPPMC=$<TARGET_FILE:ppmc> -DOUT=${CMAKE_CURRENT_BINARY_DIR}/exit_codes
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_exit_codes.cmake)

# The CSV values themselves, which no test read before: tests/check_normalisation.py runs 2,000
# events of each process and requires that every plot whose range holds all the events integrates
# (sum of value x bin width) to the cross section the printout reports, to the four digits printed,
# twice it where both muons or both partons are entered; that its errors add up in quadrature to
# the printout's statistical error (to a factor between 2 and 4 for the two-entry plots, which put
# both values in one bin as one entry, and exactly 4 for the muon pT plot with --kt 0, when both
# muons always share a bin); and that the asymmetry file stays within +-1 and averages, with the
# cross section of each bin from the mass plot, to the A_FB printed. A histogram scaled by N twice
# or not at all, filled once instead of once per muon, an error column scaled like the weights or
# an asymmetry of the wrong sign would otherwise reach every plot unnoticed. The script needs
# Python, which the CI workflow installs for the plots; without it the test is left out, with a note.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  add_test(NAME cli_csv_normalisation
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_normalisation.py
                   $<TARGET_FILE:ppmc> ${CMAKE_CURRENT_BINARY_DIR}/normalisation)
else()
  message(STATUS "Python was not found: the cli_csv_normalisation and cli_plot tests are left out")
endif()

# End-to-end smoke runs: each process generates 2,000 events and must get as far
# as writing its CSV files into smoke_out/, which the CI workflow then feeds to
# scripts/plot.py (.github/workflows/ci.yml).
add_test(NAME cli_smoke_dy COMMAND ppmc --events 2000 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/smoke_out)
set_tests_properties(cli_smoke_dy PROPERTIES PASS_REGULAR_EXPRESSION "Histograms written")
add_test(NAME cli_smoke_dijet COMMAND ppmc --process dijet --events 2000 --quiet --show 0 --out ${CMAKE_CURRENT_BINARY_DIR}/smoke_out)
set_tests_properties(cli_smoke_dijet PROPERTIES PASS_REGULAR_EXPRESSION "Histograms written")

# scripts/plot.py itself, when matplotlib is there: tests/check_plot.cmake runs 2,000 events of each
# process (Drell-Yan in a 20-200 GeV window, so that the asymmetry file has bins with events on one
# side only and bins with none, which the script must draw with their error bars and leave out, without
# a warning), puts a CSV file that is not a histogram beside theirs, and requires the eleven PNGs,
# named after the histograms, in a directory of their own, and the stray file passed over with a word
# about it, as section 5 promises. The CI workflow counts the PNGs of the smoke runs after ctest, so a
# local build could pass every test and fail the plot step, and nothing put a stray file in the
# script's way. Without matplotlib the test is left out, with a note.
if(Python3_FOUND)
  execute_process(COMMAND ${Python3_EXECUTABLE} -c "import matplotlib" RESULT_VARIABLE no_matplotlib OUTPUT_QUIET ERROR_QUIET)
  if(no_matplotlib)
    message(STATUS "matplotlib was not found: the cli_plot test is left out")
  else()
    add_test(NAME cli_plot
             COMMAND ${CMAKE_COMMAND} -DPPMC=$<TARGET_FILE:ppmc> -DPYTHON=${Python3_EXECUTABLE}
                     -DPLOT=${CMAKE_CURRENT_SOURCE_DIR}/scripts/plot.py -DOUT=${CMAKE_CURRENT_BINARY_DIR}/plot
                     -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_plot.cmake)
  endif()
endif()
