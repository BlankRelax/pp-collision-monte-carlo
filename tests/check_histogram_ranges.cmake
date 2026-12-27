# Runs ppmc for ctest (the cli_histogram_ranges test in CMakeLists.txt) and requires that the
# Drell-Yan histograms span the ranges section 6 of the README promises: the mass plots the window
# itself; the muon pT plot 0 to M_max/2 + 5K, where K is the width of the kick --kt, and at least
# 0-75 GeV; the pT(mu mu) plot 0 to 5K and at least 0-5 GeV; the pair's rapidity plot its kinematic
# limit ln(sqrt(s)/M_min), rounded up and at least 6, and the muon eta plot 2 more. Each range is
# read back from the CSV file, the lower edge of its first bin and the upper edge of its last.
# Only the rapidity plot of one window was checked before, through the text histogram; the floors
# and the kick's part in the two pT ranges were not. The dijet plots follow the cuts: the parton
# pT plot runs from --ptmin to 8 times it, the dijet mass plot from twice the cut to 20 times it,
# the rapidity plot to +-ymax and the chi plot from 1 to 30. The program's path comes in as
# -DPPMC=<path>, and the runs write under -DOUT=<dir>.
if(NOT PPMC OR NOT OUT)
  message(FATAL_ERROR "usage: cmake -DPPMC=<ppmc> -DOUT=<dir> -P check_histogram_ranges.cmake")
endif()

# Runs 1,000 events with the given options (Drell-Yan unless they name --process dijet), writing
# the CSV files to ${OUT}/${dir}.
function(run_ppmc dir)
  file(REMOVE_RECURSE "${OUT}/${dir}")
  execute_process(COMMAND "${PPMC}" --events 1000 --quiet --show 0 --out "${OUT}/${dir}" ${ARGN}
                  RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "ppmc ${ARGN} exited with ${status}:\n${out}${err}")
  endif()
endfunction()

# Requires the histogram ${OUT}/${dir}/${file}.csv to run from lo to hi: the x_low of its first
# row and the x_high of its last, after the three '#' lines and the column header.
function(expect_range dir file lo hi)
  file(STRINGS "${OUT}/${dir}/${file}.csv" lines)
  list(GET lines 4 first)
  list(GET lines -1 last)
  string(REPLACE "," ";" first "${first}")
  string(REPLACE "," ";" last "${last}")
  list(GET first 0 x_low)
  list(GET last 1 x_high)
  if(NOT x_low EQUAL lo OR NOT x_high EQUAL hi)
    message(FATAL_ERROR "${dir}: ${file} spans ${x_low} to ${x_high}, expected ${lo} to ${hi}")
  endif()
endfunction()

# A wide window with a strong kick, every range above its floor: pT(mu) to 200/2 + 5 * 4 = 120 GeV,
# pT(mu mu) to 5 * 4 = 20 GeV, the rapidity to ln(13000 / 20) = 6.5, rounded up to 7, and eta to 9.
run_ppmc(wide --mmin 20 --mmax 200 --kt 4)
expect_range(wide dy_mass 20 200)
expect_range(wide dy_afb_mass 20 200)
expect_range(wide dy_muon_pt 0 120)
expect_range(wide dy_ptZ 0 20)
expect_range(wide dy_rapidity -7 7)
expect_range(wide dy_muon_eta -9 9)
expect_range(wide dy_costheta -1 1)
# The default window without the kick, every range at its floor: 120/2 + 0 = 60 GeV is raised to
# 75, 5 * 0 = 0 to 5 GeV, and ln(13000 / 60) = 5.4 to 6, with eta at 8.
run_ppmc(floors --kt 0)
expect_range(floors dy_mass 60 120)
expect_range(floors dy_muon_pt 0 75)
expect_range(floors dy_ptZ 0 5)
expect_range(floors dy_rapidity -6 6)
expect_range(floors dy_muon_eta -8 8)
# The dijet plots at a cut of 100 GeV and |y| < 3: pT from 100 to 800 GeV, the mass from 200 GeV,
# the lightest pair two partons above the cut can make, to 2000 GeV, the rapidity to +-3 and chi to 30.
run_ppmc(jets --process dijet --ptmin 100 --ymax 3)
expect_range(jets dijet_pt 100 800)
expect_range(jets dijet_mass 200 2000)
expect_range(jets dijet_rapidity -3 3)
expect_range(jets dijet_chi 1 30)
