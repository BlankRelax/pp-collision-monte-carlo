# Runs the default run of each process for ctest (the cli_readme_record test in CMakeLists.txt) and
# requires the header and the first event record that section 5 of the README shows, line by line
# and digit for digit: the Drell-Yan header (the process, the energy, the events and seed, the mass
# window and the kick), then Event 0, a d dbar pair of 90.80 GeV at x1 = 0.04578 and x2 = 0.001066
# with the weight 1.289e+03 pb, its four particles and the momentum balance the kick leaves; and
# the dijet header with its cuts. cli_show_event_dy pins the record's layout and the cli_readme
# tests the results, so the numbers of the record, the first thing a reader compares with a
# terminal of their own, and the two headers were pinned nowhere: a change of the random stream,
# of the order of the draws or of the boost would have left the README showing an event the
# program no longer prints. The seed fixes the events on every platform and the physics agrees to
# rounding, so the printed digits agree everywhere. The program's path comes in as -DPPMC=<path>,
# and the runs write under -DOUT=<dir>.
if(NOT PPMC OR NOT OUT)
  message(FATAL_ERROR "usage: cmake -DPPMC=<ppmc> -DOUT=<dir> -P check_readme_record.cmake")
endif()

# Runs ppmc with the options that follow and requires `text` in its printout, word for word (the
# line break is \r\n on Windows, so the printout's are made \n first).
function(expect_printout text)
  execute_process(COMMAND "${PPMC}" --quiet --out "${OUT}" ${ARGN} RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
  list(JOIN ARGN " " command)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "ppmc ${command} exited with ${status}:\n${out}${err}")
  endif()
  string(REPLACE "\r\n" "\n" out "${out}")
  string(FIND "${out}" "${text}" at)
  if(at EQUAL -1)
    message(FATAL_ERROR "ppmc ${command} did not print what section 5 of the README shows:\n${text}\nThe printout:\n${out}")
  endif()
endfunction()

# The header and the first event of the default run, as section 5 shows them.
expect_printout([=[
 Process : Drell-Yan  pp -> gamma*/Z -> mu+ mu-
 sqrt(s) : 13000 GeV
 Events  : 200000   (seed 12345)
 Cuts    : 60 < M(mu mu) < 120 GeV
 kT kick : 2 GeV   (toy sideways momentum of the pair, Gaussian in kx and ky)

--- First few events (lab frame, GeV) ---
  Event 0:  d dbar -> gamma*/Z -> mu mu
    weight = 1.289e+03 pb,  x1 = 0.04578,  x2 = 0.001066,  Q = 90.80 GeV
    name  status             E        px        py         pz       pT       y
    d     in            297.60      0.00      0.00     297.60     0.00
    dbar  in              6.93      0.00      0.00      -6.93     0.00
    mu-   out           169.81    -40.33    -20.57     163.66    45.27    2.00
    mu+   out           134.72     40.15     20.12     127.01    44.91    1.76
    momentum balance (in - out): (-0.004, 0.181, 0.447, -0.004)
    (non-zero because of the toy kT kick; the rest of the proton, not simulated, recoils)
]=] --show 1)

# The header of the default dijet run: its cuts in place of the mass window and the kick.
expect_printout([=[
 Process : QCD dijets  pp -> 2 partons
 sqrt(s) : 13000 GeV
 Events  : 200000   (seed 12345)
 Cuts    : pT > 50 GeV, |y| < 4.5
]=] --process dijet --show 0)
