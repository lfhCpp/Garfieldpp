# Sentaurus Visual script: export the trapping rates of electrons and holes
# on a regular grid, for import into a Garfield++ ComponentGrid using
# LoadElectronAttachment / LoadHoleAttachment.
#
# This is an alternative to reading the .dat file with ComponentTcad2d, which
# is what cce.C does. Use it if the solution is only available as a .tdr, or
# if the rest of the field map is already being handled by a ComponentGrid.
#
# Two things are easy to get wrong here.
#
# 1. Trap density times capture cross-section is an inverse mean free path
#    along the carrier's trajectory, not along its drift path. The capture
#    *rate* is N * sigma * v_thermal. Garfield++ reads a negative attachment
#    coefficient as a rate in 1/ns and a positive one as an inverse drift
#    length in 1/cm, so the rate is written out with a minus sign.
#
# 2. Sentaurus defines TrapOccupation as the probability that the trap is
#    occupied by an electron for acceptors, and by a hole for donors. An
#    acceptor therefore captures an electron when it is empty, with a rate
#    proportional to (1 - f), and a hole when it is full, proportional to f;
#    for a donor it is the other way round.

load_file simulation_des.tdr
create_plot -name plot0 -dataset simulation_des

set fluence 1e15
set temperature 241.5

# Thermal velocity sqrt(3 k T / m*) [cm/ns], with the conductivity effective
# masses of silicon (0.2594 and 0.39 in units of the electron mass).
set kB 8.617343e-5
set mc 0.510998910e6
set c0 29.9792458
set vthE [expr {sqrt(3.0 * $kB * $temperature / (0.2594 * $mc)) * $c0}]
set vthH [expr {sqrt(3.0 * $kB * $temperature / (0.39 * $mc)) * $c0}]

# Defects, in the same order as in the device command file. The introduction
# rate [1/cm] is multiplied by the fluence to give the concentration.
#            name                       type  eta      eXsec    hXsec
set traps { {"TrapOccupation_0(Ac,Le)"  Ac    0.75     5e-15    1e-14}
            {"TrapOccupation_1(Ac,Le)"  Ac    36.0     1e-16    1e-16}
            {"TrapOccupation_2(Do,Le)"  Do    4.0      2e-14    1e-14} }

set fo [open "Attachment.txt" "w"]
puts $fo "# x [um]  y [um]  eAttachment [1/ns]  hAttachment [1/ns]"
puts $fo "# Negative values flag a rate per unit time (not per unit length)."

for {set w 0.5} {$w < [expr {5.0 * 55.0}]} {set w [expr {$w + 0.5}]} {
  for {set h 0.5} {$h < 200.0} {set h [expr {$h + 0.5}]} {
    set rateE 0.0
    set rateH 0.0
    foreach trap $traps {
      set field [lindex $trap 0]
      set type  [lindex $trap 1]
      set conc  [expr {[lindex $trap 2] * $fluence}]
      set xsecE [lindex $trap 3]
      set xsecH [lindex $trap 4]
      set f [probe_field -coord "$w $h 0" -field $field]
      if {$type eq "Ac"} {
        # f is the probability of being occupied by an electron.
        set rateE [expr {$rateE + (1.0 - $f) * $xsecE * $conc * $vthE}]
        set rateH [expr {$rateH + $f * $xsecH * $conc * $vthH}]
      } else {
        # f is the probability of being occupied by a hole.
        set rateE [expr {$rateE + $f * $xsecE * $conc * $vthE}]
        set rateH [expr {$rateH + (1.0 - $f) * $xsecH * $conc * $vthH}]
      }
    }
    puts $fo "$w $h [expr {-$rateE}] [expr {-$rateH}]"
  }
}
close $fo
exit

# On the Garfield++ side:
#
#   ComponentGrid att;
#   att.SetMesh(549, 399, 1, 0.5e-4, 274.5e-4, 0.5e-4, 199.5e-4, -1., 1.);
#   att.LoadElectronAttachment("Attachment.txt", "xy", 2, 1.e-4);
#   att.LoadHoleAttachment("Attachment.txt", "xy", 3, 1.e-4);
#
# Note that probe_field returns zero inside a contact, so the rows next to
# the implants and next to the back plane are not meaningful; a carrier
# there falls back on the attachment coefficient of the medium.
