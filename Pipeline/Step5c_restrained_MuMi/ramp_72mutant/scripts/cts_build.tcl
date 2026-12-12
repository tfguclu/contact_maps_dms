# Step 2 (build), identical settings to the MuMi scheme's autopsf_batch: autopsf with the CHARMM36 topologies,
# solvate with a 10 A water layer, autoionize to 0.15 M KCl. Reads a list of system directories so parallel
# VMD processes never share temporary files.
# Usage: vmd -dispdev text -e cts_build.tcl -args LISTFILE TOPPAR_DIR
package require autopsf
package require solvate
package require autoionize
set listfile [lindex $argv 0]
set toppar [lindex $argv 1]
set fp [open $listfile r]; set dirs [split [string trim [read $fp]] "\n"]; close $fp
set root [pwd]
foreach dir $dirs {
  cd $dir
  set s [file tail $dir]
  if {![file exists ${s}_autopsf_wb_ionized.psf]} {
    mol new ${s}.pdb
    set strmolid [molinfo top]
    if {[catch {autopsf -mol $strmolid -top [list $toppar/top_all36_lipid.rtf $toppar/top_all36_prot.rtf]} err]} {
      puts "CTS_BUILD: $s autopsf failed: $err"; resetpsf; mol delete all; cd $root; continue
    }
    # solvate in VMD 2.0b1 can abort on its own post-check; retry once with the solute-water boundary at 2.6 A
    set ok 0
    foreach b {2.4 2.6} {
      if {[catch {solvate ${s}_autopsf.psf ${s}_autopsf.pdb -t 10 -b $b -o ${s}_autopsf_wb} err]} {
        puts "CTS_BUILD: $s solvate failed with -b $b: $err"; resetpsf; mol delete all
      } else { set ok 1; if {$b != 2.4} {puts "CTS_BUILD: $s solvated with -b $b"}; break }
    }
    if {$ok && [catch {autoionize -psf ${s}_autopsf_wb.psf -pdb ${s}_autopsf_wb.pdb -o ${s}_autopsf_wb_ionized -seg ION -sc 0.15 -cation POT -anion CLA -from 5 -between 5} err]} {
      puts "CTS_BUILD: $s autoionize failed: $err"
    }
    resetpsf
    mol delete all
  }
  cd $root
}
quit
