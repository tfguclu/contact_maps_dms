# MuMi scheme, step 2 (build), = autopsf_batch.tcl of midstlab/MuMi_scheme: autopsf with CHARMM36 topologies,
# solvate with a 10 A water layer, autoionize to 0.15 M KCl. Changed only to read a list of system directories
# (one system per directory, so parallel VMD processes never share temporary files).
# Usage: vmd -dispdev text -e mumi_build.tcl -args LISTFILE TOPPAR_DIR
package require autopsf
package require solvate
package require autoionize
set listfile [lindex $argv 0]
set toppar [lindex $argv 1]
set fp [open $listfile r]; set dirs [split [string trim [read $fp]] "\n"]; close $fp
set root [pwd]
foreach dir $dirs {
  cd $dir
  set filewhext [file tail $dir]
  if {![file exists ${filewhext}_autopsf_wb_ionized.psf]} {
    mol new ${filewhext}.pdb
    set strmolid [molinfo top]
    if {[catch {autopsf -mol $strmolid -top [list $toppar/top_all36_lipid.rtf $toppar/top_all36_prot.rtf]} err]} {
      puts "MUMI_BUILD: $filewhext autopsf failed: $err"; resetpsf; mol delete all; cd $root; continue
    }
    # Each system is wrapped in catch so one failure does not end the rest of this list. solvate in VMD 2.0b1 can
    # abort on its own post-check ("Found 1 water atoms near the solute"); retry once with the solute-water
    # boundary raised from the 2.4 A default to 2.6 A (box, -t 10 layer and everything else unchanged).
    set ok 0
    foreach b {2.4 2.6} {
      if {[catch {solvate ${filewhext}_autopsf.psf ${filewhext}_autopsf.pdb -t 10 -b $b -o ${filewhext}_autopsf_wb} err]} {
        puts "MUMI_BUILD: $filewhext solvate failed with -b $b: $err"; resetpsf; mol delete all
      } else { set ok 1; if {$b != 2.4} {puts "MUMI_BUILD: $filewhext solvated with -b $b"}; break }
    }
    if {$ok && [catch {autoionize -psf ${filewhext}_autopsf_wb.psf -pdb ${filewhext}_autopsf_wb.pdb -o ${filewhext}_autopsf_wb_ionized -seg ION -sc 0.15 -cation POT -anion CLA -from 5 -between 5} err]} {
      puts "MUMI_BUILD: $filewhext autoionize failed: $err"
    }
    resetpsf
    mol delete all
  }
  cd $root
}
quit
