#
# Usage:
#  gawk -v charge=CHARGE -v mult=MULTIPLICITY -f xyz_to_cndo.awk $i.xyz > $i.dat
#

BEGIN {
  atom["H"] = 1;
  atom["N"] = 7;
  atom["O"] = 8;
  atom["C"] = 6;
  atom["P"] = 15;
}

NR == 1 {
  print FILENAME;
  print "HAMILT= INDO";
  print "STOP= CI";
  print "ROTINV= YES";
  print "BETA= INDO/S";
  print "POINTGRP= C1";
  print "EX_FROM= 60";
  print "MAX_CI= 60"; 
  print "CHARGE= " charge;
  print "MULT_CI= " mult;
  print "MAX_ITS= 500";
  print "RESTART= AUTO";
  print "";
}

NR >= 3 {
  gsub(/[0-9]/,"",$1);
  gsub("'","",$1);
  printf("%7.3f%10.3f%10.3f%8d\n", $2, $3, $4, atom[substr($1,1,1)]);
}
