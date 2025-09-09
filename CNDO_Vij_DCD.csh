#!/bin/csh
#
# Usage:
#    CNDO_Vij_DCD.csh RUN_NAME PSFFILE DCDFILE IFRAME [DISTANCE_CTOF]

if ( $# < 4 ) then
  echo " Usage:"
  echo "   CNDO_Vij_DCD.csh RUN_NAME PSFFILE DCDFILE IFRAME [DISTANCE_CTOF]"
  exit
endif


# Set up the MD trajectory filenames and frame number

set RUNname = $1
set PSFname = $2
set DCDname = $3
set iframe = $4

if ( $# < 5 ) then
  set Rctof = 1000
else
  set Rctof = $5
endif


# Set up the dir and the TMP dir for this run

set master_dir = $cwd
set dir = $master_dir/CNDO/$RUNname
mkdir -p $dir $dir/Energy $dir/Vij

set tmpdir = /scratch/abalaeff/DX_Willie/$master_dir:t
mkdir -p $tmpdir
foreach prog ( get_DNA_all_bases.tcl xyz_to_cndo.awk cndo_fock calculate_Vij_2bases )
  cp -u $prog $tmpdir
end
foreach datafile ( Coupling_Map.dat Helix_Map.txt )
  cp -u $datafile $tmpdir
end
cp -uL $PSFname $DCDname $tmpdir
set PSFname = $PSFname:t
set DCDname = $DCDname:t

set tmp_rundir = $tmpdir/$iframe
mkdir -p $tmp_rundir

cd $tmp_rundir
foreach fl ( $PSFname $DCDname )
 ln -s $tmpdir/$fl .
end

#----------------------------------------
# The run itself:
#----------------------------------------

# Get the XYZ files for every base
set vmd = ~/bin/vmd
echo $PSFname $DCDname $iframe | $vmd -dispdev text -e $tmpdir/get_DNA_all_bases.tcl > vmd.out

#
# Part I:
# Compute the electronic structure of all the purine bases (saved as individual xyz files)
#

foreach basename ( `cat $tmpdir/Helix_Map.txt` )

#  set basename = $fl:r
  set fl = $basename.xyz

# Convert the XYZ file to DAT file (input to CNDO)
  gawk -v charge=0 -v mult=1 -f $tmpdir/xyz_to_cndo.awk $fl > $basename.dat

# Run CNDO!
  echo $basename | $tmpdir/cndo_fock >& $basename.cndo.out

  set i_conv = `grep TOTAL\ ENERGY $basename.cndo.out | wc -l`
  if ( ! $i_conv ) then
    echo "ERROR: CNDO calculations did not converge"
    echo ""
    cd ..
    mv $tmp_rundir $dir/$iframe
    exit
  endif
  
# Get the orbital energies from the CNDO log file
  grep eigvals $basename.log | awk 'BEGIN{printf("'$basename' ")}{$1="";printf("%s ",$0)}END{printf("\n")}' >> Energy.dat

# Clean up the unneeded CNDO outputs before the next run
  rm -rf $basename.{ci,mo,ple,sts,dat,cndo.out} For_beta.txt CON.txt

end

#
# Part II:
# Compute the electronic structure of every purine base couple listed in Coupling_Map.dat
# and use the electronic structure to calculate the coupling between the HOMOs of the bases
#

set base1_list = `gawk '{print $1}' $tmpdir/Coupling_Map.dat`
set base2_list = `gawk '{print $2}' $tmpdir/Coupling_Map.dat`

set i = 1
while( $i <= $#base1_list )

  set base1 = $base1_list[$i]
  set base2 = $base2_list[$i]
  set fl1 = $base1.xyz
  set fl2 = $base2.xyz

# Check whether the distance between the bases is below the cutoff value
# (i.e. if coupling needs to be calculated or just set to zero outright
#  without any calculations)

  set r_1 = `tail -n +3 $fl1 | grep -v H | gawk 'BEGIN{x=0;y=0;z=0}{x+=$2;y+=$3;z+=$4}END{print x/NR,y/NR,z/NR}'`
  set r_2 = `tail -n +3 $fl2 | grep -v H | gawk 'BEGIN{x=0;y=0;z=0}{x+=$2;y+=$3;z+=$4}END{print x/NR,y/NR,z/NR}'`
  echo $r_1 $r_2 $Rctof
  set r_dist = `echo $r_1 $r_2 | gawk '{x=$1-$4;y=$2-$5;z=$3-$6;d=x*x+y*y+z*z;print sqrt(d)}'`
  set in_ctof = `echo $r_1 $r_2 | gawk '{x=$1-$4;y=$2-$5;z=$3-$6;d=x*x+y*y+z*z;if( d<='$Rctof'*'$Rctof' ){print 1}else{print 0}}'`
  echo $in_ctof
  if ( ! $in_ctof ) then
    echo $base12 0.0 >> Vij.dat
    @ i++
    continue
  endif

# Merge the bases
  set base12 = $base1\_$base2
  set n_atom = `cat $fl1 $fl2 | wc -l | gawk '{print $1-4}'`
  set fl = $base12.xyz
  echo $n_atom > $fl
  echo ""     >> $fl
  tail -n +3 $fl1 >> $fl
  tail -n +3 $fl2 >> $fl

# Convert the XYZ file to DAT file (input to CNDO)
  gawk -v charge=0 -v mult=1 -f $tmpdir/xyz_to_cndo.awk $fl > $base12.dat

# Run CNDO!
  echo $base12 | $tmpdir/cndo_fock >& $base12.cndo.out

  set i_conv = `grep TOTAL\ ENERGY $base12.cndo.out | wc -l`
  if ( ! $i_conv ) then
    echo "ERROR: CNDO calculations did not converge"
    echo ""
    cd ..
    mv $tmp_rundir $dir/$iframe
    exit
  endif
  
# Calculate the electronic coupling between the HOMOs of the two bases
  echo `$tmpdir/calculate_Vij_2bases $base1 $base2` $r_dist >> Vij.dat
##  $tmpdir/calculate_Vij_2bases $base1 $base2 >> Vij.dat

# Clean up and move on to the next couple of bases
  rm -rf $base12.{ci,mo,ple,sts,dat,cndo.out,log} For_beta.txt CON.txt
  @ i++

end

# Move the results over to the main dir
mv Energy.dat $dir/Energy/$iframe.dat
mv Vij.dat    $dir/Vij/$iframe.dat

# Clean up the data and exit
cd ..
rm -rf $tmp_rundir

echo ""

