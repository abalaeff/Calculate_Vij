#
# Alignment, roughly:
# 
# A1/D29 ~==~ D7/E35
# A33/B1 ~==~ B23/E3
#
# Decision:
# 
# 1) calculate same-strand couplings for nearest neighbors and next-nearest neighbors;
# 2) calculate cross-strand couplings for nearest neighbor plus or minus three 
#    (the helical geometry may result in funny distance interplays :)
# 


# Store the sequences for later use

{
  n_bases[NR] = NF; 
  for( i=1; i<=NF; i++ ) seq[NR, i] = $i;
}


# Same-helix couplings

{
 for( i=1; i<=NF-2; i++ ) {
  for( j=i+1; j<=i+2; j++ ) printf("%5s  %5s\n", $i,$j);
 }
 printf("%5s  %5s\n", $(NF-1),$NF);
}


# Cross-helix couplings

NR == 2 {
# Use helix1, the shorter of the two, for the running template)
 for( i=1; i<=n_bases[1]; i++ ) {

  j_0 = i+6; # the shift between the helices
  for( j=j_0-3; j<=j_0+3; j++ ) {

    if( j<=0 || j>n_bases[2] ) continue;
    printf("%5s  %5s\n", seq[1, i], seq[2, j]);

  }
 }  
}

