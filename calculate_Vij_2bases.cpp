//
//  Usage:
//      calculate_Vij_2bases <base1> <base2>
//

#include <stdio.h>
#include <fstream.h>
#include <iostream.h>
#include <stdlib.h>
#include <iomanip.h>
#include <math.h>
#include <cstring>

int read_matrix( char *, double *, int , char * );
int read_homo_vec( char *, double *, int );

#define NLogMatrixColumns 15

#define G 0
#define A 1
#define T 2
#define C 3

int Natoms[4] = {16,15,15,13}; // Number of atoms per base (G,A,T,C)
int Nbasefns[4] = {49,45,42,37}; // Number of basis functions per base (G,A,T,C)
int Nelectrons[4] = {56,50,48,42}; // Number of electrons per base (G,A,T,C)
int Norbitals[4] = {28,25,24,21}; // Number of orbitals per base (G,A,T,C)


main(int argc , char *argv[] )
{
  char basename1[10],basename2[10];
  char confname[30],logname[30],logname1[20],logname2[20],tline[500];
  char GATC[] = "GATC";
  char Fockline[] = "Final Fock Matrix";


  // DNA sequence parameters:
  int NofA=0, Nofe=0, NofO=0, NofB=0, N_base=2;
  int ibases[2];

  int i, j, k, m, ind1, ind2;
  double t;
  double *Fock;
  double *HOMOvec;
  int HOMOind1, HOMOind2;
  double V=0.0;

  // Get the base names (they determine the log file names and sequence parameters)
  // The base names are in the format $SEGCHAR$RESID_$BASE, e.g., A22_G (resid G 22 of ADNA segment)

//  if ( argc != 2 )
//    {
//      cout<<"Usage: calculate_Vij_2bases <base1> <base2>  "<<endl;
//      exit(0);
//    }

  sprintf (basename1, "%s", argv[1] );
  sprintf (basename2, "%s" ,argv[2] );

  // Process the sequence; compute the important sequence parameters

  ibases[0] = strchr(GATC,basename1[strlen(basename1)-1]) - GATC;
  ibases[1] = strchr(GATC,basename2[strlen(basename2)-1]) - GATC;

  NofA = Natoms[ibases[0]] + Natoms[ibases[1]];
  Nofe = Nelectrons[ibases[0]] + Nelectrons[ibases[1]];
  NofO = Norbitals[ibases[0]] + Norbitals[ibases[1]];
  NofB = Nbasefns[ibases[0]] + Nbasefns[ibases[1]];

  // Read the Fock Matrix from the log file ------------

  sprintf( logname, "%s_%s.log", basename1, basename2);
  Fock = (double *) calloc( NofB*NofB, sizeof(double) );
  read_matrix( logname, Fock, NofB, Fockline);


  // The main part:
  //  -- read the orbital vectors for the HOMOs of isolated bases
  //  -- compute the HOMO-HOMO coupling

  // Read the HOMO vectors:

  HOMOvec = (double *) calloc( NofB, sizeof(double) );

  sprintf( logname1, "%s.log", basename1); 
  sprintf( logname2, "%s.log", basename2); 

  HOMOind1 = 0;
  read_homo_vec( logname1, HOMOvec, ibases[0] );
  HOMOind2 = Nbasefns[ibases[0]];
  read_homo_vec( logname2, HOMOvec+HOMOind2, ibases[1] );

  // Compute V(HOMO_base1,HOMO_base2)

  for( k=0; k<Nbasefns[ibases[0]]; k++ ) {
  for( m=0; m<Nbasefns[ibases[1]]; m++ ) {
    ind1 = HOMOind1+k;
    ind2 = HOMOind2+m;
    V += HOMOvec[ind1] * HOMOvec[ind2] * Fock[ind1*NofB+ind2]; 
  }}

  printf("%s_%s  %10.3e  \n", basename1, basename2, V );

}


//---------------------------

int read_matrix( char *logname, double *Matrix, int Nlines, char *tag ) {

  char tline[500], *numb;
  int i,j,k,ind1,ind2;

  ifstream  logfile (logname);

  do
    logfile.getline (tline,290);
  while (strstr(tline,tag) == NULL);
  logfile.getline (tline,290);
  logfile.getline (tline,290);

  for( i=0; i<Nlines; i+=NLogMatrixColumns)  // the next block of NLogMatrixColumns columns
    {

      for( j=i; j<Nlines; j++) { // treat the block

	// get the next (non-empty) line
	logfile.getline (tline,290);
	while( strlen(tline) == 0 )  logfile.getline (tline,290);
	//	printf("%s\n", tline);

	// read off the numbers from the line;
	// assign them to the matrix elements and their
	// symmetric matrix elements ( Matrix[i][j] = Matrix[j][i])
	numb = tline+12;
	for( k=i; strlen(numb)>0; k++ ) {
	  ind1 = j*Nlines + k;
	  ind2 = k*Nlines + j;
	  sscanf(numb,"%8lf",Matrix+ind1);
	  Matrix[ind2] = Matrix[ind1];
	  numb += 8;
	}
      }

      // roll to the next block
      logfile.getline (tline,290);
      while( strlen(tline) == 0 )  logfile.getline (tline,290);
     
    }
  
  //  printf("\nAnd the result is:\n\n");
  //  for( i=0; i<Nlines; i++) {
  //  for( j=Nlines-NLogMatrixColumns; j<Nlines; j++) printf("%8.4f ", Matrix[i*Nlines+j]);
  //  printf("\n");
  //  

  logfile.close();

  return 0;
}


//---------------------------

int read_homo_vec( char *logname, double *HOMOvec, int base ) {

  int HOMO;
  int i, nline, ncol, N_basevecs;
  char tline[500];

  ifstream  logfile (logname);
  
  HOMO = Norbitals[base];

  ncol = HOMO % NLogMatrixColumns - 1;
  nline = HOMO / NLogMatrixColumns + 1;
  if( ncol == -1 ) {
    ncol = NLogMatrixColumns-1;
    nline--;
  }

  const char *c1= "eigvals(Ev)";
  i = 0;
  while( i<nline ) {
    do {
      logfile.getline (tline,290);
    } while( strstr(tline,c1) == NULL );
    i++;
  }

  logfile.getline (tline,290);
  logfile.getline (tline,290);
  logfile.getline (tline,290);

  N_basevecs = Nbasefns[base];
  for( i=0; i<N_basevecs; i++ ) {
    do {
      logfile.getline (tline,290);
    } while( strlen(tline) == 0 );

    sscanf( tline+12+8*ncol, "%8lf", HOMOvec+i );
  }
 
  logfile.close();

  return 0;
}

//---------------------------
