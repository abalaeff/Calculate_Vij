# Calculate_Vij
These scripts calculate the electronic coupling between selected pairs of nucleobases for every frame of an MD simulation of a nucleic acid segment.

1.dqs : The queueing script, executes the main script (below) for a selected range of frames

CNDO_Vij_DCD.csh : The UNIX script that organizes a repeated run of the Quantum Mechanical programs CNDO and calculate_Vij_2bases in order to calculate the nucleobase energies and electronic couplings for a given frame of a DCD trajectory. Manages the data flow, format conversion, etc.

calculate_Vij_2bases.cpp : calculates the electronic coupling between top orbitals of two nucleobases based on the combination of individual-base and couple-of-bases CNDO calculation.

xyz_to_cndo.awk : an auxiliary awk script, converts an XYZ file to a format required for a CNDO run

Coupling_Map.dat: contains the list of nucleobase couples for which the coupling is to be calculated; the map is produced by the Awk script Coupling_Map.awk.
