## Getting functional group subsystems from  XYZ file from a pdb file

# History

This code was initially used for extracting the heme group from a fixed
OmcS peptide PDB file; it is being extended to functional groups specified
by their residue number.

Extracting the Amide backbone is best done with a completely different script.

# Requirements

This code was compiled with the GNU fortran compiler `gfortran` 11.2
The program `make` is also required.

No external libraries are required.

# Compilation

Use the `Makefile` with the command `make`

One module file for types is used, but should be statically
linked in the binary.

# Documentation

The source code and `--help` option when calling the program are
intended to be self documenting.
