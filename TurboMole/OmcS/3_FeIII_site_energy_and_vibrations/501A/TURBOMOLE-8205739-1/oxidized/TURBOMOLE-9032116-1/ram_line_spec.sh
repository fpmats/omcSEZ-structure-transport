#!/bin/bash

### Variables
# Number of atoms in the system. There will be 3N vibrational modes
NUM_ATOMS=$((111*3))
lines=$((NUM_ATOMS+5))

# Emptying file
echo " " > ramspectrum

# Get info from control file
grep -A $lines "raman spectrum" control | tail -n +7 | awk '{print $3, $7, $8}' > ramspectrum
# Edit translational and rotational modes
sed -i 's/- /0 0 /' ramspectrum
# Change D to e so numpy can read the data in
sed -i 's/D/e/g' ramspectrum

