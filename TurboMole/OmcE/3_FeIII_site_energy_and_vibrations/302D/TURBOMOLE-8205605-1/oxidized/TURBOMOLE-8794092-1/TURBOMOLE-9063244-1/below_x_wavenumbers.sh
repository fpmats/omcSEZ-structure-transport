### Once at least ridft and rdgrad have been run can this script be executed
# Ran by doing "bash below_x_wavenumber.sh"


### Variables
# Number of atoms in the system. There will be 3N vibrational modes
NUM_ATOMS=111
# Temperature related to the magnitude of distortion along a mode in Kelvin
TEMPERATURE=298.15
# Wavenumber cut off in inverse centimeters
WCUT=222



### Loading Turbomole
module load turbomole/7.7.1



### Doing things
# Looping over 3*NUM_ATOMS vibrational modes (check vibspectrum file)
for (( i=1; i<=$((3*$NUM_ATOMS)); i++ ))
do
	WAVENUMBER=$(awk ' { print $1, $3}' vibspectrum | grep -m 1 "$i " | awk '{print $2}')
	if (( $(echo "$WAVENUMBER < $WCUT" | bc -l) )); then
		# Making directory with the name being the wavenumbers for the vibrational mode	
		awk ' { print $1, $3}' vibspectrum | grep -m 1 "$i " | awk '{print $2}' | sed 's/-/minus_/' |  xargs mkdir -p
		wait
		# Changing into this new directory
		cd "$(awk ' { print $1, $3}' vibspectrum | grep -m 1 "$i " | awk '{print $2}' | sed 's/-/minus_/')"
		wait
		# Copying everything in cwd to the newly made (sub)directories
		mkdir -p ./positive/ ./negative/
		wait
		cp ../* ./positive 2> /dev/null
		wait
		cp ../* ./negative 2> /dev/null
		wait
		## Generating things in both positive and negative directories
		cd ./positive/
		wait
		# Generating structure of mode $i and temperature $TEMPERATURE which is stored in control under "$newcoord"
		printf "${i}\n${TEMPERATURE}\n" | screwer > screwer.out
		wait
		# Getting out of that directory
		cd ../negative/
		wait
		# Repeat for negative
		printf "${i}\n-${TEMPERATURE}\n" | screwer > screwer.out
		wait
		# Restarting to original working directory
		cd ../../
		wait
	fi
done
# Many waits are thrown in but not tested to see impact.

