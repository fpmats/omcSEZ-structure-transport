#!/bin/bash -l

#This script runs to prepare for a qsub run, from a geo_optimized calculation
# THAT IS CLOSED SHELL

echo "Preparing for an SCC qsub run on a Turbomole directory:" > summary.txt

#load turbomole, needed before programs can be accessed
module use ${MODULE_PATH}
module load turbomole/7.7.1
echo "system name detected:" >> summary.txt
sysname >> summary.txt

sed -i 's/Fe(II)/ironII/g' control
sed -i '/$denconv/ a $pop mulliken mo 215-217' control
sed -i '/$disp3/ a $coupled\ states\ all' control
sed -i '/$disp3/ a $do_etf' control
sed -i '/$disp3/ a $nacme\ pseudo' control
sed -i '/$disp3/ a $exopt\ 3' control
sed -i '/$disp3/ a \ a\ \ \ \ \ \ \ \ \ \ \ 7' control
sed -i '/$disp3/ a $soes' control
sed -i '/$disp3/ a $scfinstab\ rpas' control
sed -i '/$disp3/ a $beta\ shells' control
sed -i '/$disp3/ a $alpha\ shells' control
sed -i '/$disp3/ a $uhfmo_beta\ \ \ \ file=beta' control
sed -i '/$disp3/ a $uhfmo_alpha\ \ \ file=alpha' control
sed -i '/$alpha\ shells/ a \ a\ \ \ \ \ \ \ 1-217\ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ (\ 1\ )' control
sed -i '/$beta\ shells/ a \ a\ \ \ \ \ \ \ 1-217\ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ (\ 1\ )' control
echo '$uhfmo_alpha   expanded   format(4d20.14)' > alpha
echo '$uhfmo_beta   expanded   format(4d20.14)' > beta

echo "Job Done" >> summary.txt
