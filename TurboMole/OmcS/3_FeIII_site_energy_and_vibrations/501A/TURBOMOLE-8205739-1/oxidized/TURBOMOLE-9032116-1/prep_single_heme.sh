#!/bin/bash -l

#This script runs to prepare for a qsub run, from only a single coord file
# THAT IS CLOSED SHELL

echo "Preparing for an SCC qsub run on a Turbomole directory:" > summary.txt

#load turbomole, needed before programs can be accessed
module use ${MODULE_PATH}
module load turbomole/7.7.1
echo "system name detected:" >> summary.txt
sysname >> summary.txt

define 1> define.out 2> define.err <<EODEFINEIN

ironII
a coord
*
no
b all def2-SVP
*
eht

0
y
dft
func pbe0
grid 4
on
*
ri
on
*
dsp
on
*
q
EODEFINEIN
cat define.err >> summary.txt
# modifications for better thresholds
sed -i '/$scfiterlimit/d' control
sed -i '/$ricore/d' control
sed -i '/$maxcor/d' control
sed -i 's/automatic=.1/automatic=.01/g' control
sed -i '/gridsize/ a \ \ \ weight\ derivatives\ \ \ on' control
sed -i '/$scfconv/ a $pop mulliken mo 215-217' control
sed -i '/$scfconv/ a $maxcor\ \ \ 8000\ MiB\ \ per_core' control
sed -i '/$scfconv/ a $ricore\ \ \ \ \ \ 8000' control
sed -i '/$scfconv/ a $scfiterlimit\ \ \ \ \ \ \ 700' control
sed -i '/$scfconv/ a $denconv\ \ \ 1.d-7' control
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
