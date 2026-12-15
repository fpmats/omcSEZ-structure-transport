#!/bin/bash -l

#This script runs the turbomole program define to prepare for a qsub run.

echo "Preparing for an SCC qsub run on a coord file:" > summary.txt

#load turbomole, needed before programs can be accessed
module use ${MODULE_PATH}
module load turbomole/7.7.1
echo "system name detected:" >> summary.txt
sysname >> summary.txt

define 1> define.out 2> define.err <<EODEFINEIN

Neutral Closed shell PBE0-D3  def2-SVP RI-J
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
sed -i '/$scfconv/ a $maxcor\ \ \ 10000\ MiB\ \ per_core' control
sed -i '/$scfconv/ a $ricore\ \ \ \ \ \ 10000' control
sed -i '/$scfconv/ a $scfiterlimit\ \ \ \ \ \ \ 700' control
sed -i '/$scfconv/ a $denconv\ \ \ 1.d-7' control

echo "Job Done" >> summary.txt
