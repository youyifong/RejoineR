#!/bin/bash

mkdir -p logs

for (( i =1; i<=3; i++)); do

  sbatch  --wrap="R --no-save --no-restore < testGlmmTMB.R --args $i" --output=logs/sim_%i.out

done

