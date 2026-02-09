#!/bin/bash

# ml R/4.4.2-gfbf-2024a

mkdir -p logs

for (( i =1; i<=1000; i++)); do

  sbatch  --wrap="R --no-save --no-restore < testLongModelFit.R --args $i" --output=logs/sim_$i.out

done

