#!/bin/bash

mkdir -p logs

for (( i =1; i<=100; i++)); do

  # sbatch  --wrap="R --no-save --no-restore < testLongModelFit.R --args $i" --output=logs/sim_$i.out
  
  sbatch  --wrap="R --no-save --no-restore < test_joint.R --args $i" --output=logs/sim_$i.out

done

