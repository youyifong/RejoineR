#!/bin/bash

mkdir -p logs

for (( i =1; i<=100; i++)); do

  # sbatch  --wrap="R --no-save --no-restore < testLongModelFit.R --args $i" --output=logs/sim_$i.out
  
    sbatch  --wrap="Rscript test_joint.R --seed $i " --output=logs/sim_$i.out
  # sbatch  --wrap="Rscript test_joint.R --seed $i --sepassoc " --output=logs/sim_$i.out
  # sbatch  --wrap="Rscript test_joint.R --seed $i --cohort --sepassoc " --output=logs/sim_$i.out

done

