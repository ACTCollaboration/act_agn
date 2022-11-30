#!/bin/sh

module purge
module use --append /home/snaess/shared/modulefiles
module use --append /home/mfh2/shared/modulefiles
module load so_stack moby2 enact
module load enki

export LANGUAGE=en_US.UTF-8
export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8

read -p "Enter the source name:" name
echo "$name"

freq=(090 150 150 150 150 150 150 090 090 220)
ar=(3 1 2 3 4 5 6 5 6 4)

max=9


for i in `seq 0 $max`
do
  sbatch test_"$name"_f"${freq[$i]}"_ar"${ar[$i]}".slurm
done
