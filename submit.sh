#!/bin/sh

module purge
module use --append /home/snaess/shared/modulefiles
module use --append /home/mfh2/shared/modulefiles
module load so_stack moby2 enact
module load enki

export LANGUAGE=en_US.UTF-8
export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8

name="$1"

echo "$name"


freq=(090 090 150 150 150 220)
ar=(5 6 4 5 6 4)

max=5

mkdir "$name"
for i in `seq 0 $max`
do
  sbatch test_"$name"_f"${freq[$i]}"_ar"${ar[$i]}".slurm --time=05:00:00
done
