#!/bin/sh
#SBATCH --job-name="varsrc"
#SBATCH --nodes=1
#SBATCH --ntasks=6
#SBATCH --cpus-per-task=5
#SBATCH --mem-per-cpu=1GB
#SBATCH -t 3:00:00
#SBATCH --mail-type="ALL"
#SBATCH --mail-user=aonexy@gmail.com

module purge
module use --append /home/snaess/shared/modulefiles
module use --append /home/mfh2/shared/modulefiles
module load so_stack moby2 enact
module load enki

export LANGUAGE=en_US.UTF-8
export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8

name="ACT-S_J0309.9-6058"
ra="47.4833180954092"
dec="-60.9761000414182"

parallel -j 6 --link python3 -u maps_13.py "$name" "$ra" "$dec" 1 {1} {2} :::: freq_1.txt :::: array_1.txt
parallel -j 6 --link python3 -u maps_17v2.py "$name" "$ra" "$dec" 1 {1} {2} :::: freq_2.txt :::: array_2.txt
