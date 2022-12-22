#!/bin/sh
#SBATCH --job-name="light_curve"
#SBATCH --nodes=1
#SBATCH --ntasks=6
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=3GB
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

name="$@"


parallel -j 6 --link python3 -u data.py "$name" {1} {2} 1 16 :::: freq_1.txt :::: array_1.txt
parallel -j 6 --link python3 -u data.py "$name" {1} {2} 1 16 :::: freq_2.txt :::: array_2.txt
