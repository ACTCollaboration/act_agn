#!/bin/bash
#!/bin/sh
#SBATCH --job-name="script_map"
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=512MB
#SBATCH -t 3:00:00
#SBATCH --mail-type="ALL"
#SBATCH --mail-user=aonexy@gmail.com

export LANGUAGE=en_US.UTF-8
export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8

name="$1"
ra="$2"
dec="$3"

parallel -j 4 --link python3 -u maps_13.py "$name" "$ra" "$dec" 1 {1} {2} :::: freq_1.txt :::: array_1.txt
parallel -j 6 --link python3 -u maps_17.py "$name" "$ra" "$dec" 1 {1} {2} :::: freq_2.txt :::: array_2.txt
~                                                                                                                    
~             
