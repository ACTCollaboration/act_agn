#!/bin/sh
#SBATCH --job-name="light_curve"
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem-per-cpu=600MB
#SBATCH -t 00:30:00
#SBATCH --qos=medium
#SBATCH --mail-type="ALL"
#SBATCH --mail-user=aonexy@gmail.com
#SBATCH --account="jdunkley"

export LANGUAGE=en_US.UTF-8
export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8

name="$1"
ra="$2"
dec="$3"
#freq="$4"
#ar="$5"
mkdir "$name"
#python3 AGN_data.py "$name" "$ra" "$dec" "$freq" "$ar"
parallel -j 4 --link python3 -u AGN_data_new.py "$name" "$ra" "$dec" {1} {2} :::: freq_1.txt :::: array_1.txt
parallel -j 6 --link python3 -u AGN_data_new.py "$name" "$ra" "$dec" {1} {2} :::: freq_2.txt :::: array_2.txt
