#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jul 27 09:26:56 2021

@author: angelama
"""

#This is the code create slurm script along with the text file for selections and time of maps
#to generate three-day long maps for each source in season 16 to 19
#this code is based on Prof.Adam Hincks's example_create_script

from astropy.wcs import WCS
from enlib import enmap, utils, config
from enact import filedb
import datetime
import numpy as np
import time
import sys

#get job number,name,wanted frequency and coordinate of the source from the user
#num = input("Enter the number of the script:") #job number for out put slurm script
#name = input("Name of the source:")
#freq = input("Enter frequency:")
#ar = input("Enter array number:")
#ra = float(input("RA in deg:"))
#dec = float(input("Dec in deg:"))

script = sys.argv[0]
name = sys.argv[1]
ra = float(sys.argv[2])
dec = float(sys.argv[3])
day = sys.argv[4]
freq = str(sys.argv[5])
ar = sys.argv[6]

print("We are get the maps for %s at f%s ar%s"%(name,freq,ar))

#set initial parameters
t_start = time.mktime(datetime.datetime(2017,1,1, 0, 0, 0).timetuple())
days_per_map = int(day)
n_map = 400#maximum number of maps
min_tod = 1
n_node = 1
n_task_per_node = 8

# Derived parameters.
assert(40 % n_task_per_node == 0)
assert(n_map % n_task_per_node == 0)
t_per_map = 86400 * days_per_map
n_thread = int(40 / n_task_per_node)



# Define footprint for our map.
wcs = WCS(naxis=2)
m_shape = [240, 240]
wcs.wcs.crpix = np.array(m_shape) / 2
wcs.wcs.cdelt = np.array([0.0083333, 0.0083333])
wcs.wcs.crval = [ra, dec]
wcs.wcs.ctype = ["RA---CAR", "DEC--CAR"]
m = enmap.zeros(m_shape, wcs=wcs)
enmap.write_fits("/home/xm9927/footprint_%s.fits"%name,m)

#set configuration for s17
config.set("dataset","dr6v3")
filedb.init()

# Create selection commands to make maps.
i_map = 0
t = t_start

fp = open("selection_%s_f%s_ar%s.txt"%(name,freq,ar), "w")

time_array=[]

while i_map < n_map and int(datetime.datetime.utcfromtimestamp(t).strftime('%y'))<21:
    
    if t+t_per_map < 1530403200:
        year = "17"
        
    elif t+t_per_map < 1557878400:
        year = "18"
        
    elif t+t_per_map < 1580515200:
        year = "19"
    
    elif t+t_per_map < 1612137600:
         year = "20"
        
    print("Checking for data for %s starting on %s." % (name,datetime.datetime.utcfromtimestamp(t).strftime("%Y-%m-%d")))
    selection = "gs%s,f%s,night,pa%s,cmb,~hwp,t>%d,t<%d,hits([%g,%g])" %\
                (year,freq,ar,t, t + t_per_map, ra, dec)

    n_tod = len(filedb.scans[selection])
    print("  Found %d TOD%s" % (n_tod, "s" if n_tod > 1 else ""))
    if n_tod < min_tod:
        print("  Not enough data! Skipping.")
        t += 86400 # Advance by just one day.
        continue

    print(filedb.scans[selection])

    fp.write("%s\n" % selection)
    time_array.append(t)

    t += t_per_map
    i_map += 1   
   
fp.close()


#get the start time for each maps into a text file
np.savetxt('time_%s_f%s_ar%s.txt'%(name,freq,ar),time_array,fmt='%i')

#write the starting for each slurm job
fp = open("test_%s_f%s_ar%s.slurm"%(name,freq,ar), "w")
fp.write("#!/bin/bash\n")
fp.write("#SBATCH --job-name=\"varsrc\"\n")
fp.write("#SBATCH --nodes=%d\n" % n_node)
fp.write("#SBATCH --ntasks=%d\n" % n_task_per_node * n_node)
fp.write("#SBATCH --cpus-per-task=%d\n" % n_thread)
fp.write("#SBATCH --mem-per-cpu=1GB\n")
fp.write("#SBATCH -t 02:00:00\n")
fp.write("#SBATCH --mail-type=\"ALL\"\n")
fp.write("#SBATCH --mail-user=aonexy@gmail.com\n\n")
fp.write("""module purge
module use --append /home/snaess/shared/modulefiles
module load enki
module use --append /home/mfh2/shared/modulefiles
module load so_stack moby2 enact\n

""")

fp.write("""export LANGUAGE=en_US.UTF-8
export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8\n

""")

#write the slurm script with 8 maps are creating at the same time
fp.write("parallel -j %d --link"  
         " OMP_NUM_THREADS=%d python -u tod2map2.py "
         "-S sky:footprint_%s.fits \"{1}\" "
         "--verbosity=2 /scratch/gpfs/xm9927/test_%s_dy%s_f%s_ar%s/%s_f%s_ar%s_{2} --dataset=dr6v3 "
         "--map_cg_nmax=10 --downsample=2 :::: selection_%s_f%s_ar%s.txt :::: time_%s_f%s_ar%s.txt\n" % (n_task_per_node, n_thread, name, name, day,freq,ar, name,freq,ar,name,freq,ar,name,freq,ar))

fp.write(" \n")
fp.write("cd /scratch/gpfs/xm9927\n")
fp.write("mkdir test_%s_dy%s_s\n"%(name,day))
fp.write("for entry in $(ls test_%s_dy%s_f%s_ar%s)\n"%(name,day,freq,ar))
fp.write("do\n")
fp.write("  echo \"$entry\"\n")
fp.write("  mv test_%s_dy%s_f%s_ar%s/\"$entry\"/sky_map0010.fits test_%s_dy%s_s/\"$entry\".fits\n"%(name,day,freq,ar,name,day))
fp.write("  mv test_%s_dy%s_f%s_ar%s/\"$entry\"/sky_hits.fits test_%s_dy%s_s/hits_\"$entry\".fits\n"%(name,day,freq,ar,name,day))
fp.write("done\n")
fp.write("rm -r test_%s_dy%s_f%s_ar%s\n"%(name,day,freq,ar))    
fp.write("cd /home/xm9927")
fp.close()
