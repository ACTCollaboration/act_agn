#This is the code create slurm script along with the text file for selections and time of maps
#to generate three-day long maps for each source from season 13 to season 16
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
t_start = 1362067200 #time.mktime(datetime.datetime(2013,1,1, 0, 0, 0).timetuple())
days_per_map = int(day)
n_map = 4000 #maximum number of maps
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

#set the configure from season 13 to 16
config.set("dataset","mr3f")
filedb.init()

# Create text file for the selection each map
i_map = 0
t = t_start
fp = open("selection_%s_f%s_ar%s.txt"%(name,freq,ar), "w")
time_array=[]

#for all maps within the season of 2013 to 2016
while i_map <n_map and t+t_per_map<=1488326400:
     
     if t+t_per_map <= 1393632000:
        year = "13"

     elif t+t_per_map <= 1422748800:
        year = "14"

     elif t+t_per_map <= 1456790400:
        year = "15"

     elif t+t_per_map <= 1488326400:
        year = "16"

     print(t)
     print("Checking for data for %s starting on %s." % (name,datetime.datetime.utcfromtimestamp(t).strftime("%Y-%m-%d,%H:%M:%S")))
    
     selection = "s%s,f%s,night,pa%s,cmb,~hwp,t>%d,t<%d,hits([%g,%g])" %(year,freq,ar,t, t + t_per_map, ra, dec)
  
     n_tod = len(filedb.scans[selection])
     print("  Found %d TOD%s" % (n_tod, "s" if n_tod > 1 else ""))
     if n_tod < min_tod:#each map needs minimum one TODs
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
fp = open("test_%s_f%s_ar%s.sh"%(name,freq,ar), "w")
fp.write("#!/bin/bash\n")
fp.write("sel=$1\n")
fp.write("t=$2\n")

fp.write("OMP_NUM_THREADS=10 mpirun -n 1 -bind-to none python -u tod2map2.py "
         "-S sky:footprint_%s.fits \"$sel\" "
         "--verbosity=2 /scratch/gpfs/xm9927/%s_f%s_ar%s_\"$t\" --dataset=mr3f "
         "--pmat_map_order=1 --map_cg_nmax=10 --downsample=2 --filedb=/scratch/gpfs/xm9927/tod_%s_f%s_ar%s/filedb.txt\n" % (name, name,freq,ar,name,freq,ar))

fp.write("mv /scratch/gpfs/xm9927/%s_f%s_ar%s_\"$t\"/sky_map0010.fits /scratch/gpfs/xm9927/test_%s_dy%s_s/%s_f%s_ar%s_\"$t\".fits\n"%(name,freq,ar,name,day,name,freq,ar))
fp.write("mv /scratch/gpfs/xm9927/%s_f%s_ar%s_\"$t\"/sky_hits.fits /scratch/gpfs/xm9927/test_%s_dy%s_s/hits_%s_f%s_ar%s_\"$t\".fits\n"%(name,freq,ar,name,day,name,freq,ar))

fp.write("rm -r /scratch/gpfs/xm9927/%s_f%s_ar%s_\"$t\"\n"%(name,freq,ar))

fp.close()


fp = open("test_%s_f%s_ar%s.slurm"%(name,freq,ar), "w")
fp.write("#!/bin/bash\n")
fp.write("#SBATCH --job-name=\"%s_f%s_ar%s\"\n"% (name,freq,ar))
fp.write("#SBATCH --nodes=1\n")
fp.write("#SBATCH --ntasks=8\n")
fp.write("#SBATCH --cpus-per-task=5\n")
fp.write("#SBATCH --mem-per-cpu=1GB\n")
fp.write("#SBATCH -t 24:00:00\n")
fp.write("#SBATCH --mail-type=\"ALL\"\n")
fp.write("#SBATCH --mail-user=aonexy@gmail.com\n\n")

fp.write("mkdir /scratch/gpfs/xm9927/tod_%s_f%s_ar%s\n"%(name,freq,ar))
fp.write("mkdir /scratch/gpfs/xm9927/tod_%s_f%s_ar%s/season1\n"%(name,freq,ar))
fp.write("mkdir /scratch/gpfs/xm9927/tod_%s_f%s_ar%s/season2\n"%(name,freq,ar))
fp.write("mkdir /scratch/gpfs/xm9927/tod_%s_f%s_ar%s/season3\n"%(name,freq,ar))
fp.write("mkdir /scratch/gpfs/xm9927/tod_%s_f%s_ar%s/season4\n"%(name,freq,ar))
fp.write("sed -e \"s/xm9927\/tod/xm9927\/tod_%s_f%s_ar%s/g\" /scratch/gpfs/xm9927/filedb.txt > /scratch/gpfs/xm9927/tod_%s_f%s_ar%s/filedb.txt\n"%(name,freq,ar,name,freq,ar))

fp.write("cd /home/xm9927/tod\n")
fp.write("""eval file=\"tod_%s_f%s_ar%s.txt\"
echo \"${file}\"
while read x; do
  echo \"${x:0:7}\"
  echo \"${x:8:5}\"
  cp /projects/ACT/managed/actpol_data/\"${x:0:7}\"/merlin/\"${x:8:5}\"/\"${x:8:37}\" /scratch/gpfs/xm9927/tod_%s_f%s_ar%s/\"${x:0:7}\"
done <$file\n"""%(name,freq,ar,name,freq,ar))

fp.write("cd /home/xm9927\n")
fp.write("mkdir /scratch/gpfs/xm9927/test_%s_dy%s_s\n"%(name,day))

#write the slurm script with 8 maps are creating at the same time
fp.write("parallel -j %d --link"  
         " sh test_%s_f%s_ar%s.sh \"{1}\" {2} :::: selection_%s_f%s_ar%s.txt :::: time_%s_f%s_ar%s.txt\n" % (n_task_per_node, name, freq,ar,name,freq,ar,name,freq,ar))

fp.write(" \n")
fp.write("rm -r /scratch/gpfs/xm9927/%s_f%s_ar%s_\*\n"%(name,freq,ar))
fp.write("rm -r /scratch/gpfs/xm9927/tod_%s_f%s_ar%s\n"%(name,freq,ar))    
fp.write("cd /home/xm9927\n")
fp.write("python3 -u AGN_data.py %s %f %f %s %s"%(name,ra,dec,freq,ar))
fp.close()
print("""



""")

