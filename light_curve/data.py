#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Feb 21 13:09:08 2022

@author: angelama
"""
#generate the text file and graph for prelimilary variation of brightness of the source which might 
#contain invalid data points asscioated with defective maps that can be found out with this light curve
# and image of all maps later

from Filter import *
from Filter_zp import *
import glob
from pixell import enmap, enplot
import numpy as np
import datetime
from matplotlib.dates import DateFormatter
import time
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import sys

#input source name and frequency from the user
script = sys.argv[0]
name = sys.argv[1]
freq = sys.argv[2]
ar = sys.argv[3]
day = sys.argv[4]
size_zp = sys.argv[5]
print(name,freq,ar,size_zp)
#load maps of the file
file = sorted(glob.glob("/scratch/gpfs/xm9927/test_%s_dy%s_s/%s_f%s_ar%s_*.fits"%(name,day,name,freq,ar)))
#print(file)
#define the array of the temperature and brightness with their uncertainty
Result_array = []
Unc_array = []


time_array = []
date_array = []

if len(file)>0:
    #filter each map
    for filename in file:
        
        try:
            imap = enmap.read_map(filename)
            m = enmap.apply_window(imap[0], -1)
            
       
            #get the start time for each map
            #time = int(filename[79:89])
            time = int(filename[-15:-5])
            date = datetime.datetime.fromtimestamp(time).strftime('%y-%m-%d')
            year = datetime.datetime.fromtimestamp(time).strftime('%y')
            time_array.append(time)
            date_array.append(date)
       
            print("Time:",date)

            # Get the data of beam angle and its uncertainty
            with open('/home/xm9927/Beams_new_instant/s%s_pa%s_f%s_night_beam_profile_instant.txt'%(year,ar,freq)) as file:
                lines = file.readlines()
           
            beam_angle = [float(lines[1][16:22]),float(lines[1][27:32])]
    
        
            #filter the map with fmatched-filter in Filter.py (source is located at the center of each map)
            
            filtered_map = apply_filter(m,[119,119],year,freq,ar,day,name,time,"N")
            filtered_map_zp = apply_filter_zp(m,[119,119],year,freq,ar,day,name,time,"N",size_zp)
            index_1 = int(int(size_zp)*240/2-int(size_zp)*10/2)
            index_2 = int(int(size_zp)*240/2+int(size_zp)*10/2)
    
            #calculate uncertainty as the standard deviation of the map without the source
            
            other = np.copy(filtered_map)
            other[115:125,115:125]=0
            Map_unc = np.std(other)
            Map_result = np.max(filtered_map[115:125,115:125])#max of the center 10*10
            Result = Map_result * beam_angle[0] / 1e9 
            Result_unc = Result * np.sqrt((Map_unc/Map_result) ** 2 + (beam_angle[1]/beam_angle[0]) ** 2) #uncertainty propagation
            Map_result_zp = np.max(filtered_map_zp[index_1:index_2,index_1:index_2])*int(size_zp)#max of the center 10*10
            Result_zp = Map_result_zp * beam_angle[0] / 1e9
            Result_unc_zp = Result_zp * np.sqrt((Map_unc/Map_result_zp) ** 2 + (beam_angle[1]/beam_angle[0]) ** 2) #uncertainty
            print("Brightness Intensity:",Result_zp,"+-",Result_unc_zp,"mJy")
        
            Result_array.append(Result_zp)
            Unc_array.append(Result_unc_zp)
        
        except:
            pass

        

    #delete data points where the map is destroyed and cannot extract brightness of the source (with nan brightness)
  
    nan_index = np.where(np.isnan(np.array(Result_array)))[0]
    
    Result_array = np.delete(Result_array,nan_index)
    Unc_array = np.delete(Unc_array,nan_index)
    time_array = np.delete(time_array,nan_index)
    
 

    
    np.savetxt("%s/Light_curve_%s_f%s_ar%s_zp.txt"%(name,name,freq,ar),np.c_[time_array,Result_array,Unc_array])
    
else:
    print("%s does not have data in f%s ar%s."%(name,freq,ar))




    
    

