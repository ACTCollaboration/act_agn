#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Feb 21 11:41:53 2022

@author: angelama
"""
#filter individual maps with matched filter and the typer function


import numpy as np
from pixell import enmap, utils, uharm, analysis, curvedsky,enplot
from scipy import interpolate
from scipy.ndimage import gaussian_filter

#define all functions use to generate the match filter

#show the large map
def show_t_map(m, **kwarg):
    p = enplot.get_plots(m, **kwarg)
    enplot.show(p)
  


#define the function the taper the 40 pixel on the edge
def edge_taper(initial_map,dim):
    
    """
    
    taper for the edge of the map
    
    Parameters: 
        initial_map: map that needs to be taped
        dim: dimension of the map
        
    
    Output:
       taped_map: taped map
       
       
       
    """
    
    #array of the initial map
    initial_array = np.array(initial_map)
    
    #set up the taper with ones
    Taper_2D = np.full(initial_array.shape,1,float)
    
    
    
    #input value of the taper function in 1D
    x_1 = np.linspace(0,np.pi,40)
 
    x_2 = np.full(dim//2-40+2,1)
      
    #define the output of the taper function  in 1D
    taper_all = np.append(x_2,(np.cos(x_1)+1)/2)
    Input = np.linspace(0,dim//2+2,num=dim//2+2)
    
   
     
    #define taper function in 1D
    func_all = interpolate.interp1d(Input,taper_all)
    
    
    #set center of the map
    cx = dim//2-1
    cy = dim//2-1
    
    
    
    #assign values of 2D taper with function by its distance from the center
    for x in range(dim):
            for y in range(dim):
                
                Taper_2D[x][y]=func_all(Input[np.maximum(np.abs((cx - x)),np.abs (cy - y))])
     
     
        
    taped_array = initial_array * Taper_2D
    
    
    
    taped_map = enmap.ndmap(taped_array, initial_map.wcs)
    
    return  taped_map
    

#function find the taped map without the source (masked the source)   
def T_other(center,N,initial_map,dim,size):
    
    
    """
    
   Find T_other, signal other than the point source
    
    Parameters:
        center: location of each point sources
        N: size of the taper
        initial_map: map that needs to be taped
        dim: dimension of the map
        size: size of the bright source
        
    
    Output:
       T_other: map of T_other
       
       
    """
    
    
    initial_array = np.array(initial_map)
    
    Taper_2D = np.full(initial_array.shape,1,float)
    
    #define the center of the bright point source
    cx = center[0]
    cy = center[1]

    #create typer function match the size of the point source
    x = np.linspace(0,np.pi,N//2+1)
    x_zero = np.full(size//2,0)
    taper = np.append(x_zero,(-(np.cos(x)+1)+2)/2)
        
     
    Input = np.linspace(0,N//2+size//2+1,num=int(N//2+size//2+1))
        
    func = interpolate.interp1d(Input,taper)
        
       
    #create filter as a 2D map
    x_array =np.linspace(center[0]-N//2-size//2,center[0]+N//2+size//2,N+size,dtype=int)
    y_array =np.linspace(center[1]-N//2-size//2,center[1]+N//2+size//2,N+size,dtype=int)
        
        
    #assign value of the taper in 2D
    for x in x_array:
        for y in y_array:
                
            Taper_2D[x][y]=func(Input[np.maximum(np.abs((cx - x)),np.abs (cy - y))])
          
                

    #tape the edge of the map
    taped_map = edge_taper(initial_map,dim)
    
    #mask the source
    T_other_array = np.array(taped_map) * Taper_2D   
    T_other = enmap.ndmap(T_other_array, initial_map.wcs)
        
    return T_other
    
    




#define the matched filter 

def filt(beam_fft,inv_sq_filt,m,uht,size_zp):
    
    
    """
    
   Define the filter function
    
    Parameters:
        beam_fft: beam in Fourier space
        inv_sq_filt: 1/T_other^2 in Fourier space
        m: tapered map
        uht: uht of the map generated with pixell
        
    
    Output:
       filt: filter function
       
    """


    norm  = np.sum(beam_fft ** 2 * inv_sq_filt)/uht.area
    filter_fft = np.abs(beam_fft) * inv_sq_filt * enmap.map2harm(m)
    
    filter_fft_zp = enmap.ifftshift(np.pad(enmap.ifftshift(filter_fft),(((int(size_zp)-1)*240//2, (int(size_zp)-1)*240//2), ((int(size_zp)-1)*240//2, (int(size_zp)-1)*240//2)), 'constant',constant_values=0))
    
    filt = enmap.harm2map(filter_fft_zp/norm,normalize=True)
    
    
    return filt



#apply the filter with T_other and beam to the map
def apply_filter_zp(m,loc,year,freq,ar,day,name,time,polar,size_zp):
    
    """
    
   Apply the filter to the map
    
    Parameters:
       m: input map for the bright point source
       loc: location of the bright point source
        
    
    Output:
       filtered_map: filtered map
       
    """
    
    #load the beam and generate a 2D beam in Fourier space
    radius,beam,unc_beam = np.loadtxt("/home/xm9927/Beams_new_instant/s%s_pa%s_f%s_night_beam_profile_instant.txt"%(year,ar,freq),delimiter="  ",unpack=True)
    uht = uharm.UHT(m.shape, m.wcs)
    beam_2D_fft = uht.rprof2hprof(beam, radius/360*2*np.pi)
    
    if polar == "N":
        #save the image of original map
        p = enplot.get_plots(m,colorbar=True)
        #enplot.write("/scratch/gpfs/xm9927/test_%s_dy%s_s/%s_f%s_ar%s_%s_orig"%(name,day,name,freq,ar,time),p)
    
    
        #taper the map
        taped_m = edge_taper(m,240)
   
    
        #convert the microKelvin of the map to mJy/str
        if int(freq) == 90:
            obs_freq = 98
        elif int(freq) == 220:
            obs_freq = 225
        else:
            obs_freq = int(freq)
    
        fconv  = utils.dplanck(obs_freq*1e9, utils.T_cmb)/1e3 

    
    
    
        #find T_other
        T_other_map= T_other(loc,15,m,240,10) 
    
    
        #find the T_other in Fourier space
        T_other_fft = enmap.fft(T_other_map,normalize="True")
        sq_T_other = (np.conj(T_other_fft) * T_other_fft).real
        sq_filt = enmap.ndmap(gaussian_filter(sq_T_other, 3.0), sq_T_other.wcs)


        #filter the map
        filtered_map = filt(beam_2D_fft,1/sq_filt/fconv**2,taped_m*fconv,uht,size_zp)
    
    
        #save the filtered map
        p_f = enplot.get_plots(filtered_map.real)
        #enplot.write("/scratch/gpfs/xm9927/test_%s_dy%s_s/%s_f%s_ar%s_%s_filter"%(name,day,name,freq,ar,time),p_f)
        
    else:
        #save the image of original map
        p = enplot.get_plots(m,colorbar=True)
        #enplot.write("/scratch/gpfs/xm9927/test_%s_dy%s_s/%s_f%s_ar%s_%s_orig_%s"%(name,day,name,freq,ar,time,polar),p)
    
    
        #taper the map
        taped_m = edge_taper(m,240)
   
    
        #convert the microKelvin of the map to mJy/str
        if int(freq) == 90:
            obs_freq = 98
        elif int(freq) == 220:
            obs_freq = 225
        else:
            obs_freq = int(freq)
    
        fconv  = utils.dplanck(obs_freq*1e9, utils.T_cmb)/1e3 

    
    
    
        #find T_other
        T_other_map= T_other(loc,15,m,240,10) 
    
    
        #find the T_other in Fourier space
        T_other_fft = enmap.fft(T_other_map,normalize="True")
        sq_T_other = (np.conj(T_other_fft) * T_other_fft).real
        sq_filt = enmap.ndmap(gaussian_filter(sq_T_other, 3.0), sq_T_other.wcs)


        #filter the map
        filtered_map = filt(beam_2D_fft,1/sq_filt/fconv**2,taped_m*fconv,uht)
    
    
        #save the filtered map
        p_f = enplot.get_plots(filtered_map.real)
       #enplot.write("/scratch/gpfs/xm9927/test_%s_dy%s_s/%s_f%s_ar%s_%s_filter_%s"%(name,day,name,freq,ar,time,polar),p_f)
        
    
    
    return filtered_map.real




