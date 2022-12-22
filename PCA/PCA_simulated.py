#!/usr/bin/env python
# coding: utf-8

# In[60]:

import sys
import glob
#from pixell import enmap, enplot
import numpy as np
import datetime
from matplotlib.dates import DateFormatter
import time
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from scipy.optimize import curve_fit
from scipy.interpolate import interp1d
import random
from scipy.stats import chi2
from scipy.special import erfinv


# In[61]:


def pvalue(dof,chi2_value):
    
    p=1-chi2.cdf(chi2_value,dof)
    sig = erfinv(chi2.cdf(chi2_value,dof)) * np.sqrt(2)
    
    return p,sig



def linear(x,m,b):
    return m*x+b

def order_2(x,a,b,c):
    return a*x**2+b*x+c


def order_3(x,a,b,c,d):
    return a*x**3+b*x**2+c*x+d


def sin(x,a,b,c,d):
    return a*np.sin(b*x+c)+d

def constant(x,b):
    return b



def weight_mean(flux,unc):
    mean_1 = 0
    mean_2 = 0
    for i in range(len(flux)):
        if unc[i]>0:
            mean_1+=flux[i]/unc[i]**2
            mean_2+=1/unc[i]**2
    
    return mean_1/mean_2

def chi2_value(flux,expect,unc):
    
    return np.sum((np.array(flux)-np.array(expect))**2/np.array(unc)**2)


def curve_fit_func(f,x,y,unc):
    
    popt, pcov = curve_fit(f,x,y,sigma=unc)
    
    param_unc = np.sqrt(np.diag(pcov))
    chi_2 = chi2_value(np.array(y),np.array(f(np.array(x),*popt)),unc)
    
    
    return np.array(popt),np.array(pcov),chi_2





def pca(r,a_0,unc,time,num):
    
    """
    Parameter:
    r: flux for all stars substact with the mean of the flux at the time where more five source is observed
    a_0: initial guess for a
    unc: uncertainty for flux
    time: selected time array where more than one source is observed
    num: number of iteration
   
    
    Output:
    c_all: the result from all iteration of c
    a_all: the result from all iteration of a
    """

    x=0
    
    c_all = []
    a_all = [a_0]
    
   
    #fig, axs = plt.subplots(2,figsize=(12,6))
    #fig.suptitle('Graph for a and c for Each Iteration for %s at %s GHz'%(Type,freq),y=0.96)
    #plt.subplots_adjust(hspace = 0.4)
    
    

    
    while x<num:
        
        
        c_1 = np.empty(len(r))
        c_2 = np.empty(len(r))
        for i in range(len(r)):
            c_1[i] = 0
            c_2[i] = 0
            for j in range(len(r[i])):
                if unc[i][j] > 0:
                    c_1[i] += r[i][j]*a_all[x][j]/((unc[i][j])**2)
                    c_2[i] += (a_all[x][j]**2)/((unc[i][j])**2)
            
        c = c_1/c_2
        c_all.append(c)
        
        a_1 = np.empty(len(r[0]))
        a_2 = np.empty(len(r[0]))
        for j in range(len(r[0])):
            a_1[j] = 0
            a_2[j] = 0
            for i in range(len(r)):
                if unc[i][j] > 0:
                    a_1[j] += r[i][j]*c_all[x][i]/((unc[i][j])**2)
                    a_2[j] += (c_all[x][i]**2)/((unc[i][j])**2)
           
        
        a = a_1/a_2
        a_all.append(a)
        
        x+=1   
    
    return c_all,a_all


def unc_curve_fit(func,time,param,param_unc):
    
    unc_sq = 0
    
    for i in range(len(param)):
        unc_sq+=time**(2*(len(param)-i-1))*param_unc[i,i]
        for j in range(len(param)):
            if j!=i:
                unc_sq+=time**(len(param)-i-1)*time**(len(param)-j-1)*(param_unc[i,j])
         
    return np.sqrt(unc_sq)
   
             


# In[62]:


season_def = {"s13" : np.array([1362096000, 1393632000]),
              "s14" : np.array([1393632000, 1422748800]),
              "s15" : np.array([1422748800, 1456790400]),
              "s16" : np.array([1456790400, 1488326400]),
              "s17" : np.array([1488326400, 1519862400]),
              "s18" : np.array([1519862400, 1548979200]),
              "s19" : np.array([1548979200, 1580515200]),
              "s20" : np.array([1580515200, 1611446400])}


# In[74]:



def PCA_result (season,freq,array,file_name):
    
    cm_name = file_name.split("run02/",1)[1].split("/sim",1)[0]
    
    sim_num = file_name[-2:]
    
    t_start = season_def[season][0]
    t_end = season_def[season][1]


    time_all_array = [] 
    flux_all_array = []  
    unc_all_array = []          
    name_selected_1 = []

    time_min = []
    time_max = []

    i=0
    print(freq,array,season)
    
    
    name_list = np.loadtxt("/home/xiaoyi/name_list.txt",dtype=str,unpack=True)
    while i <len(name_list):
        name = name_list[i]
       
        
        try:  
            time_array,Jy_array,Jy_unc_array =np.loadtxt("%s/Light_curve_%s_f%s_ar%s.txt"%(file_name,name,freq,array),unpack=True,usecols=(0,1,2))
        
            time_array = np.array(time_array)*86400.0
            
            
            
            time_cm, cm = np.genfromtxt("%s/common_mode.dat"%(file_name),unpack=True)
            time_cm = np.array(time_cm)*86400.0
            
        
       
            #cut the data for one season
            index = np.where((time_array>t_start) & (time_array<t_end))
        
            if len(index[0])<1:
                #print("No data found!")
                i+=1
                continue
        except (OSError,ValueError):
            i+=1
            continue
    
    
        
    
        if len(index[0])>1:
            time_new = time_array[index[0][0]:index[0][-1]]
            Jy_new = Jy_array[index[0][0]:index[0][-1]]
            Jy_unc_new = Jy_unc_array[index[0][0]:index[0][-1]]
    
            time_all_array.append(time_new)
            flux_all_array.append(Jy_new)
            unc_all_array.append(Jy_unc_new)
    
            time_min.append(min(time_new))
            time_max.append(max(time_new))
    
            name_selected_1.append(name_list[i])
        
        elif type(index[0])==np.float:
            time_new = time_array[index[0]]
            Jy_new = Jy_array[index[0]]
            Jy_unc_new = Jy_unc_array[index[0]]
    
            time_all_array.append(time_new)
            flux_all_array.append(Jy_new)
            unc_all_array.append(Jy_unc_new)
    
            time_min.append(time_new[0])
            time_max.append(time_new[0])
    
            name_selected_1.append(name_list[i])
    
        i+=1


    if len(name_selected_1)>1:

        #get the number of sources observed on each day in the time range covers all source
    
        time = np.arange(min(time_min),max(time_max),86400)

        num = []

        for i in range(len(time)):
            n = 0
            for j in range(len(time_all_array)):
                for x in range(len(time_all_array[j])):
          
                    if datetime.datetime.fromtimestamp(time[i]).strftime('%Y-%m-%d') == datetime.datetime.fromtimestamp(time_all_array[j][x]).strftime('%Y-%m-%d'):
                        n+=1
               
            num.append(n)
    
        time_label = np.arange(time[0],time[-1],2592000)
        date_label = []
        for i in range(len(time_label)):
            date_label.append(datetime.datetime.fromtimestamp(time_label[i]).strftime('%y-%m'))


        
        #get the time,flux and unc for more than one sources observed at these days where more than one source is observed
        time_selected = []
        flux_selected = []
        name_selected = []
        unc_selected = []
        num_selected = []





        for i in range(len(num)):
            if num[i]>5:
                time_selected.append(time[i])
                num_selected.append(num[i])
       
        
        print("Number of data points used:",len(time_selected))
    
        if len(time_selected)>1:
        
            for j in range(len(time_all_array)):
                flux = []
                unc = []
                for i in range(len(time_selected)):
                   n=0
                   for x in range(len(time_all_array[j])): 
                        if datetime.datetime.fromtimestamp(time_selected[i]).strftime('%Y-%m-%d') == datetime.datetime.fromtimestamp(time_all_array[j][x]).strftime('%Y-%m-%d'):
                            n+=1
                            flux.append(flux_all_array[j][x])
                            unc.append(unc_all_array[j][x])
                            break
       
                   if n == 0:
                       flux.append(0)
                       unc.append(0)
           
   
    
                if np.all(flux == 0) == False:
                    flux_selected.append(flux)
                    unc_selected.append(unc)
                    name_selected.append(name_selected_1[j])
    
    
            print("Number of source used:",len(name_selected))    

            print(np.shape(flux_selected))

            flux_all = flux_selected
            unc_all = unc_selected





            #set label of time on the graph
    
            time_label = np.arange(time_selected[0],time_selected[-1],2592000)

            date_label = []
            for i in range(len(time_label)):
                date_label.append(datetime.datetime.fromtimestamp(time_label[i]).strftime('%y-%m'))

   
 

            a_0 = np.full(len(flux_all[0]),1)

            c_all,a_all = pca(flux_all,a_0,unc_all,time_selected,10)


            #determine uncertainty of a and c


            plt.figure(figsize=(15,10))


            #set up the array for result in each step
            c_array = []
            a_array = []

            m_mb_array = []
            b_mb_array = []
            m_unc_mb_array = []
            b_unc_mb_array = []
            chi2_mb_array = []

            b_b_array = []
            b_unc_b_array = []
            chi2_b_array = []





            for i in range(100):
    
                flux_in = np.zeros((len(flux_all),len(flux_all[0])))
                unc_in =  np.zeros((len(flux_all),len(flux_all[0])))
    
   
                index = np.arange(len(flux_all))
    
    
    
                for j in range(len(flux_all)):
       
                    index_choose = random.choice(index)
                    flux_in[j] = flux_all[index_choose]
                    unc_in[j] = unc_all[index_choose]
            
        
                a_0 = np.full(len(flux_all[0]),1)
                c_all_out,a_all_out = pca(flux_in,a_0,unc_in,time_selected,10)
         
  
                while (True in np.isnan(a_all_out[-1])) or True in np.isinf(a_all_out[-1]) or np.isnan(np.mean(c_all_out[-1]))==True:
        
                    print("1")
    
                    for j in range(len(flux_all)):
       
                        index_choose = random.choice(index)
                        flux_in[j] = flux_all[index_choose]
                        unc_in[j] = unc_all[index_choose]
        
            
                    a_0 = np.full(len(flux_all[0]),1)
                    c_all_out,a_all_out = pca(flux_in,a_0,unc_in,time_selected,10)
            
                a_array.append(a_all_out[-1])
    
    


            
            a_unc = []

            for i in range(len(a_all[-1])):

                a_unc.append(np.std(np.array(a_array)[:,i]))


            time_selected = np.array(time_selected)
            time_fit= (time_selected-np.median(time_selected))/86400
            param_mb,param_unc_mb,chi_2_o1 =  curve_fit_func(linear,time_fit,a_all[-1],a_unc)
            param_b,param_unc_b,chi_2_o0 =  curve_fit_func(constant,time_fit,a_all[-1],a_unc)
            param_o3,param_unc_o3,chi_2_o3 =  curve_fit_func(order_3,time_fit,a_all[-1],a_unc)
            param_o2,param_unc_o2,chi_2_o2 =  curve_fit_func(order_2,time_fit,a_all[-1],a_unc)
            param_sin,param_unc_sin,chi_2_sin =  curve_fit_func(sin,time_fit,a_all[-1],a_unc)
            
           
    
            chi2_array = np.array([chi_2_o0,chi_2_o1,chi_2_o2,chi_2_o3,chi_2_sin])
            p_value = np.zeros((len(chi2_array),len(chi2_array)))
            sig_value = np.zeros((len(chi2_array),len(chi2_array)))
            
            for i in range(len(chi2_array)):
                for j in range(len(chi2_array)):
                    
                    if i-j<0:
            
                        p_value[i,j],sig_value[i,j] = pvalue(j-i,chi2_array[i]-chi2_array[j])
                    else:
                        p_value[i,j],sig_value[i,j] = pvalue(i-j,chi2_array[j]-chi2_array[i])
                        
    
    
            
            slope = np.round(param_mb[0]*(time_selected[-1]-time_selected[0]),2)
            unc = np.round(param_unc_mb[0]*(time_selected[-1]-time_selected[0]),2)
    
    
            time_array = np.linspace(time_selected[0],time_selected[-1],100)
            time_plot = (time_array-np.median(time_array))/86400
            
            
            unc_o0 = unc_curve_fit(constant,time_plot,param_b,param_unc_b)
            unc_o1 = unc_curve_fit(linear,time_plot,param_mb,param_unc_mb)
            unc_o2 = unc_curve_fit(order_2,time_plot,param_o2,param_unc_o2)
            unc_o3 = unc_curve_fit(order_3,time_plot,param_o3,param_unc_o3)
            unc_sin = unc_curve_fit(sin,time_plot,param_sin,param_unc_sin)
            
            
            plt.figure(figsize=(10,7))
            plt.errorbar(time_selected,a_all[-1],yerr=a_unc,fmt='ko',alpha=0.2)
            plt.plot(time_array,np.full(len(time_array),param_b[0]),'c-',label=r"Order 0 with $\chi^2$=%f"%(chi_2_o0))
            plt.fill_between(time_array,np.full(len(time_array),param_b[0])-unc_o0,np.full(len(time_array),param_b[0])+unc_o0, color='c', alpha=.3)
            plt.plot(time_array,linear(time_plot,*param_mb),'b-',label=r"Order 1 with $\chi^2$=%.2f $\Delta\sigma$=%.2f"%(chi_2_o1,sig_value[0,1]))
            plt.fill_between(time_array,linear(time_plot,*param_mb)-unc_o1,linear(time_plot,*param_mb)+unc_o1, color='b', alpha=.3)
            plt.plot(time_array,order_2(time_plot,*param_o2),'y-',label=r"Order 2 fit with $\chi^2$=%.2f $\Delta\sigma$=%.2f"%(chi_2_o2,sig_value[0,2]))
            plt.fill_between(time_array,order_2(time_plot,*param_o2)-unc_o2,order_2(time_plot,*param_o2)+unc_o2, color='y', alpha=.3)
            plt.plot(time_array,order_3(time_plot,*param_o3),'g-',label=r"Order 3 fit with $\chi^2$=%.2f $\Delta\sigma$=%.2f"%(chi_2_o3,sig_value[0,3]))
            plt.fill_between(time_array,order_3(time_plot,*param_o3)-unc_o3,order_3(time_plot,*param_o3)+unc_o3, color='g', alpha=.3)
            #plt.plot(time_array,sin(time_plot,*param_sin),'m-',label=r"sine fit with $\chi^2$=%.2f $\Delta\sigma$=%.2f"%(chi_2_sin,sig_value[0,4]))
            #plt.fill_between(time_array,sin(time_plot,*param_sin)-unc_sin,sin(time_plot,*param_sin)+unc_sin, color='m', alpha=.3)
            plt.plot(time_cm,1+cm,'r--',linewidth=3,label="Input common mode")
            
            plt.legend()
            plt.title("Common-mode for %s at f%s ar%s in sim_%s"%(season,freq,array,sim_num),fontsize=18)
            plt.xlabel("Time (date)")
            plt.ylabel(r"$g_j$")
            axs=plt.gca()
            axs.set_xticks(time_label)
            axs.set_xticklabels(date_label)
            axs.xaxis.set_tick_params(rotation=30, labelsize=10)
            plt.savefig("/home/xiaoyi/run02/%s/common_mode_f%s_ar%s_%s_sim%s.png"%(cm_name,freq,array,season,sim_num))
            #plt.savefig("/Users/angelama/Desktop/agn_sim/run02/cm.0.01x2_cutoff.5-100_idx.-1-0cm.0.01x2_cutoff.5-100_idx.-1-0/sim_00/try.png")
            plt.show()
      
            chi2_array = [chi_2_o0/(len(time_selected)-1),chi_2_o1/(len(time_selected)-2),chi_2_o2/(len(time_selected)-3),chi_2_o3/(len(time_selected)-4)]
            np.savetxt("/home/xiaoyi/run02/%s/common_mode_f%s_ar%s_%s_sim%s.txt"%(cm_name,freq,array,season,sim_num),np.vstack((np.array(time_selected).T,np.array(a_all[-1]).T,np.array(a_unc).T)).T)
                         
            return p_value,sig_value[0,1:],param_b,param_mb,param_o2,param_o3,param_sin,np.array(chi2_array)
            
           

#file_data = sorted(glob.glob("/data/act/agn/agn_sim/run02/cm.*"))

script = sys.argv[0]
name = sys.argv[1]
file_data = ["/data/act/agn/agn_sim/run02/%s"%name]

order_array = []
amp_array = []
day_range_array = []
per_flat_array = []
per_det_array = []


season = "s19"
array = '5'
freq = '090'


for i in range(len(file_data)):
    
    input_function = file_data[i].split("cm.",1)[1].split("_cutoff.",1)[0]
    day = file_data[i].split("cutoff.",1)[1].split("_idx.",1)[0]
    
    cm_name = file_data[i].split("run02/",1)[1]
    print(input_function)
    save_file = "/home/xiaoyi/run02/%s"%cm_name
   
    if input_function=='flat':
        amp = 1
        order = 0
        
    
    elif input_function[:8]=='flat+sin':
        a = input_function.split("flat+sin.",1)[1]
        amp = float(a.split(",",1)[0])
        order = 4 #int(a.split(",",1)[1])
    
    elif input_function[5:9] == '+sin':
        amp = 0.1
        order = 4     
    else:
        amp = float(input_function.split("x",1)[0])
        if input_function.split("x",1)[1] == "":
            order = 1
        else:
            order = int(input_function.split("x",1)[1])
    
    order_array.append(order)
    amp_array.append(amp)
    day_range_array.append(day)
    
    sim_data = sorted(glob.glob("%s/sim_*"%file_data[i]))
    
    p_value = []
    sig_value = []
    
    
    param_o0 = []
    param_o1 = []
    param_o2 = []
    param_o3 = []
    param_sin = []
   
    chi2_list = []
    for j in range(len(sim_data)):
        sim = sim_data[j][-2:]
        print(sim)
        
        
        result = PCA_result(season,freq,array,sim_data[j])
            
        if result is None:
            print("No data!")
            
        else:
                
            p_value.append(result[0])
            sig_value.append(result[1])
            
            param_o0.append(result[2])
            param_o1.append(result[3])
            param_o2.append(result[4])
            param_o3.append(result[5])
            param_sin.append(result[6])
            chi2_list.append(result[7])

    param_o0 = np.array(param_o0)
    param_o1 = np.array(param_o1)
    param_o2 = np.array(param_o2)
    param_o3 = np.array(param_o3)
    param_sin = np.array(param_sin)  
    chi2_list = np.array(chi2_list)

    fig, axs = plt.subplots(1, 1,figsize=(8,5))
    plt.subplots_adjust(left=None, bottom=None, right=None, top=None, wspace=None, hspace=0.5)

    axs.hist(param_o0[:,0],bins=10,edgecolor='black', linewidth=1.0,color='yellow')
    axs.set_title("Parameter 1 of order 0 polynomial fit")


    plt.savefig("%s/param_o0_hits.png"%save_file)
    plt.show()
    
    fig, axs = plt.subplots(1, 2,figsize=(17,5))
    plt.subplots_adjust(left=None, bottom=None, right=None, top=None, wspace=None, hspace=0.5)

    axs[0].hist(param_o1[:,0],bins=10,edgecolor='black', linewidth=1.0,color='yellow')
    axs[0].set_title("Parameter 1 of order 1 polynomial fit")



    axs[1].hist(param_o1[:,1],bins=10,edgecolor='black', linewidth=1.0,color='blue')
    axs[1].set_title("Parameter 2 of order 1 polynomial fit")

   
    plt.savefig("%s/param_o1_hits.png"%save_file)
    plt.show()
    
    
    
    fig, axs = plt.subplots(1, 3,figsize=(25,5))
    plt.subplots_adjust(left=None, bottom=None, right=None, top=None, wspace=None, hspace=0.5)

    axs[0].hist(param_o2[:,0],bins=10,edgecolor='black', linewidth=1.0,color='yellow')
    axs[0].set_title("Parameter 1 of order 2 polynomial fit")



    axs[1].hist(param_o2[:,1],bins=10,edgecolor='black', linewidth=1.0,color='blue')
    axs[1].set_title("Parameter 2 of order 2 polynomial fit")

    axs[2].hist(param_o2[:,2],bins=10,edgecolor='black', linewidth=1.0,color='red')
    axs[2].set_title("Parameter 3 of order 2 polynomial fit")

    plt.savefig("%s/param_o2_hits.png"%save_file)
    plt.show()
    
    
    fig, axs = plt.subplots(1, 4,figsize=(33,5))
    plt.subplots_adjust(left=None, bottom=None, right=None, top=None, wspace=None, hspace=0.5)

    axs[0].hist(param_o3[:,0],bins=10,edgecolor='black', linewidth=1.0,color='yellow')
    axs[0].set_title("Parameter 1 of order 3 polynomial fit")



    axs[1].hist(param_o3[:,1],bins=10,edgecolor='black', linewidth=1.0,color='blue')
    axs[1].set_title("Parameter 2 of order 3 polynomial fit")

    axs[2].hist(param_o3[:,2],bins=10,edgecolor='black', linewidth=1.0,color='red')
    axs[2].set_title("Parameter 3 of order 3 polynomial fit")
    
    
    axs[3].hist(param_o3[:,3],bins=10,edgecolor='black', linewidth=1.0,color='green')
    axs[3].set_title("Parameter 4 of order 3 polynomial fit")


    plt.savefig("%s/param_o3_hits.png"%save_file)
    plt.show()
    
    
    fig, axs = plt.subplots(1, 4,figsize=(33,5))
    plt.subplots_adjust(left=None, bottom=None, right=None, top=None, wspace=None, hspace=0.5)

    axs[0].hist(param_o3[:,0],bins=10,edgecolor='black', linewidth=1.0,color='yellow')
    axs[0].set_title("Parameter 1 of sine fit")



    axs[1].hist(param_sin[:,1],bins=10,edgecolor='black', linewidth=1.0,color='blue')
    axs[1].set_title("Parameter 2 of sine fit")

    axs[2].hist(param_sin[:,2],bins=10,edgecolor='black', linewidth=1.0,color='red')
    axs[2].set_title("Parameter 3 of sine fit")
    
    
    axs[3].hist(param_sin[:,3],bins=10,edgecolor='black', linewidth=1.0,color='green')
    axs[3].set_title("Parameter 4 of sine fit")


    plt.savefig("%s/param_sin_hits.png"%save_file)
    plt.show()

    sig_1 = np.full(len(param_o0[:,0]),0)
    sig_1[np.isinf(np.array(sig_value)[:,0])==True] = 1 
    sig_2 = np.full(len(param_o0[:,0]),0)
    sig_2[np.isinf(np.array(sig_value)[:,1])==True] = 2
    sig_3 = np.full(len(param_o0[:,0]),0)
    sig_3[np.isinf(np.array(sig_value)[:,2])==True] = 3 
    sig_4 = np.full(len(param_o0[:,0]),0)
    sig_4[np.isinf(np.array(sig_value)[:,3])==True] = 4
    
    print(sig_1,sig_2,sig_3,sig_4)


    sig_all = np.array(sig_value)[:,0]*np.array(sig_value)[:,1]*np.array(sig_value)[:,2]*np.array(sig_value)[:,3]
    
    print(sig_all)
        
    per_flat = len(sig_all[np.isinf(sig_all)==True])/len(sim_data)
    
    if order<4 and order>1:
        
        per_det_1 = len(np.array(sig_value)[:,int(order-1)][np.isinf(np.array(sig_value)[:,int(order-1)])==True])/len(sim_data)
        per_det_2 = len(np.array(sig_value)[:,int(order-2)][np.isinf(np.array(sig_value)[:,int(order-2)])==True])/len(sim_data)
        per_det = per_det_1-per_det_2
    elif order ==1:
        per_det = (len(np.array(sig_value)[:,0][np.isinf(np.array(sig_value)[:,0])==True])/len(sim_data))
    elif order==0:
        per_det = 1-(len(np.array(sig_value)[:,0][np.isinf(np.array(sig_value)[:,0])==True])/len(sim_data))
        
    else:
        
        per_det = len(np.array(sig_value)[:,3][np.isinf(np.array(sig_value)[:,3])==True])/len(sim_data)
    
    per_flat_array.append(per_flat)
    per_det_array.append(per_det)
    
    print(cm_name,order,amp,per_flat,per_det)
    np.savetxt("/home/xiaoyi/run02/%s/info.txt"%cm_name,[order,amp,per_flat,per_det])
    np.savetxt("/home/xiaoyi/run02/%s/chi2.txt"%cm_name,np.vstack(((chi2_list[:,0]).T,(chi2_list[:,1]).T,(chi2_list[:,2]).T,(chi2_list[:,3]).T)).T)

    plt.figure(figsize=(15,8))
    plt.plot(np.arange(len(sig_1)),sig_1,'bo')
    plt.plot(np.arange(len(sig_1)),sig_2,'ro')
    plt.plot(np.arange(len(sig_1)),sig_3,'yo')
    plt.plot(np.arange(len(sig_1)),sig_4,'go')
    plt.ylim(0.5,4.5)
    plt.xlabel("# simulation")
    plt.ylabel("Detected Order")
    plt.title("%f detected %f correct order detected"%(per_flat,per_det),fontsize=18)
    plt.savefig("%s/detect.png"%save_file)
    plt.show()

np.savetxt("/home/xiaoyi/run02/info.txt",np.vstack((np.array(order_array).T,np.array(amp_array).T,np.array(day_range_array).T,np.array(per_flat_array).T,np.array(per_det_array).T)).T,fmt="%s")
           

order = [0,1,2,3,4]
order_per_1 = [np.mean(per_flat_array[order_array==0]),np.mean(per_flat_array[order_array==1]),np.mean(per_flat_array[order_array==2]),np.mean(per_flat_array[order_array==2]),np.mean(per_flat_array[order_array==4])]
order_per_1_unc = [np.std(per_flat_array[order_array==0]),np.std(per_flat_array[order_array==1]),np.std(per_flat_array[order_array==2]),np.std(per_flat_array[order_array==3]),np.std(per_flat_array[order_array==4])]

order_per_2 = [np.mean(per_det_array[order_array==0]),np.mean(per_det_array[order_array==1]),np.mean(per_det_array[order_array==2]),np.mean(per_det_array[order==3]),np.mean(per_det_array[order==4])]
order_per_2_unc = [np.std(per_det_array[order_array==0]),np.std(per_det_array[order_array==1]),np.std(per_det_array[order_array==2]),np.std(per_det_array[order_array==3]),np.std(per_det_array[order_array==4])]

plt.errorbar(order,order_per_1,yerr = order_per_1_unc,fmt='o')
plt.title("Fraction of common-mode detection")
plt.ylabel("Fraction of common-mode detection")
plt.xlabel("Input common mode order")
plt.savefig("/home/xiaoyi/run02/order_per_det.png")
plt.show()
           
plt.errorbar(order,order_per_2,yerr = order_per_2_unc,fmt='o')
plt.title("Fraction of correct common-mode detection")
plt.ylabel("Fraction of correct common-mode detection")
plt.xlabel("Input common mode order")
plt.savefig("/home/xiaoyi/run02/order_per_cor.png")
plt.show()
           
           
    
amp = [0.1,0.05,0.03,0.02,0.01]  
                     
amp_per_1 = [np.mean(per_flat_array[amp_array==0.1]),np.mean(per_flat_array[amp_array==0.05]),np.mean(per_flat_array[amp_array==0.03]),np.mean(per_flat_array[amp_array==0.02]),np.mean(per_flat_array[amp_array==0.01])]
amp_per_1_unc = [np.std(per_flat_array[amp_array==0.1]),np.std(per_flat_array[amp_array==0.05]),np.std(per_flat_array[amp_array==0.03]),np.std(per_flat_array[amp_array==0.02]),np.std(per_flat_array[amp_array==0.01])]

amp_per_2 = [np.mean(per_det_array[amp_array==0.1]),np.mean(per_det_array[amp_array==0.05]),np.mean(per_det_array[amp_array==0.03]),np.mean(per_det_array[amp_array==0.02]),np.mean(per_det_array[amp_array==0.01])]
amp_per_2_unc = [np.std(per_det_array[amp_array==0.1]),np.std(per_det_array[amp_array==0.05]),np.std(per_det_array[amp_array==0.03]),np.std(per_det_array[amp_array==0.02]),np.std(per_det_array[amp_array==0.01])]

plt.errorbar(amp,amp_per_1,yerr = amp_per_1_unc,fmt='o')
plt.title("Fraction of common-mode detection")
plt.ylabel("Fraction of common-mode detection")
plt.xlabel("Input common mode amplitude")
plt.savefig("/home/xiaoyi/run02/amp_per_det.png")
plt.show()
           
plt.errorbar(amp,amp_per_2,yerr = amp_per_2_unc,fmt='o')
plt.title("Fraction of correct common-mode detection")
plt.ylabel("Fraction of correct common-mode detection")
plt.xlabel("Input common mode amplitude")
plt.savefig("/home/xiaoyi/run02/amp_per_cor.png")
plt.show()

           
  
    

