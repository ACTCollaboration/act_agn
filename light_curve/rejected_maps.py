import numpy as np
from matplotlib.patches import Rectangle
from astropy.io import fits
from matplotlib import pyplot as plt
import glob
import datetime
import sys
import matplotlib.image as mpimg

#get source name and desired frequency for the user
script = sys.argv[0]
freq = sys.argv[1]
array = sys.argv[2] 


name_list = np.loadtxt('/home/xm9927/ACT_name_list.txt',dtype=str)
for j in range(len(name_list)):
    name = name_list[j]
    
    image_file = glob.glob('/scratch/gpfs/xm9927/test_%s_dy1_s/hits_%s_f%s_ar%s_*.fits'%(name,name,freq,array))
    
    zero_pixel= []
    time_array=[]
    rejected_final = []
    center = []
    c1 = []
    c2 = []
    
    if len(image_file)>0:
        print("Working on",j+1,"source",name)
        i=0
        while i < (len(image_file)):
            
            try:
                image = fits.open(image_file[i], ext=0)
                image_data = image[0].data
            except (TypeError,FileNotFoundError):
                i+=1
                continue
           
            hits = image_data[::-1,::-1]
            hits_center = hits[100:140,100:140]
            hits_center_2 = hits[115:125,115:125]
    
            if len(hits_center_2[hits_center_2<=10])>=30 or hits[119,119]<=10 or len(hits_center[hits_center<=10])>=800:
                rejected_final.append(int(image_file[i][-15:-5]))
                center.append(hits[119,119])
                c1.append(len(hits_center_2[hits_center_2<5]))
                c2.append(len(hits_center[hits_center<10]))
    
            time_array.append(int(image_file[i][-15:-5]))
            i+=1
            
        time_label = np.arange(min(time_array),max(time_array),2*2592000)
        date_label = []
        
        print(len(rejected_final),len(center),len(c1),len(c2))

        np.savetxt('/home/xm9927/rejected_maps_2/rejected_%s_f%s_ar%s.txt'%(name,freq,array),np.vstack((np.array(rejected_final).T,np.array(center).T,np.array(c1).T,np.array(c2).T)).T)


        for i in range(len(rejected_final)):   
            
            try:
                image_file = '/scratch/gpfs/xm9927/test_%s_dy1_s/hits_%s_f%s_ar%s_%i.fits'%(name,name,freq,array,rejected_final[i])
                image = fits.open(image_file, ext=0)
                image_data = image[0].data

            except:
                print("Cannot read hits 1!")
                continue


            #image = fits.open(image_file, ext=0)
            #image_data = image[0].data
            hits = image_data[::-1,::-1]
        

            plt.figure(figsize=(3,3),dpi=200)
            plt.imshow(hits,cmap='hot')
            plt.colorbar()
            plt.title('%i'%(rejected_final[i]))
            plt.savefig('/scratch/gpfs/xm9927/test_%s_dy1_s/hits_%s_f%s_ar%s_%i.png'%(name,name,freq,array,rejected_final[i]))
            plt.show()
    
        columns = 5
        rows = int(len(rejected_final)/columns)+1
        fig=plt.figure(figsize=(50, 50))

        for i in range(len(rejected_final)):
            image = '/scratch/gpfs/xm9927/test_%s_dy1_s/hits_%s_f%s_ar%s_%i.png'%(name,name,freq,array,rejected_final[i])
            
            time = rejected_final[i]
            
            try:
                img = mpimg.imread(image)
                fig.add_subplot(rows, columns,i+1)
                fig.tight_layout()
                plt.imshow(img)
                #plt.title("%s"%(time))
                plt.axis('off')

            except:
                print("Cannot read image 1!")
                continue

        plt.savefig("/home/xm9927/rejected_maps_2/hits_rejected_%s_f%s_ar%s.pdf"%(name,freq,array))
        plt.show()
        
        rejected_before = []
        
        try:
            with open('/home/xm9927/AGN_old_txt/Light_curve_%s_f%s_ar%s.txt'%(name,freq,array)) as file_name:
                lines = file_name.readlines()
                 
        except (FileNotFoundError,OSError,ValueError):
            continue
            
        for x in range(len(lines)):
        
            if lines[x][0] == "#":
                if int(float(lines[x][1:25])) in rejected_final:
            
                    print("common rejected map at",int(float(lines[x][1:25])))
                            
                else:
                    rejected_before.append(int(float(lines[x][1:25])))
                    print("map rejected by before only:",int(float(lines[x][1:25])))
                           
        print("There are",len(rejected_before),"maps rejected by visual inspection only")   
        
        if len(rejected_before)>0:
            for i in range(len(rejected_before)):
            
                try:
                    image_file = '/scratch/gpfs/xm9927/test_%s_dy1_s/hits_%s_f%s_ar%s_%i.fits'%(name,name,freq,array,rejected_before[i])

                    image = fits.open(image_file, ext=0)
                    image_data = image[0].data
                    hits = image_data[::-1,::-1]
                except:
                    print("Cannot find hits 2!")
                    continue
                hits_center = hits[100:140,100:140]
                hits_center_2 = hits[115:125,115:125]
                center = hits[119,119]
                c1 = len(hits_center_2[hits_center_2<5])
                c2 = len(hits_center[hits_center<10])
            
                plt.figure(figsize=(3,3),dpi=200)
                plt.imshow(hits,cmap='hot')
                plt.colorbar()
                #Rectangle((119,119),10,10,0,facecolor="None",edgecolor="b",linestyle='--')
                #Rectangle((119,119),40,40,0,facecolor="None",edgecolor="b",linestyle='--')
                plt.plot(119,119,'bx')
                plt.title('%i %i %i %i'%(rejected_before[i],center,c1,c2))
                plt.savefig('/scratch/gpfs/xm9927/test_%s_dy1_s/hits_%s_f%s_ar%s_%i.png'%(name,name,freq,array,rejected_before[i]))
                plt.show()
    
        
            columns = 5
            rows = 2*int(len(rejected_before)/columns)+1
            fig=plt.figure(figsize=(50, 50))

            for i in range(len(rejected_before)):
                image_1 = '/scratch/gpfs/xm9927/test_%s_dy1_s/hits_%s_f%s_ar%s_%i.png'%(name,name,freq,array,rejected_before[i])
                image_2 = '/scratch/gpfs/xm9927/test_%s_dy1_s/%s_f%s_ar%s_%i_orig.png'%(name,name,freq,array,rejected_before[i])
            
                try:
                    time = rejected_before[i]

                    img = mpimg.imread(image_1)
                    fig.add_subplot(rows, columns,2*i+1)
                    fig.tight_layout()
                    plt.imshow(img)
                    plt.axis('off')
                
                    img = mpimg.imread(image_2)
                    fig.add_subplot(rows, columns,2*i+2)
                    fig.tight_layout()
                    plt.imshow(img)
                    plt.title("%s"%(time))
                    plt.axis('off')

                except:
                   print("error!")
                   continue
        
            plt.savefig("/home/xm9927/rejected_maps_2/rejected_before_only_%s_f%s_ar%s.pdf"%(name,freq,array))
            plt.show()
            print("")
            print("")
                        
                    
            
            
         
        
        
