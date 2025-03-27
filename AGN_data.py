import numpy as np
from pixell import enmap, utils, uharm, analysis
import glob 
import sys


def smooth_spec(ps2d, smooth=5):
  # Smooth the power spectral

	return enmap.upgrade(enmap.downgrade(ps2d, smooth, inclusive=True), smooth, inclusive=True, oshape=ps2d.shape)

def year_idt(time):
  # Identify season of the tod

	if time <= 1393632000:
		year = "13"

	elif time <= 1422748800:
		year = "14"

	elif time <= 1456790400:
		year = "15"

	elif time <= 1488326400:
		year = "16"

	elif time <= 1519862400:
		year = "17"

	elif time <= 1548979200:
		year = "18"

	elif time <= 1580515200:
		year = "19"

	elif time <= 1611446400:
		year = "20"

	elif time <= 1646092800:
		year = "21"

	elif time > 1646092800:
		year = "22"

	return year
   
def apply_filter(file_map,file_hits,beam_file,map_directory,name,freq,ar,time,save,ra,dec):
	# Define the noise model with hits and filtered the map (most of the code are provide by Sigurd and Carlos)

	imap = enmap.read_map(file_map)[0]
	hits = enmap.read_map(file_hits)

  # Remove outermost two pixels, which seem to be buggy
	imap = imap[2:-2,2:-2]
	hits = hits[2:-2,2:-2]

	# Unapply pixel window. Apodize before to be safe
	apod = enmap.apod_mask(hits>0, 10*utils.arcmin)
	map  = enmap.unapply_window(apod*imap, order=1)
	uht  = uharm.UHT(map.shape, map.wcs)

	#enplot.show(enplot.plot(map,colorbar = True))
	#enplot.show(enplot.plot(hits,colorbar = True))

	# Setup beam
	year = year_idt(time)
	beam_centre = np.loadtxt("/home/xm9927/band_centres.txt",unpack=True) #from Table 1 in Carlos et al.+2023, transit paper
	nu_RJ = beam_centre[2,:][(beam_centre[0,:]==int(freq))&(beam_centre[1,:]==int(ar))][0] #RJ bandpass center (nu_0)
	nu_synch = beam_centre[3,:][(beam_centre[0,:]==int(freq))&(beam_centre[1,:]==int(ar))][0] #synchrotron effective frequency as the ban
	
	if int(year)>16:
		if int(year) > 20:
			# Beam for s21 and s22 is not available, use s20 beam instead
			beam1d = np.loadtxt("%s/s20_pa%s_f%s_night_beam_tform_instant_corr.txt"%(beam_file,ar,freq)).T[1] #corrected beam
		else:
			beam1d = np.loadtxt("%s/s%s_pa%s_f%s_night_beam_tform_instant_corr.txt"%(beam_file,year,ar,freq)).T[1]
		beam1d = beam1d/np.max(beam1d)
		beam2d = uht.lprof2hprof(beam1d)
	else:
		beam1d = np.loadtxt("%s/b20190809_s%s_pa%s_f%s_nohwp_night_beam_tform_instant_corr.txt"%(beam_file,year,ar,freq)).T[1]
		beam1d = beam1d/np.max(beam1d)
		beam2d = uht.lprof2hprof(beam1d)
	
	# Set up noise model
	ps2d   = np.abs(uht.map2harm(map*hits**0.5))**2/np.mean(hits>0)
	ps2d   = smooth_spec(ps2d)
	iN     = 1/(ps2d/map.pixsize())

	# Unit conversion
	fconv  = utils.dplanck(nu_synch*1e9)/1e3

	# Apply matched filter
	rho, kappa = analysis.matched_filter_constcorr_dual(map*fconv, beam2d, hits/fconv**2, iN, uht)

	# Avoid dividing by small numbers in unhit areas
	kappa = np.maximum(kappa, np.max(kappa)*0.1)

	# Calculate flux map
	flux_map  = rho/kappa
	dflux_map = kappa**-0.5
	snr_map   = flux_map/dflux_map


	# Source flux
	pos   = np.array([dec, ra]) * utils.degree
	flux  = flux_map.at(pos)
	dflux = dflux_map.at(pos)

	#enplot.show(enplot.plot(flux_map,colorbar = True))
	#enplot.show(enplot.plot(snr_map,colorbar = True))
  
  #save the filtere map
	if save==True:
		enmap.write_map("%s/test_%s_dy1_s/filter_%s_f%s_ar%s_%i.fits"%(map_directory, name, name, freq, ar,time),flux_map)
 
	print("Flux for %s at f%s ar%s at t = %i: %6.2f ± %5.2f (%4.1fσ) mJy" % (name,freq,ar,time,flux, dflux, flux/dflux))
 
	return flux,dflux


def reject_badmap(file_hits,time,ra,dec):
  # Find the bad map with hits
  
	hits = enmap.read_map(file_hits)
      
	# Reject maps according to hits maps
	hits_center = hits[100:140, 100:140]
	hits_center_2 = hits[114:124, 114:124]

	reject = 1
	reject_con = 0
	reject_con2 = 0
	reject_m = 1 #set extra column that indicates later manually rejection
	pos   = np.array([dec, ra]) * utils.degree
	if hits.at(pos) <= 10:
		# missing hits at the soruce
		reject = 0
		reject_con = 1
		reject_con2 = hits[119, 119]
		print("REJECT due to center hits")

	elif len(hits_center_2[hits_center_2 <= 10]) >= 30:
		# missing hits/strips close to the soruce
		reject = 0
		reject_con = 2
		reject_con2 = len(hits_center_2[hits_center_2 <= 10])
		print("REJECT due to center 10*10 hits")

	elif len(hits_center[hits_center <= 10]) >= 800:
		# cutting edge near the source
		reject = 0
		reject_con = 3
		reject_con2 = len(hits_center[hits_center <= 10])
		print("REJECT due to center 40*40 hits")

	else:
		reject = 1
		reject_con = 0
		reject_con2 = 0

	# reject due to missing source at two epoches
	if time == 1502427600:
		reject = 0
		reject_con = 4
		reject_con2 = 1502427600

		print("REJECT due to missing source")

	if time == 1502341200:
		reject = 0
		reject_con = 4
		reject_con2 = 1502341200

		print("REJECT due to missing source")

	if time == 1502409600:
		reject = 0
		reject_con = 4
		reject_con2 = 1502341200

		print("REJECT due to missing source")
  
	return reject,reject_con,reject_con2,reject_m

# Input info of the source
script = sys.argv[0]
name   = sys.argv[1]
ra     = float(sys.argv[2])
dec    = float(sys.argv[3])
freq   = sys.argv[4]
ar     = sys.argv[5]

print("Getting data for",name,"f",freq,"ar",ar)

# Set the directory of the raw maps and light curve
map_directory = "/scratch/gpfs/xm9927" # where the raw maps are
save_file = "/home/xm9927"   # location to save the light curves

# Get all raw maps for the source
file = sorted(glob.glob("%s/test_%s_dy1_s/%s_f%s_ar%s_*.fits" %
                        (map_directory, name, name, freq, ar)))
print(file)
# Filter raw maps and measure source brightness for each map
final_data = []
for filename in file:
	try:

		# define file directory and time
		#print(time)
		time = int(filename[-15:-5])
		print(time)
		file_map = filename
		file_hits = "%s/test_%s_dy1_s/hits_%s_f%s_ar%s_%i.fits" % (map_directory, name, name, freq, ar, time)
		
		if time > 1488326400:
			beam_file = "/home/xm9927/20230902_beams" #new dr6v4 beam (/projects/ACT/adriaand/beams/20230902_beams)
		else:
			beam_file = "/home/xm9927/190809" #/projects/ACT/ahincks/beams/190809
    

		reject,reject_con,reject_con2,reject_m = reject_badmap(file_hits,time,ra,dec)
		Map_result, Result_unc = apply_filter(file_map,file_hits,beam_file,map_directory,name,freq,ar,time,True,ra,dec)
		product = [time, Map_result, Result_unc, reject, reject_con, reject_con2, reject_m]
		final_data.append(product)
	except:
		pass

np.savetxt("%s/%s/light_curve_%s_f%s_ar%s.txt" % (save_file, name, name, freq, ar), final_data, fmt="%s", delimiter=' ')


