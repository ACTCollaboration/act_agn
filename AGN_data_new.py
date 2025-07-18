import numpy as np
#from pixell import enmap, utils, uharm, analysis
import glob
import sys
from pixell import enmap
from pixell import utils
from pixell import uharm
from pixell import analysis

import numpy as np
from pixell import enmap, utils, uharm, analysis
import glob 
import sys

import warnings
warnings.filterwarnings("ignore")


def smooth_spec(ps2d, smooth=5, roll=True):
    # Smooth the power spectral
    if roll:
        # This is Sievers's trick.
        for i in range(smooth):
            ps2d += np.roll(ps2d,1,axis=0) + np.roll(ps2d,-1,axis=0) +\
                    np.roll(ps2d,1,axis=1) + np.roll(ps2d,-1,axis=1)
            ps2d /= 5
    else:
        ps2d = enmap.upgrade(enmap.downgrade(ps2d, smooth, inclusive=True),
                             smooth, inclusive=True, oshape=ps2d.shape)
    return ps2d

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
   
def apply_filter(file_map, file_hits, ar, freq, time, pos, beam_dir, src_mask_size=5,
                 apod_size=10, src_mask_method="mask", prefix="",
                 white_noise=0, inject_src=0):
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

	# Scale everything to radians.
	src_mask_size *= utils.arcmin
	apod_size *= utils.arcmin
	pos = np.array(pos) * utils.degree

	# Setup beam
	year = year_idt(time)
	beam_centre = np.loadtxt("/Users/angelama/band_centres.txt",unpack=True) #from Table 1 in Carlos et al.+2023, transit paper
	nu_synch = beam_centre[3,:][(beam_centre[0,:]==int(freq))&(beam_centre[1,:]==int(ar))][0] #synchrotron effective frequency as the ban
	
	cyear = "20" if int(year) > 20 else year # Since s21 and s22 use s20 beams.
	if int(cyear) > 16:
		beam_tform_1d = np.loadtxt(\
          "%s/s%s_pa%s_f%s_night_beam_tform_instant_corr.txt" %\
          (beam_dir, cyear, ar, freq)).T[1]
	else:
		beam_tform_1d = np.loadtxt(\
          "%s/b20190809_s%s_pa%s_f%s_nohwp_night_beam_tform_instant_corr.txt" %\
          (beam_dir, cyear, ar, freq)).T[1]

	beam_tform_1d = beam_tform_1d / np.max(beam_tform_1d)
	uht  = uharm.UHT(imap.shape, imap.wcs)
	beam_tform_2d = uht.lprof2hprof(beam_tform_1d)


	# Unit conversion
	fconv  = utils.dplanck(nu_synch*1e9)/1e3

	# Set up noise model.
	dist = enmap.distance_from(imap.shape, imap.wcs, [[pos[0]], [pos[1]]])

	if src_mask_method == "mask":
		mask = dist >= src_mask_size
	else:
		mask = np.ones_like(imap, dtype=bool)
	apod_mask = enmap.apod_mask(mask & (hits > 0), width=apod_size)
	map_masked = imap * apod_mask

	if src_mask_method == "paint":
		map_masked = enmap.inpaint(map, dist < src_mask_size)
		
    # N.B. Verified that using (hits*mask) in denominator does not change
    # results.
	ps2d   = np.abs(uht.map2harm(map_masked*hits**0.5))**2/np.mean(hits>0)
	ps2d   = smooth_spec(ps2d, smooth=5, roll=True) # Sievers's routine.
	iN     = 1 / (ps2d / map_masked.pixsize())

    # Apply matched filter
	rho, kappa = analysis.matched_filter_constcorr_dual(
                     map * fconv, beam_tform_2d, hits / fconv**2, iN, uht)

    # Avoid dividing by small numbers in unhit areas
	kappa = np.maximum(kappa, np.max(kappa)*0.1)

    # Calculate flux map and extract flux.
	flux_map  = rho/kappa
	dflux_map = kappa**-0.5
	flux  = flux_map.at(pos)[0]
	dflux = dflux_map.at(pos)[0]

        
	print("Flux for %s at f%s ar%s at t = %i: %6.2f ± %5.2f (%4.1fσ) mJy" % (name,freq,ar,time,flux, dflux, flux/dflux))
 
	return flux, dflux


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
map_directory = "/Users/angelama" # where the raw maps are
save_file = "/Users/angelama"   # location to save the light curves

# Get all raw maps for the source
file = sorted(glob.glob("%s/test_%s_dy1_s/%s_f%s_ar%s_*.fits" %
                        (map_directory, name, name, freq, ar)))
#print(file)
# Filter raw maps and measure source brightness for each map
final_data = []
for filename in file:
	#try:

		# define file directory and time
		#print(time)
		time = int(filename[-15:-5])
		print(time)
		file_map = filename
		file_hits = "%s/test_%s_dy1_s/hits_%s_f%s_ar%s_%i.fits" % (map_directory, name, name, freq, ar, time)
		
		if time > 1488326400:
			beam_file = "%s/20230902_beams"%save_file #new dr6v4 beam (/projects/ACT/adriaand/beams/20230902_beams)
		else:
			beam_file = "%s/190809"%save_file #/projects/ACT/ahincks/beams/190809
    

		reject,reject_con,reject_con2,reject_m = reject_badmap(file_hits,time,ra,dec)
		
		pos   = np.array([dec, ra])
		Map_result, Result_unc = apply_filter(file_map, file_hits, ar, freq, time, pos, beam_file, src_mask_size=4, apod_size=10, src_mask_method="mask", prefix="", white_noise=0, inject_src=0)
		product = [time, Map_result, Result_unc, reject, reject_con, reject_con2, reject_m]
		
		final_data.append(product)
	#except:
	#	pass

np.savetxt("%s/%s/light_curve_%s_f%s_ar%s_corr_mask.txt" % (save_file, name, name, freq, ar), np.array(final_data), fmt="%s",delimiter=' ')                          
