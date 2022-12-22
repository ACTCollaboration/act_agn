# AGN_ACT
The code pipeline of light curve generation and analysis for AGNs.
Name of the code| purpose| Description
| :---: | :---: | :---: |
maps_13.py|Map Making|Generate the slurm script, text files for one-day map selection, and start time of maps to make maps for given source, frequency and array from S13 to S16. (Dataset: mr3f)
maps_17v2.py|Map Making|Generate the slurm script, text files for one-day map selection, and start time of maps to make maps for given source and frequency from S17 to S20. (Dataset: dr6v3)
tod2map2.py|Map Making|Code create the small one-day maps (reference)
get_script.slurm|Map Making|The user input the name and location of the source (ra,dec) (in the script), the script use the above map making python code and output the ten slurm files that calls the map (1-day) making code (tod2map2.py)
submit.sh|Map Making|Bash script submit the slurm script (get_script.slurm) to the server, which calls the map (1-day) making code (tod2map2.py) and creates the one-day maps in scratch
| --- | --- | --- |
data.py|Light curve|Extract the brightness of the central source in the map after apply the matched filter
Filter.py|Light curve|Apply matched filter to one-day maps
Filter_zp.py|Light curve|Apply matched filter to one-day maps with 16 times zero-padding in Fourier space
rejected_maps.py|Light curve|Rejected data points according to the hits maps
Light_curve.ipynb|Light curve| Rejected the data points by visual inspection and generate the light curve image and data with consideration of rejected data points
| --- | --- | --- |
PCA_simulated.py|PCA|Get the common mode for simulated light curve
PCA.ipynb|PCA|Get the common mode for light curve of all sources
| --- | --- | --- |
stat_prop.ipynb|Stats|Get the statistical property of the light curves (structure function, variability index, etc.)
Hist_summary.ipynb|Stats|Generate histogram for statistical property
