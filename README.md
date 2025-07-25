# AGN_ACT
The code pipeline of light curve generation and analysis for AGNs.
Name of the code| purpose| Description
| :---: | :---: | :---: |
maps_13.py|Map Making|Generate the slurm script for generating thumbnail maps and corresponding light curves from the maps, text files for one-day map selection, and start time of maps to make maps for given source, frequency and array from S13 to S16. (Dataset: mr3f)
maps_17.py|Map Making|Generate the slurm script for generating thumbnail maps and corresponding light curves from the maps, and start time of maps to make maps for given source and frequency from S17 to S22. (Dataset: dr6v4)
tod2map2.py|Map Making|Code create the thumbnail one-day maps (reference)
get_script.slurm|Map Making|The user input the name and location of the source (ra,dec) (in the script), the script call the above map making python code and output the ten slurm files that calls the map (1-day) making code (tod2map2.py)
submit.sh|Map Making|Bash script submit the slurm script (get_script.slurm) to the server, which calls the map (1-day) making code (tod2map2.py) and creates the one-day maps in scratch
| --- | --- | --- |
AGN_data_new.py|Light curve|Extract the brightness of the central source in the map after apply the matched filter, also rejected the maps with bad pixels near or at the source
data.slurm|Light curve|SLURM script to run AGN_data_new.py to get the light curve for each sources acrossing all frequncies and arrays
get_data.sh|Light curve|Script submitting data.slurm for all sources on the cluster
Light_curve.ipynb|Light curve| Rejected the data points by visual inspection and generate the light curve image and data with consideration of rejected data points
| --- | --- | --- |
PCA_simulated.py|PCA|Get the common mode for simulated light curve
PCA.ipynb|PCA|Get the common mode for light curve of all sources
| --- | --- | --- |
stat_prop.ipynb|Stats|Get the statistical property of the light curves (structure function, variability index, etc.)
Hist_summary.ipynb|Stats|Generate histogram for statistical property
