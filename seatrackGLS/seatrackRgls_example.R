#### this is a script for reproducing seatrackRgls with atlantic puffins from James Island ####
# see: https://ninanor.github.io/seatrackRgls/index.html for documentation
# if there are any issues, please report them here: https://github.com/NINAnor/seatrackRgls/issues
# OBS! the GitHub documentation is preliminary at time of writing (December, 2026)
# A descriptive paper for this package is under development and the citation provided in 'citation("seatrackRgls")' is likely to be changed in 2027

#### Folders ####
Input <- "input"
Input_light <- paste0("Input","/light/")
Output <-  "output"


#### Packages ####
# # install/update seatrack package and dependencies

# load packages
pacman::p_load(dplyr, tidyr, data.table, readxl, lubridate, seatrackRgls, distancetocoast)

#### Process ####
## load a metadata file for all tags: 

# read in metadata file
meta <- read_excel(paste0(Input, "/metadata.xlsx"))

# create colony df
colonies <- meta %>% distinct(colony, col_lon, col_lat)

# set additional paths & load file for the filter settings used for the relevant species
# you can change these to the settings you like
filter_path <- file.path(Input, "filter_settings.xlsx")
filter_settings <- read_excel(paste0(Input, "/filter_settings.xlsx"))

# run function to prepare the calibration spreadsheet
# NOTE: this function will create the folder 'calibration_data' in Output-directory
# NOTE: it  will NOT run if you already have the folder 'calibration_data' in Output-directory
# NOTE: if re-running this part of the analysis, delete the folder 'calibration_data' beforehand 
prepare_calibration(import_directory = Input_light,
                    metadata = meta,
                    all_colony_info = colonies,
                    output_dir = Output,
                    show_filter_plots = TRUE,
                    export_calibration_template = TRUE,
                    filter_setting_list = filter_path)

# results from sun angle calibrations are provided provided, but for redoing the analysis:
# go through and choose your sun angles and fill out the calibration spreadsheet in 'calibration_data' in Output-directory
# follow guidance in Seatrack report: https://hdl.handle.net/11250/2735757

# process the positions 
process_positions(import_directory = Input,
                  calibration_data = paste0(Output, "calibration_data/","calibration.xlsx"),
                  all_colony_info = colonies,
                  output_directory = Output,
                  filter_setting_list = filter_path)

