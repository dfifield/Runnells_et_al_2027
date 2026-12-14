library(move)
library(adehabitatHR)
library(tidyverse)
library(hms)
library(here)
library(sf)
library(geosphere)
library(GeoLight)
library(leaflet)
library(leafem)
library(terra)
library(htmltools)
library(openxlsx)
library(fuzzyjoin)
library(TwGeos)
library(patchwork)
library(rnaturalearth)

options(warn=1) # Show warnings when they occur.

baseDir <- here()
dataDir <- here("Data")
GISDir <- here("GIS")
shapeDir <- here(GISDir, "Shapefiles")
resultDir <- here("Results")
rawDataDir <- here(dataDir, "Raw") # light, immersion, twilight, and metadata
genDataDir <- here(dataDir, "Generated") # generated data including GeoLight output
finalDatDir <- here(genDataDir, "By_method") # positions from all methods from DropBox
jamesDataDir <- here(rawDataDir, "James Island ATPU Data") # James Is raw data
gullDataDir <- here(rawDataDir, "Gull Island ATPU Data") # Gull Is raw data

# files
posFileLoc <- here(genDataDir, "positions.rds") # Created by 0.2_Read_posn_data.Rmd
twlFile <- here(genDataDir, "twilights.rda")
methMetricsFile <- here(genDataDir, "method_metrics.rds")      # method metrics
iterMetricsFile <- here(genDataDir, "iteration_metrics.rds")        # iteration metrics
allMetricsFile <- here(genDataDir, "all_metrics.rds") # both metrics combined

# Settings for GeoLight analysis
pos.limits <- list(long = c(min = -85, max = -1), lat = c(min = 25, max = 70))
equi.remove.summer.side <- 15
equi.remove.winter.side <- 28

#### Settings for comparison metrics ####
redo.method.metrics <- TRUE # redo metric calculations or use saved?
redo.iter.metrics <- TRUE

MaxDiffTime <- 43200 # 12 hours (in seconds) used to match posn time to twilight times for some methods
MaxMidnightDiff <- 3600 # For correcting TwilightFree position time corner case. 1 hour
nKernGrid <- 200 # number of cells in kernel grid. Default is 60 which may be too low
iter.methods <- c("FlightR", "ProbGLS_NoSST", "ProbGLS", "SGAT") # methods that have iterations
# Labeller function for facets
dist.type.labeller <- as_labeller(
  c("mean.OWD" = "Direct Distance", "mean.lat.dist" = "Latitudinal Distance"))



# Filename and data formats
data.formats <- tribble(
  ~Method,         ~NameFormat,                      ~FileType, ~ColTypes, ~DateFormat,
  
  "FlightR",       "FlightR_output",                 "rds",     "cddccn",  NA, 
  "SGAT",          "SGAT_output",                    "rds",     NA,        NA, # remove equinox col??
  "Seatrack",      "seatrackGLS_output",             "rds",     NA,        "%Y-%m-%d %H:%M:%S", 
  "GeoLight",      "GeoLight_output",                "rds",     NA,        NA,
  "TwilightFree",  "Island_TwilightFree_all_tracks", "csv",     NA,        "%d-%m-%Y %H:%M",
  "ProbGLS",       "ProbGLS_output",                 "rds",     NA,        NA,
  "ProbGLS_NoSST", "ProbGLS_NoSST_output",           "rds",     NA,        NA
) 

islands <- c("Gull", "James")

# Create dataframe of datasets. Note there is no ProbGLS for Gull since those tags
# didn't have SST data and the ProbGLS_NoSST dataset for Gull is mis-named ProbGLS 
# so fix those things here.
datasets <- bind_rows(replicate(length(islands), data.formats, simplify = FALSE)) %>%
  mutate(Island = rep(islands, each = nrow(data.formats)),
    Method = as.factor(Method)
  ) %>%
  filter(!(Island == "Gull" & Method == "ProbGLS")) # No ProbGLS with SST on Gull


# Last good date for each individual
james_end_dates <- tribble(
  ~individ_id, ~last_date,
  "112508090", as.POSIXct("2021-05-26 11:59:59"),
  "112509805", as.POSIXct("2020-05-17 11:59:59"),
  "112509807", as.POSIXct("2020-05-18 11:59:59"),
  "112509808", as.POSIXct("2020-05-25 11:59:59"),
  "112509809", as.POSIXct("2020-05-16 11:59:59"),
  "112509811", as.POSIXct("2020-05-13 11:59:59"),
  "112509812", as.POSIXct("2020-05-17 11:59:59"),
  "112509839", as.POSIXct("2021-05-15 11:59:59"),
  "112509841", as.POSIXct("2021-05-13 11:59:59"),
  "112509842", as.POSIXct("2021-05-11 11:59:59"),
  "112509843", as.POSIXct("2021-05-08 11:59:59"),
  "112509847", as.POSIXct("2021-05-08 11:59:59"),
  "112509848", as.POSIXct("2021-05-08 11:59:59"),
  "112509849", as.POSIXct("2021-05-10 11:59:59")
)

gull_end_dates <- tribble(
  ~individ_id, ~last_date,
  "101512897", as.POSIXct("2020-05-28 11:59:59"),
  "101512898", as.POSIXct("2020-05-25 11:59:59"),
  "101512899", as.POSIXct("2020-05-25 11:59:59"),
  "101512900", as.POSIXct("2020-05-25 11:59:59"), # "Arrival date", but good till June 5
  "105519278", as.POSIXct("2020-06-02 11:59:59"),
  "105519279", as.POSIXct("2020-05-27 11:59:59"), # Additionally adjusted for flightR and SGAT
  "105519281", as.POSIXct("2020-05-22 11:59:59"),
  "105519282", as.POSIXct("2020-05-22 11:59:59"), # Prob up to May 24 is ok, but both SGAT and FlightR had difficulty with May 23
  "105519286", as.POSIXct("2020-05-19 11:59:59"),
  "105519287", as.POSIXct("2020-05-21 11:59:59"),
  "105519297", as.POSIXct("2020-05-22 11:59:59"),
  "105519298", as.POSIXct("2020-05-21 11:59:59"),
  "112508095", as.POSIXct("2020-05-30 11:59:59"),
  "112508097",  as.POSIXct("2020-05-28 11:59:59")
)

good_end_dates <- rbind(gull_end_dates, james_end_dates)

# Random dates that were problematic for some methods, so remove from all.
remove_dates <- as.POSIXct(c("2019-09-27", "2019-09-28", "2019-09-29"))

source(here("R/functions.R"))