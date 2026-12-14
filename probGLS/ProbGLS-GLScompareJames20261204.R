##
# Running 'probGLS' on James(Migrate Tech.) data 
# Species: ATPU
# Created: December 4, 2026
# Creators: Emily S. Runnells, Matthew Legard, Kristina R. McOmber

## Intro and Set Up ####

## Lisovski Protocol: 
# - https://geolocationmanual.vogelwarte.ch/probGLS.html#download-remote-sensed-environmental-data

## Environment Data Sets:
# - https://downloads.psl.noaa.gov/Datasets/ -> noaa.oisst.v2.highres/

## Install any needed packages. Follow Lisovski protocol for additional steps. Install GLS related packages individually.
devtools::install_github("benjamin-merkel/probGLS")

## Library. Other packages are required for Lisovski protocol 
library(probGLS)
library(dplyr)
library(here)

## Settings common to all files.

# Set latitude and longitude of James Island colony
lat.James <- 49.58
lon.James <- -53.78

## Load files
dataDir <- here("Data")
resultDir <- here(dataDir, "Results")

metadata <- here(dataDir, "ATPUmetadataJames_New.rds") # band num, arrival/departure, etc
twl <- here(dataDir, "ATPUTwlJames_New.rds") # twilight times
ATPULightJames <- here(dataDir, "ATPULightJames.rds") # raw light data
ATPUImmersionJames <- here(dataDir, "ATPUImmersionJames.rds") # wet/dry data
ATPUSSTJames <- here(dataDir, "ATPUSSTJames.rds") # tag sea surface temperature data

## To get satellite sea surface temperature data, download daily, 0.25 degree data from a NOAA website: https://www.ncei.noaa.gov/access/metadata/landing-page/bin/iso?id=gov.noaa.ncdc:C00680 OR https://psl.noaa.gov/data/gridded/data.noaa.oisst.v2.highres.html
## If it isn't there, search for "NOAA High-Resolution Sea Surface Temperature (SST) Analysis Products" or "NOAA OI SST High Resolution"
## Save the ice cover and SST files for the years you need in a sub-folder called "SST"
SSTdata <- here(dataDir,"SST")


## This creates a vector of the band numbers
individ_id <- unique(metadata$individ_id)

## Change the number in the brackets below, to work on one bird at a time
## Try with For Loop for multiple birds in one go
# for(j in 1:length(individ_id))
# {

band.number <- individ_id[j]



#### Set up light (aka lux) dataframe ####

## This is how you read in light data for one bird, based on the band number set above.
## This also changes the column headers to be the standard "Date" and "Light"
lux <- subset(ATPULightJames, individ_id == band.number, select = c(date_time, raw_light))
names(lux) <- c("Date", "Light")

## Check format of data, should be $Date: POSIXct, $Light: numeric.
# str(lux)

## Log transform data to help visualize.
luxLog <- lux
luxLog$Light  <- log(luxLog$Light+0.0001) + abs(min(log(luxLog$Light+0.0001)))


#### Call arrival,departure, deploy & retrieve dates ####

## Grab arrival and departure dates from the metadata file
depart <- metadata$departure[metadata$individ_id == band.number]
arrival <- metadata$arrival[metadata$individ_id == band.number]

## Assume first day of data is deploy and last day is retrieve
deploy.t <- lux$Date[1]
deploy.d <- format(as.POSIXct(deploy.t, format = '%Y-%m-%d %H:%M:%S'), format = "%Y-%m-%d")
retrieve.t <- last(lux$Date)
retrieve.d <- format(as.POSIXct(retrieve.t, format = '%Y-%m-%d %H:%M:%S'), format = "%Y-%m-%d")



#### Set Twilight Threshold. ####

## SEATRACK did this and it is saved to the metadata file
threshold <- metadata$light_threshold[metadata$individ_id == band.number]



### Define Sunrise/Sunset Times. ####

## SEATRACK did this and it is in the metadata file
## Call from the metadata file
twl.gl <- subset(twl, individ_id == band.number, select = c(tfirst, tsecond, twl_type))
twl.gl <- rename(twl.gl, type = twl_type, tFirst = tfirst, tSecond = tsecond)
twl.gl$type <- as.numeric(twl.gl$type)
twl.gl <- twl.gl[twl.gl$tFirst >= depart & twl.gl$tSecond <= arrival, ]



## Loading in immersion data ####

## Read in immersion data
dat.act <- subset(ATPUImmersionJames, individ_id == band.number, select = c(date_time, conductivity))

## datetime object needs to be in POSIXct, UTC time zone and must be called 'dtime' and needs to be cut   to arrival and departure dates
names(dat.act) <- c("dtime", "wetdry")
dat.act$dtime <- as.POSIXct(strptime(dat.act$dtime, format = "%Y-%m-%d %H:%M:%S"),tz='GMT')
dat.act$wetdry <- as.integer
dat.act <- dat.act[dat.act$dtime >= depart & dat.act$dtime <= arrival, ]
act <- na.omit(dat.act)


## Use wet/dry to estimate behavior ####

## Dry speed estimates based on ATPU study (Pennycuick, 1997) and using same method as Buckingham et al, 2022. (max speed expected (mps), SD, max allowed. See Runnells et al. 2024 for details.  

speed_dry  = c(17.6, 0.2, 18.6)

sd <- data.frame(speed=seq(0,35,0.1),prob=dnorm(seq(0,35,0.1),speed_dry[1],speed_dry[2]))
sd$prob <- sd$prob/max(sd$prob)
sd$prob[sd$speed<speed_dry[1]] <- 1


## Wet speed based loosely on currents 

speed_wet  = c(1, 1.3, 5) 

sw <- data.frame(speed=seq(0,35,0.1),prob=dnorm(seq(0,35,0.1),speed_wet[1],speed_wet[2]))
sw$prob <- sw$prob/max(sw$prob)
sw$prob[sw$speed<speed_wet[1]] <- 1


## 8) Temperature Data ####

# Subset for the one bird
dat.sst.only <- subset(ATPUSSTJames, individ_id == band.number)


## Determine average daily SST value recorded by the logger and outliers.
min.SST <- min(dat.sst.only$wet_min)
max.SST <- max(dat.sst.only$wet_max)

## Put those numbers in as the range in below script.
sst <- sst_deduction(datetime = dat.sst.only$date_time, temp = dat.sst.only$wet_mean, temp.range = c(min.SST,max.SST))


## Determine standard deviation for tag SST measurement.
dat.sst.day <- dat.sst.only
dat.sst.only <- dat.sst.day[dat.sst.only$date_time > depart & dat.sst.only$date_time < arrival, ]

dat.sst.day <- filter(dat.sst.day, wet_mean < 15) # Only keep SST values below a certain value.
dat.sst.day$day <- date(dat.sst.day$date_time) # Add new column with date. 
sstdays <- unique(dat.sst.day$day) # Finds all unique days in data set. 
SSTcalc <- data.frame(sstdays)
names(SSTcalc) <- c("day")
SSTcalc$sd <- NA
SSTcalc$nsample <- NA

for(i in 1:nrow(SSTcalc)) {
  
  x <- SSTcalc$day[i]
  SSTcalc$nsample[i] <- length(which(dat.sst.day$day==x))
  SSTcalc$sd[i] <- sd(dat.sst.day$wet_min[which(dat.sst.day$day==x)])
  
}

# calculate central tendencies of the reliable sd values
median(SSTcalc$sd[which(SSTcalc$nsample == 3)])
SSTsd <- mean(SSTcalc$sd[which(SSTcalc$nsample == 3)])



## Set solar angle range ####
sol.min <- (min(metadata$sol_angle)-1)
sol.max <- (max(metadata$sol_angle)+1)


## 9) ProbGLS Calibration & Run model ####

## If loading in files previously generated use these lines 
# act <- readRDS(file.path(dir,paste(band.number,"/wetdry.Rds", sep = "")))
# twl.gl <- readRDS(file.path(dir,paste(band.number,"/twlgl.Rds", sep = "")))

# Estimate the assumed error around a twilight event as log-normal distribution. The parameters used here are chosen as they resemble the twilight error structure of open habitat species.

# tw.err.dist <- twilight_error_estimation(shape = 2.00, scale = 1.00, delay = 0)

# Steps to change for each bird: tagging and retrieval date (make sure in GMT), twl.gl & act
# Maybe boundary box. Check NOAA OI location. 

pr   <- prob_algorithm(trn                         = twl.gl, 
                       sensor                      = sst, 
                       act                         = act, 
                       tagging.date                = deploy.t, 
                       retrieval.date              = retrieve.t, 
                       loess.quartile              = NULL, 
                       tagging.location            = c(lon.James,lat.James),    # change to your lat long!
                       particle.number             = 2000, 
                       iteration.number            = 100,
                       sunrise.sd                  = tw.err.dist,
                       sunset.sd                   = tw.err.dist,
                       range.solar                 = c(sol.min, sol.max),  # changed from -6,-3, set based on SEATRACK estimates
                       boundary.box                = c(-85,-1,25,70),
                       speed.dry                   = c(17.6,0.2,18.6),      
                       speed.wet                   = c(1,1.3,5), 
                       sst.sd                      = SSTsd,                
                       max.sst.diff                = 2,          
                       east.west.comp              = F,
                       land.mask                   = T, 
                       ice.conc.cutoff             = 1, 
                       tol                         = 0.08,
                       wetdry.resolution           = 30,   
                       distance.method             = "ellipsoid",
                       NOAA.OI.location            = SSTData)



## Saving ProbGLS model output ####

saveRDS(pr, file = file.path(resultDir, paste(band.number,"probGLS_output.rds", sep = "")))

## End the big For Loop going through all the birds (uncomment the next line if you're loopin'!)
# }







