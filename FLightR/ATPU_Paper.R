#sessionInfo()
library(devtools)
#install_github("SLisovski/GeoLocTools")
library(GeoLocTools)
setupGeolocation()

##### MK Tags/Gull Island #####
meta.Gull <- read.csv(file = paste0("Gull Island ATPU Data", "/", "ATPUmetadataGull.csv"))
ids <- unique(meta.Gull$individ_id)
ID <- ids[1]

meta <- meta.Gull[meta.Gull$individ_id == ID, ]
meta$departure <- as.POSIXct(meta$departure, tz = "GMT") #need twilight times in POSIX class format
meta$arrival <- as.POSIXct(meta$arrival, tz = "GMT") 
str(meta)

# deployment and retrieval locations
lon.Gull <- meta.Gull[1, "col_lon"]
lat.Gull <- meta.Gull[1, "col_lat"]
deployed.at <- retrieved.at <- c(lon.Gull, lat.Gull)

# colony departure and arrival
date.depart <- as.POSIXct(meta$departure[1], tz = "GMT")
date.arrival <- as.POSIXct(meta$arrival[1], tz = "GMT")

# raw light data
lig.all <- read.csv(file = paste0("Gull Island ATPU Data", "/", "ATPULightGull.csv"))
lig <- lig.all[lig.all$individ_id == ID, ]
lig <- data.frame(lig[, 2], lig[, 3]) #reduce dataframe to just Date and Light
names(lig) <- c("Date", "Light")
lig$Date <- as.POSIXct(lig$Date, tz = "GMT") #need twilight times in POSIX class format
str(lig)
head(lig)

# first and last date tag was recording
date.first <- as.POSIXct(head(lig$Date, n = 1), tz = "GMT")
date.last <- as.POSIXct(tail(lig$Date, n = 1), tz = "GMT")

# inspect light image
lightImage(lig, offset = 15, zlim = c(0, 65), dt = 300) #dt is the time interval to which the data are resampled (secs). Each vertical line in the plot is a day (24 hours) of data.
tsimageDeploymentLines(lig$Date, lon = lon.Gull, lat = lat.Gull,
                       offset = 15, lwd = 3, col = adjustcolor("yellow", alpha.f = 0.5))
abline(v = c(date.depart, date.arrival), lty = c(1, 2), col = "orange", lwd = 2)
#abline(v = c(date.deploy, date.retrieve), lty = c(1, 2), col = "green", lwd = 2)
abline(v = c(date.first, date.last), lty = c(1, 2), col = "red", lwd = 2)
#lig <- subset(lig, Date >= date.depart & Date <= date.arrival)

# Twilight Annotation and Analysis
threshold <- head(meta$light_threshold, n = 1) #Threshold should be just above night values. 1.5 for Intigeo tags if no strong reason for other value. 

twl <- preprocessLight(lig, threshold, offset = 15, lmax = 65, gr.Device = 'x11') #gr.Device = 'x11' for macOSX

# Plot the edited data
tsimagePoints(twl$Twilight[!twl$Deleted], offset = 15, pch = 16, cex = 0.5,
              col = ifelse(twl$Rise[!twl$Deleted], "dodgerblue", "firebrick"))

write.csv(twl, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, ".twl_1.csv"), quote = FALSE, row.names = FALSE)
#twl <- read.csv(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, ".twl_1.csv"))
#str(twl)
#twl$Twilight <- as.POSIXct(twl$Twilight, tz = "GMT") #need twilight times in POSIX class format
#twl$Twilight3 <- as.POSIXct(twl$Twilight3, tz = "GMT") #need twilight times in POSIX class format

TAGS.twilights.raw <- twGeos2TAGS(lig, twl, threshold = threshold) #FlightR works with the ‘TAGS’ format
TAGS.twilights.raw$datetime <- format(TAGS.twilights.raw$datetime, format = "%Y-%m-%dT%T.000Z")
write.csv(TAGS.twilights.raw, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, ".TAGS_1.csv"), quote = F, row.names = F)

# calibration
FLightR.data <- get.tags.data(paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, ".TAGS_1.csv"))
#plot_slopes_by_location(Proc.data = FLightR.data, location = c(lon.Gull, lat.Gull), ylim = c(-1.5, 1.5)) #The function calculates and plots calibration slopes for sunsets and sunrises for every day of the tracking period, based on the assumption that the tag remained in the same (calibration) location all the time. Because calibration slopes reflect the adequacy of the light level measured by the device, as long as the tagged animal stayed put at the calibration location, they will vary little until the animal moves off. The function plot_slopes_by_location aims to help with the search for appropriate calibration periods (Lisovski et al 2017).
#abline(v = as.POSIXct("2020-04-29"))

Calibration.periods<-data.frame(
  calibration.start = date.arrival, calibration.stop = date.last,
  lon = lon.Gull, lat = lat.Gull)
print(Calibration.periods)

start.time <- Sys.time()
Calibration <- make.calibration(FLightR.data, Calibration.periods, model.ageing = F, plot.final = T)
save(Calibration, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_Calibration_1.RData"))
#load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_Calibration_1.RData"))
end.time <- Sys.time()
end.time - start.time #~5 min

# assign spatial extent
Grid <- make.grid(left = -85, bottom = 25, right = -1, top = 70,
                  distance.from.land.allowed.to.use = c(-50, Inf),
                  distance.from.land.allowed.to.stay = c(0, Inf))

# prepare model for run
start.time <- Sys.time()
all.in <- make.prerun.object(FLightR.data, Grid, start = c(lon.Gull, lat.Gull), Calibration = Calibration)
end.time <- Sys.time()
end.time - start.time #5-10 min
save(all.in, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRCalib_1.RData"))
#load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRCalib_1.RData"))

## SUBSET ##**************************************************************************************************************************
a <- Sys.time()
meta.Gull <- read.csv(file = paste0("Gull Island ATPU Data", "/", "ATPUmetadataGull.csv"))
ids <- unique(meta.Gull$individ_id)
for (i in 1:14){
  ID <- ids[i]
  
  meta <- meta.Gull[meta.Gull$individ_id == ID, ]
  meta$departure <- as.POSIXct(meta$departure, tz = "GMT") #need twilight times in POSIX class format
  meta$arrival <- as.POSIXct(meta$arrival, tz = "GMT") 
  str(meta)
  
  # deployment and retrieval locations
  lon.Gull <- meta.Gull[1, "col_lon"]
  lat.Gull <- meta.Gull[1, "col_lat"]
  deployed.at <- retrieved.at <- c(lon.Gull, lat.Gull)
  
  # colony departure and arrival
  date.depart <- as.POSIXct(meta$departure[1], tz = "GMT")
  date.arrival <- as.POSIXct(meta$arrival[1], tz = "GMT")
  
  # raw light data
  lig.all <- read.csv(file = paste0("Gull Island ATPU Data", "/", "ATPULightGull.csv"))
  lig <- lig.all[lig.all$individ_id == ID, ]
  lig <- data.frame(lig[, 2], lig[, 3]) #reduce dataframe to just Date and Light
  names(lig) <- c("Date", "Light")
  lig$Date <- as.POSIXct(lig$Date, tz = "GMT") #need twilight times in POSIX class format
  str(lig)
  head(lig)
  
  # first and last date tag was recording
  date.first <- as.POSIXct(head(lig$Date, n = 1), tz = "GMT")
  date.last <- as.POSIXct(tail(lig$Date, n = 1), tz = "GMT")
  
  # inspect light image
  lightImage(lig, offset = 15, zlim = c(0, 65), dt = 300) #dt is the time interval to which the data are resampled (secs). Each vertical line in the plot is a day (24 hours) of data.
  tsimageDeploymentLines(lig$Date, lon = lon.Gull, lat = lat.Gull,
                         offset = 15, lwd = 3, col = adjustcolor("yellow", alpha.f = 0.5))
  abline(v = c(date.depart, date.arrival), lty = c(1, 2), col = "orange", lwd = 2)
  #abline(v = c(date.deploy, date.retrieve), lty = c(1, 2), col = "green", lwd = 2)
  abline(v = c(date.first, date.last), lty = c(1, 2), col = "red", lwd = 2)
  #lig <- subset(lig, Date >= date.depart & Date <= date.arrival)
  
  lig.subset <- subset(lig, Date >= date.depart & Date <= date.arrival)
  threshold <- head(meta$light_threshold, n = 1) #Threshold should be just above night values. 1.5 for Intigeo tags if no strong reason for other value. 

  twl <- read.csv(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, ".twl_1.csv"))
  str(twl)
  twl$Twilight <- as.POSIXct(twl$Twilight, tz = "GMT") #need twilight times in POSIX class format
  twl$Twilight3 <- as.POSIXct(twl$Twilight3, tz = "GMT") #need twilight times in POSIX class format
  twl.subset <- subset(twl, Twilight >= date.depart & Twilight <= date.arrival) #subset out calibration periods
  write.csv(twl.subset, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, ".twl_1.subset.csv"), quote = F, row.names = F)
  #twl.subset <- read.csv(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, ".twl_1.subset.csv"))
  
  TAGS.twilights.raw <- twGeos2TAGS(lig.subset, twl.subset, threshold = threshold) #TAGS with twl.subset
  TAGS.twilights.raw$datetime <- format(TAGS.twilights.raw$datetime, format = "%Y-%m-%dT%T.000Z")
  write.csv(TAGS.twilights.raw, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, ".TAGS_1.subset.csv"), quote = F, row.names = F)
  
  FLightR.data <- get.tags.data(paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, ".TAGS_1.subset.csv"))
  load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_Calibration_1.RData"))
  
  # assign spatial extent
  Grid <- make.grid(left = -85, bottom = 25, right = -1, top = 70,
                    distance.from.land.allowed.to.use = c(-300, Inf),
                    distance.from.land.allowed.to.stay = c(0, Inf))
  
  start.time <- Sys.time()
  all.in <- make.prerun.object(FLightR.data, Grid, start = c(lon.Gull, lat.Gull), Calibration = Calibration)
  end.time <- Sys.time()
  end.time - start.time #5-10 min
  save(all.in, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))

}
b <- Sys.time()
b - a

## PARTICLE FILTER ##*****************************************************************************************************************
a <- Sys.time()
meta.Gull <- read.csv(file = paste0("Gull Island ATPU Data", "/", "ATPUmetadataGull.csv"))
ids <- unique(meta.Gull$individ_id)
for (i in 1:14){
  ID <- ids[i]
  load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
  
  # particle filter run
  nParticles = 1e6 #1e4 for test, 1e6 for refinement
  start.time <- Sys.time()
  Result <- run.particle.filter(all.in, threads = -1,
                                nParticles = nParticles, known.last = T,
                                precision.sd = 25, check.outliers = F, 
                                b = 550)
  end.time <- Sys.time()
  end.time - start.time #>1 hr
  save(Result, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRResult_1.subset.RData"))
  #load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRResult_1.subset.RData"))
  
  # explore results
  plot_lon_lat(Result)
  
  # export lat/lon as .csv
  write.csv(Result$Results$Quantiles, file = paste0("Gull Island ATPU Data", "/", 
                                                    "FlightR Output Gull", "/", ID, "/", ID, ".Quantiles_1.subset.csv"))
  
  # plot simple map
  Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
  if (is.null(Result$Results$Quantiles$MedianlatJ)) {
    Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
  } else {
    Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
  }
  plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
  library(maptools)
  data(wrld_simpl)
  plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
  lines(Median_coords, col = "darkgray", cex = 0.1)
  points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
  lines(Mean_coords, col = "blue", cex = 0.1)
  points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
  box()
  
}
b <- Sys.time()
b - a


## ITERATIONS ##*****************************************************************************************************************
a <- Sys.time()
ID <- "CANADA_105519287" #Gull - CANADA_101512900, CANADA_105519278, CANADA_105519287

## 1 ## particle filter run ##
load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                                nParticles = nParticles, known.last = T,
                                precision.sd = 25, check.outliers = F, 
                                b = 550)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", 
                           "Iterations", "/", ID, "_FlightRResult_iter1.subset.RData"))
#load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", "Iterations", "/", ID, "_FlightRResult_iter1.subset.RData"))
  
# explore results
plot_lon_lat(Result)
  
# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", 
                                                  "Iterations", "/", ID, ".Quantiles_iter1.subset.csv"))
  
# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
  if (is.null(Result$Results$Quantiles$MedianlatJ)) {
    Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
  } else {
    Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
  }
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()

## 2 ## particle filter run ##
load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                              nParticles = nParticles, known.last = T,
                              precision.sd = 25, check.outliers = F, 
                              b = 550)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", 
                           "Iterations", "/", ID, "_FlightRResult_iter2.subset.RData"))
#load("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", "Iterations", "/", ID, "_FlightRResult_iter2.subset.RData"))

# explore results
plot_lon_lat(Result)

# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", 
                                                  "Iterations", "/", ID, ".Quantiles_iter2.subset.csv"))

# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
if (is.null(Result$Results$Quantiles$MedianlatJ)) {
  Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
} else {
  Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
}
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()

## 3 ## particle filter run ##
load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                              nParticles = nParticles, known.last = T,
                              precision.sd = 25, check.outliers = F, 
                              b = 550)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", 
                           "Iterations", "/", ID, "_FlightRResult_iter3.subset.RData"))
#load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", "Iterations", "/", ID, "_FlightRResult_iter3.subset.RData"))

# explore results
plot_lon_lat(Result)

# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", 
                                                  "Iterations", "/", ID, ".Quantiles_iter3.subset.csv"))

# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
if (is.null(Result$Results$Quantiles$MedianlatJ)) {
  Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
} else {
  Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
}
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()

## 4 ## particle filter run ##
load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                              nParticles = nParticles, known.last = T,
                              precision.sd = 25, check.outliers = F, 
                              b = 550)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", 
                           "Iterations", "/", ID, "_FlightRResult_iter4.subset.RData"))
#load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", "Iterations", "/", ID, "_FlightRResult_iter4.subset.RData"))

# explore results
plot_lon_lat(Result)

# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", 
                                                  "Iterations", "/", ID, ".Quantiles_iter4.subset.csv"))

# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
if (is.null(Result$Results$Quantiles$MedianlatJ)) {
  Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
} else {
  Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
}
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()

## 5 ## particle filter run ##
load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                              nParticles = nParticles, known.last = T,
                              precision.sd = 25, check.outliers = F, 
                              b = 550)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", 
                           "Iterations", "/", ID, "_FlightRResult_iter5.subset.RData"))
#load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", "Iterations", "/", ID, "_FlightRResult_iter5.subset.RData"))

# explore results
plot_lon_lat(Result)

# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", 
                                                  "Iterations", "/", ID, ".Quantiles_iter5.subset.csv"))

# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
if (is.null(Result$Results$Quantiles$MedianlatJ)) {
  Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
} else {
  Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
}
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()

  
b <- Sys.time()
b - a

## save all output as one file ##***********************************************************************************************************

meta.Gull <- read.csv(file = paste0("Gull Island ATPU Data", "/", "ATPUmetadataGull.csv"))
ids <- unique(meta.Gull$individ_id)

df <- list()
for (i in 1:14){
  ID <- ids[i]
  load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRResult_1.subset.RData"))
  str(Result$Results$Quantiles)
  
  df[[i]] <- data.frame(date_time = Result$Results$Quantiles$time, 
                   long = Result$Results$Quantiles$Medianlon, 
                   lat = Result$Results$Quantiles$Medianlat, 
                   individ_id = ID, 
                   method = "FlightR", 
                   id_method = paste0(ID, "_FlightR"), 
                   iteration = 1)
  str(df)
  
}

df.iter <- list()
df.iter2 <- list()
ids.iter <- c("CANADA_101512900", "CANADA_105519278", "CANADA_105519287") #Gull - CANADA_101512900, CANADA_105519278, CANADA_105519287

for (i in 1:3){
  ID <- ids.iter[i]
  
  for (j in 2:5){
    load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", "Iterations", "/", 
                     ID, "_FlightRResult_iter", j, ".subset.RData"))
    str(Result$Results$Quantiles)
    df.iter[[j]] <- data.frame(date_time = Result$Results$Quantiles$time, 
                        long = Result$Results$Quantiles$Medianlon, 
                        lat = Result$Results$Quantiles$Medianlat, 
                        individ_id = ID, 
                        method = "FlightR", 
                        id_method = paste0(ID, "_FlightR"), 
                        iteration = j)
    
  }
  df.iter2[[i]] <- df.iter
  
}

df.gull <- rbind(df[[1]], df[[2]], df[[3]], 
                 df[[4]], df.iter2[[1]][[2]], df.iter2[[1]][[3]], df.iter2[[1]][[4]], df.iter2[[1]][[5]],
                 df[[5]], df.iter2[[2]][[2]], df.iter2[[2]][[3]], df.iter2[[2]][[4]], df.iter2[[2]][[5]],
                 df[[6]], df[[7]], df[[8]], df[[9]], 
                 df[[10]], df.iter2[[3]][[2]], df.iter2[[3]][[3]], df.iter2[[3]][[4]], df.iter2[[3]][[5]],
                 df[[11]], df[[12]], df[[13]], df[[14]])
str(df.gull)
x <- substring(df.gull[, 6], 8, 24)
df.gull$id_method <- x
str(df.gull)

saveRDS(df.gull, file = paste0("Gull Island ATPU Data", "/", "Gull_FlightR_output.rds"))
#readRDS(file = "my_data.rds")
write.csv(df.gull, file = paste0("Gull Island ATPU Data", "/", "Gull_FlightR_output.csv"), quote = F, row.names = F)
#Gull_FlightR_output <- read.csv(file = paste0("Gull Island ATPU Data", "/", "Gull_FlightR_output.csv"))

##### Intigeo Tags/James Island #####
meta.James <- read.csv(file = paste0("James Island ATPU Data", "/", "ATPUmetadataJames.csv"))
ids <- unique(meta.James$individ_id)
ID <- ids[7]

meta <- meta.James[meta.James$individ_id == ID, ]
meta$departure <- as.POSIXct(meta$departure, tz = "GMT") #need twilight times in POSIX class format
meta$arrival <- as.POSIXct(meta$arrival, tz = "GMT") 
str(meta)

# deployment and retrieval locations
lon.James <- meta.James[1, "col_lon"]
lat.James <- meta.James[1, "col_lat"]
deployed.at <- retrieved.at <- c(lon.James, lat.James)

# tag deployment and retrieval dates
date.deploy <- as.POSIXct(meta$deployment[1], tz = "GMT")
date.retrieve <- as.POSIXct(meta$retrieval[1], tz = "GMT")

# colony departure and arrival dates
date.depart <- as.POSIXct(meta$departure[1], tz = "GMT")
date.arrival <- as.POSIXct(meta$arrival[1], tz = "GMT")

# raw light data
lig.all <- read.csv(file = paste0("James Island ATPU Data", "/", "ATPULightJames.csv"))
lig <- lig.all[lig.all$individ_id == ID, ]
lig <- data.frame(lig[, 2], lig[, 3]) #reduce dataframe to just Date and Light
names(lig) <- c("Date", "Light")
lig$Date <- as.POSIXct(lig$Date, tz = "GMT") #need twilight times in POSIX class format
str(lig)
head(lig)

# first and last date tag was recording
date.first <- as.POSIXct(head(lig$Date, n = 1), tz = "GMT")
date.last <- as.POSIXct(tail(lig$Date, n = 1), tz = "GMT")

# inspect light image
lightImage(lig, offset = 15, zlim = c(0, 1000), dt = 300) #dt is the time interval to which the data are resampled (secs). Each vertical line in the plot is a day (24 hours) of data.
tsimageDeploymentLines(lig$Date, lon = lon.James, lat = lat.James,
                       offset = 15, lwd = 3, col = adjustcolor("yellow", alpha.f = 0.5))
abline(v = c(date.depart, date.arrival), lty = c(1, 2), col = "orange", lwd = 2)
abline(v = c(date.deploy, date.retrieve), lty = c(1, 2), col = "green", lwd = 2)
abline(v = c(date.first, date.last), lty = c(1, 2), col = "red", lwd = 2)

# Twilight Annotation and Analysis
lig$Light<- log(lig$Light) #log transform Intigeo tags
threshold <- log(head(meta$light_threshold, n = 1))  #Threshold should be just above night values. 1.5 for Intigeo tags if no strong reason for other value. 
#lig <- subset(lig, Date >= date.first & Date <= "2020-08-31") ids[7]

twl <- preprocessLight(lig, threshold, offset = 15, lmax = 13, gr.Device = 'x11') #gr.Device = 'x11' for macOSX

# Plot the edited data
tsimagePoints(twl$Twilight[!twl$Deleted], offset = 15, pch = 16, cex = 0.5,
              col = ifelse(twl$Rise[!twl$Deleted], "dodgerblue", "firebrick"))

write.csv(twl, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, ".twl_1.csv"), quote = F, row.names = F)
#twl <- read.csv(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, ".twl_1.csv"))
#str(twl)
#twl$Twilight <- as.POSIXct(twl$Twilight, tz = "GMT") #need twilight times in POSIX class format
#twl$Twilight3 <- as.POSIXct(twl$Twilight3, tz = "GMT") #need twilight times in POSIX class format

TAGS.twilights.raw <- twGeos2TAGS(lig, twl, threshold = threshold) #FlightR works with the ‘TAGS’ format
TAGS.twilights.raw$datetime <- format(TAGS.twilights.raw$datetime, format = "%Y-%m-%dT%T.000Z")
write.csv(TAGS.twilights.raw, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, ".TAGS_1.csv"), quote = F, row.names = F)

# calibration
FLightR.data <- get.tags.data(paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, ".TAGS_1.csv"))
#plot_slopes_by_location(Proc.data = FLightR.data, location = c(lon.James, lat.James), ylim = c(-1.5, 1.5)) #The function calculates and plots calibration slopes for sunsets and sunrises for every day of the tracking period, based on the assumption that the tag remained in the same (calibration) location all the time. Because calibration slopes reflect the adequacy of the light level measured by the device, as long as the tagged animal stayed put at the calibration location, they will vary little until the animal moves off. The function plot_slopes_by_location aims to help with the search for appropriate calibration periods (Lisovski et al 2017).
#abline(v = as.POSIXct("2021-05-26"))

Calibration.periods <- data.frame(
  calibration.start = as.POSIXct(c(date.first, date.arrival)),
  calibration.stop = as.POSIXct(c(date.depart, date.last)),
  lon = lon.James, lat = lat.James)
print(Calibration.periods)

start.time <- Sys.time()
Calibration <- make.calibration(FLightR.data, Calibration.periods, model.ageing = T, plot.final = T)
save(Calibration, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_Calibration_1.RData"))
#load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_Calibration_1.RData"))
end.time <- Sys.time()
end.time - start.time #~5 min

# assign spatial extent
Grid <- make.grid(left = -85, bottom = 25, right = -1, top = 70,
                  distance.from.land.allowed.to.use = c(-50, Inf),
                  distance.from.land.allowed.to.stay = c(0, Inf))

# prepare model for run
start.time <- Sys.time()
all.in <- make.prerun.object(FLightR.data, Grid, start = c(lon.James, lat.James), Calibration = Calibration)
end.time <- Sys.time()
end.time - start.time #5-10 min
save(all.in, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRCalib_1.RData"))
#load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRCalib_1.RData"))

## SUBSET ##**************************************************************************************************************************
a <- Sys.time()
meta.James <- read.csv(file = paste0("James Island ATPU Data", "/", "ATPUmetadataJames.csv"))
ids <- unique(meta.James$individ_id)
for (i in 1:14){
  ID <- ids[i]
  
  meta <- meta.James[meta.James$individ_id == ID, ]
  meta$departure <- as.POSIXct(meta$departure, tz = "GMT") #need twilight times in POSIX class format
  meta$arrival <- as.POSIXct(meta$arrival, tz = "GMT") 
  str(meta)
  
  # deployment and retrieval locations
  lon.James <- meta.James[1, "col_lon"]
  lat.James <- meta.James[1, "col_lat"]
  deployed.at <- retrieved.at <- c(lon.James, lat.James)
  
  # tag deployment and retrieval dates
  date.deploy <- as.POSIXct(meta$deployment[1], tz = "GMT")
  date.retrieve <- as.POSIXct(meta$retrieval[1], tz = "GMT")
  
  # colony departure and arrival
  date.depart <- as.POSIXct(meta$departure[1], tz = "GMT")
  date.arrival <- as.POSIXct(meta$arrival[1], tz = "GMT")
  
  # raw light data
  lig.all <- read.csv(file = paste0("James Island ATPU Data", "/", "ATPULightJames.csv"))
  lig <- lig.all[lig.all$individ_id == ID, ]
  lig <- data.frame(lig[, 2], lig[, 3]) #reduce dataframe to just Date and Light
  names(lig) <- c("Date", "Light")
  lig$Date <- as.POSIXct(lig$Date, tz = "GMT") #need twilight times in POSIX class format
  str(lig)
  head(lig)
  
  # first and last date tag was recording
  date.first <- as.POSIXct(head(lig$Date, n = 1), tz = "GMT")
  date.last <- as.POSIXct(tail(lig$Date, n = 1), tz = "GMT")
  
  # inspect light image
  lightImage(lig, offset = 15, zlim = c(0, 1000), dt = 300) #dt is the time interval to which the data are resampled (secs). Each vertical line in the plot is a day (24 hours) of data.
  tsimageDeploymentLines(lig$Date, lon = lon.James, lat = lat.James,
                         offset = 15, lwd = 3, col = adjustcolor("yellow", alpha.f = 0.5))
  abline(v = c(date.depart, date.arrival), lty = c(1, 2), col = "orange", lwd = 2)
  abline(v = c(date.deploy, date.retrieve), lty = c(1, 2), col = "green", lwd = 2)
  abline(v = c(date.first, date.last), lty = c(1, 2), col = "red", lwd = 2)
  
  # Twilight Annotation and Analysis
  lig$Light<- log(lig$Light) #log transform Intigeo tags
  threshold <- log(11)  #Threshold should be just above night values. 1.5 for Intigeo tags if no strong reason for other value. 
  #lig <- subset(lig, Date >= date.first & Date <= "2020-08-31") ids[7]
  
  lig.subset <- subset(lig, Date >= date.depart & Date <= date.arrival)
  
  twl <- read.csv(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, ".twl_1.csv"))
  str(twl)
  twl$Twilight <- as.POSIXct(twl$Twilight, tz = "GMT") #need twilight times in POSIX class format
  twl$Twilight3 <- as.POSIXct(twl$Twilight3, tz = "GMT") #need twilight times in POSIX class format
  twl.subset <- subset(twl, Twilight >= date.depart & Twilight <= date.arrival) #subset out calibration periods
  write.csv(twl.subset, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, ".twl_1.subset.csv"), quote = F, row.names = F)
  #twl.subset <- read.csv(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, ".twl_1.subset.csv"))
  
  TAGS.twilights.raw <- twGeos2TAGS(lig.subset, twl.subset, threshold = threshold) #TAGS with twl.subset
  TAGS.twilights.raw$datetime <- format(TAGS.twilights.raw$datetime, format = "%Y-%m-%dT%T.000Z")
  write.csv(TAGS.twilights.raw, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, ".TAGS_1.subset.csv"), quote = F, row.names = F)
  
  FLightR.data <- get.tags.data(paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, ".TAGS_1.subset.csv"))
  load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_Calibration_1.RData"))
  
  # assign spatial extent
  Grid <- make.grid(left = -85, bottom = 25, right = -1, top = 70,
                    distance.from.land.allowed.to.use = c(-300, Inf),
                    distance.from.land.allowed.to.stay = c(0, Inf))
  
  start.time <- Sys.time()
  all.in <- make.prerun.object(FLightR.data, Grid, start = c(lon.James, lat.James), Calibration = Calibration)
  end.time <- Sys.time()
  end.time - start.time #5-10 min
  save(all.in, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
  
}
b <- Sys.time()
b - a

## PARTICLE FILTER ##*****************************************************************************************************************
a <- Sys.time()
meta.James <- read.csv(file = paste0("James Island ATPU Data", "/", "ATPUmetadataJames.csv"))
ids <- unique(meta.James$individ_id)
for (i in 1:14){
  ID <- ids[i]
  load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
  
  # particle filter run
  nParticles = 1e6 #1e4 for test, 1e6 for refinement
  start.time <- Sys.time()
  Result <- run.particle.filter(all.in, threads = -1,
                                nParticles = nParticles, known.last = T,
                                precision.sd = 25, check.outliers = F, 
                                b = 550)
  end.time <- Sys.time()
  end.time - start.time #>1 hr
  save(Result, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRResult_1.subset.RData"))
  #load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRResult_1.subset.RData"))
  
  # explore results
  plot_lon_lat(Result)
  
  # export lat/lon as .csv
  write.csv(Result$Results$Quantiles, file = paste0("James Island ATPU Data", "/", 
                                                    "FlightR Output James", "/", ID, "/", ID, ".Quantiles_1.subset.csv"))
  
  # plot simple map
  Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
  if (is.null(Result$Results$Quantiles$MedianlatJ)) {
    Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
  } else {
    Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
  }
  plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
  library(maptools)
  data(wrld_simpl)
  plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
  lines(Median_coords, col = "darkgray", cex = 0.1)
  points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
  lines(Mean_coords, col = "blue", cex = 0.1)
  points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
  box()
  
}
b <- Sys.time()
b - a

## ITERATIONS ##*****************************************************************************************************************
a <- Sys.time()
ID <- "CANADA_112509807" #James - CANADA_112508090, CANADA_112509805, CANADA_112509807

## 1 ## particle filter run ##
load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                              nParticles = nParticles, known.last = T,
                              precision.sd = 25, check.outliers = F, 
                              b = 550)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", 
                           "Iterations", "/", ID, "_FlightRResult_iter1.subset.RData"))
#load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", "Iterations", "/", ID, "_FlightRResult_iter1.subset.RData"))

# explore results
plot_lon_lat(Result)

# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", 
                                                  "Iterations", "/", ID, ".Quantiles_iter1.subset.csv"))

# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
if (is.null(Result$Results$Quantiles$MedianlatJ)) {
  Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
} else {
  Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
}
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()

## 2 ## particle filter run ##
load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                              nParticles = nParticles, known.last = T,
                              precision.sd = 25, check.outliers = F, 
                              b = 550)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", 
                           "Iterations", "/", ID, "_FlightRResult_iter2.subset.RData"))
#load("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", "Iterations", "/", ID, "_FlightRResult_iter2.subset.RData"))

# explore results
plot_lon_lat(Result)

# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", 
                                                  "Iterations", "/", ID, ".Quantiles_iter2.subset.csv"))

# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
if (is.null(Result$Results$Quantiles$MedianlatJ)) {
  Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
} else {
  Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
}
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()

## 3 ## particle filter run ##
load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                              nParticles = nParticles, known.last = T,
                              precision.sd = 25, check.outliers = F, 
                              b = 550)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", 
                           "Iterations", "/", ID, "_FlightRResult_iter3.subset.RData"))
#load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", "Iterations", "/", ID, "_FlightRResult_iter3.subset.RData"))

# explore results
plot_lon_lat(Result)

# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", 
                                                  "Iterations", "/", ID, ".Quantiles_iter3.subset.csv"))

# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
if (is.null(Result$Results$Quantiles$MedianlatJ)) {
  Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
} else {
  Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
}
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()

## 4 ## particle filter run ##
load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                              nParticles = nParticles, known.last = T,
                              precision.sd = 25, check.outliers = F, 
                              b = 550)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", 
                           "Iterations", "/", ID, "_FlightRResult_iter4.subset.RData"))
#load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", "Iterations", "/", ID, "_FlightRResult_iter4.subset.RData"))

# explore results
plot_lon_lat(Result)

# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", 
                                                  "Iterations", "/", ID, ".Quantiles_iter4.subset.csv"))

# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
if (is.null(Result$Results$Quantiles$MedianlatJ)) {
  Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
} else {
  Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
}
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()

## 5 ## particle filter run ##
load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRCalib_1.subset.RData"))
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                              nParticles = nParticles, known.last = T,
                              precision.sd = 25, check.outliers = F, 
                              b = 550)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", 
                           "Iterations", "/", ID, "_FlightRResult_iter5.subset.RData"))
#load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", "Iterations", "/", ID, "_FlightRResult_iter5.subset.RData"))

# explore results
plot_lon_lat(Result)

# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", 
                                                  "Iterations", "/", ID, ".Quantiles_iter5.subset.csv"))

# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
if (is.null(Result$Results$Quantiles$MedianlatJ)) {
  Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
} else {
  Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
}
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()


b <- Sys.time()
b - a

## save all output as one file ##***********************************************************************************************************

meta.James <- read.csv(file = paste0("James Island ATPU Data", "/", "ATPUmetadataJames.csv"))
ids <- unique(meta.James$individ_id)

df <- list()
for (i in 1:14){
  ID <- ids[i]
  load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRResult_1.subset.RData"))
  str(Result$Results$Quantiles)
  
  df[[i]] <- data.frame(date_time = Result$Results$Quantiles$time, 
                        long = Result$Results$Quantiles$Medianlon, 
                        lat = Result$Results$Quantiles$Medianlat, 
                        individ_id = ID, 
                        method = "FlightR", 
                        id_method = paste0(ID, "_FlightR"), 
                        iteration = 1)
  str(df)
  
}

df.iter <- list()
df.iter2 <- list()
ids.iter <- c("CANADA_112508090", "CANADA_112509805", "CANADA_112509807") #James - CANADA_112508090, CANADA_112509805, CANADA_112509807

for (i in 1:3){
  ID <- ids.iter[i]
  
  for (j in 2:5){
    load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", "Iterations", "/", 
                       ID, "_FlightRResult_iter", j, ".subset.RData"))
    str(Result$Results$Quantiles)
    df.iter[[j]] <- data.frame(date_time = Result$Results$Quantiles$time, 
                               long = Result$Results$Quantiles$Medianlon, 
                               lat = Result$Results$Quantiles$Medianlat, 
                               individ_id = ID, 
                               method = "FlightR", 
                               id_method = paste0(ID, "_FlightR"), 
                               iteration = j)
    
  }
  df.iter2[[i]] <- df.iter
  
}

df.james <- rbind(df[[1]], df.iter2[[1]][[2]], df.iter2[[1]][[3]], df.iter2[[1]][[4]], df.iter2[[1]][[5]],
                 df[[2]], df.iter2[[2]][[2]], df.iter2[[2]][[3]], df.iter2[[2]][[4]], df.iter2[[2]][[5]],
                 df[[3]], df.iter2[[3]][[2]], df.iter2[[3]][[3]], df.iter2[[3]][[4]], df.iter2[[3]][[5]],
                 df[[4]], df[[5]], df[[6]], df[[7]], df[[8]], df[[9]], df[[10]], df[[11]], df[[12]], df[[13]], df[[14]])
str(df.james)
x <- substring(df.james[, 6], 8, 24)
df.james$id_method <- x
str(df.james)

saveRDS(df.james, file = paste0("James Island ATPU Data", "/", "James_FlightR_output.rds"))
#readRDS(file = "my_data.rds")
write.csv(df.james, file = paste0("James Island ATPU Data", "/", "James_FlightR_output.csv"), quote = F, row.names = F)
#James_FlightR_output <- read.csv(file = paste0("James Island ATPU Data", "/", "James_FlightR_output.csv"))


##### Multiple particle filter runs #####
## GULL
meta.Gull <- read.csv(file = paste0("Gull Island ATPU Data", "/", "ATPUmetadataGull.csv"))
ids <- unique(meta.Gull$individ_id)
ID <- ids[1]

load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRCalib_2.RData"))

# particle filter run
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                              nParticles = nParticles, known.last = T,
                              precision.sd = 25, check.outliers = F, 
                              b = 700)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRResult_3.RData"))
#load(file = paste0("Gull Island ATPU Data", "/", "FlightR Output Gull", "/", ID, "/", ID, "_FlightRResult_1.RData"))

# explore results
plot_lon_lat(Result)

# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("Gull Island ATPU Data", "/", 
                                                  "FlightR Output Gull", "/", ID, "/", ID, ".Quantiles_3.csv"))

# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
if (is.null(Result$Results$Quantiles$MedianlatJ)) {
  Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
} else {
  Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
}
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()


## JAMES
meta.James <- read.csv(file = paste0("James Island ATPU Data", "/", "ATPUmetadataJames.csv"))
ids <- unique(meta.James$individ_id)
ID <- ids[1]

load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRCalib_4.RData"))

# particle filter run
nParticles = 1e6 #1e4 for test, 1e6 for refinement
start.time <- Sys.time()
Result <- run.particle.filter(all.in, threads = -1,
                              nParticles = nParticles, known.last = T,
                              precision.sd = 25, check.outliers = F, 
                              b = 700)
end.time <- Sys.time()
end.time - start.time #>1 hr
save(Result, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRResult_5.RData"))
#load(file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, "_FlightRResult_1.RData"))

# explore results
plot_lon_lat(Result)

# export lat/lon as .csv
write.csv(Result$Results$Quantiles, file = paste0("James Island ATPU Data", "/", 
                                                  "FlightR Output James", "/", ID, "/", ID, ".Quantiles_5.csv"))

# plot simple map
Mean_coords <- cbind(Result$Results$Quantiles$Meanlon, Result$Results$Quantiles$Meanlat)
if (is.null(Result$Results$Quantiles$MedianlatJ)) {
  Median_coords <- cbind(Result$Results$Quantiles$Medianlon, Result$Results$Quantiles$Medianlat)
} else {
  Median_coords <- cbind(Result$Results$Quantiles$MedianlonJ, Result$Results$Quantiles$MedianlatJ)
}
plot(Median_coords, type = "n", ylab = "Latitude", xlab = "Longitude")
library(maptools)
data(wrld_simpl)
plot(wrld_simpl, add = T, col = "grey95", border ="grey70")
lines(Median_coords, col = "darkgray", cex = 0.1)
points(Median_coords, pch = 16, cex = 0.75, col = "darkgray")
lines(Mean_coords, col = "blue", cex = 0.1)
points(Mean_coords, pch = 16, cex = 0.75, col = "blue")
box()


Summary<-stationary.migration.summary(Result, prob.cutoff = 0.2)

##### Activity #####
## GULL ##************************************************************************************************
meta.Gull <- read.csv(file = paste0("Gull Island ATPU Data", "/", "ATPUmetadataGull.csv"))
ids <- unique(meta.Gull$individ_id)
ID <- ids[14]

light.Gull <- read.csv(file =paste0("Gull Island ATPU Data", "/", "ATPULightGull.csv"))
imm.Gull <- read.csv(file =paste0("Gull Island ATPU Data", "/", "ATPUImmersionGull.csv"))

lig <- light.Gull[light.Gull$individ_id == ID, ]
lig$date_time <- as.POSIXct(lig$date_time, tz = "GMT") #need twilight times in POSIX. class format
str(lig)
imm <- imm.Gull[imm.Gull$individ_id == ID, ]
imm$date_time <- as.POSIXct(imm$date_time, tz = "GMT") #need twilight times in POSIX. class format
str(imm)

ligimm <- merge(lig, imm, by = c("date_time"))
str(ligimm)

#split date and time for excel method
#ligimm$Date <- sapply(strsplit(as.character(ligimm$date_time), " "), "[", 1)
#ligimm$Time <- sapply(strsplit(as.character(ligimm$date_time), " "), "[", 2)
#ligimm$Date <- as.Date(ligimm$Date)
#ligimm$Time <- format(ligimm$Time,"%H:%M:%S")
#str(ligimm)
#write.csv(ligimm, file = paste0(ID, ".ligimm.csv"), quote = F, row.names = F)

max(ligimm$raw_light)
min(ligimm$raw_light)

df <- data.frame(Date = ligimm$date_time, Light = ligimm$raw_light, Conductivity = ligimm$conductivity, drylen = NA, drybout = NA)
str(df)

df$drylen[1] <- ifelse(df$Conductivity == 0, 10, 0)
str(df)

start.time <- Sys.time()
for(i in 2:nrow(df)) {
  df$drylen[i] <- ifelse(df$Conductivity[i] == 0, df$drylen[i - 1] + 10, 0)
}
end.time <- Sys.time()
end.time - start.time #<2 min

start.time <- Sys.time()
for(i in 1:nrow(df)) {
  df$drybout[i] <- ifelse(df$drylen[i + 1] == 0, df$drylen[i], 0)
}
end.time <- Sys.time()
end.time - start.time #<2 min

max(df$drybout)

df2 <- df[which(df$drybout != 0), ]
#write.csv(df2, file = paste0(ID, "/", ID, ".dry.bout.csv")) 

df.6hrs <- df2[which(df2$drybout >= 360), ] #360 min = 6 hours

# all 6 hour dry periods
df.6hrs.19 <- subset(df.6hrs, format(as.Date(df.6hrs$Date), "%Y") == 2019)
date.depart.19 <- as.POSIXct(df.6hrs.19$Date[(length(df.6hrs.19$Date))], tz = "GMT")
df.6hrs.20 <- subset(df.6hrs, format(as.Date(df.6hrs$Date), "%Y") == 2020)
date.arrival.20 <- as.POSIXct(df.6hrs.20$Date[1], tz = "GMT")

abline(v = date.depart.19, lty = 1, col = "blue", lwd = 2)
abline(v = date.arrival.20, lty = 2, col = "blue", lwd = 2)

# 6 hour dry peridos during daylight
df.6hrs.day <- df.6hrs[which(df.6hrs$Light > 0), ]

df.6hrs.day.19 <- subset(df.6hrs.day, format(as.Date(df.6hrs.day$Date), "%Y") == 2019)
date.depart.day.19 <- as.POSIXct(df.6hrs.day.19$Date[(length(df.6hrs.day.19$Date))], tz = "GMT")
df.6hrs.day.20 <- subset(df.6hrs.day, format(as.Date(df.6hrs.day$Date), "%Y") == 2020)
date.arrival.day.20 <- as.POSIXct(df.6hrs.day.20$Date[1], tz = "GMT")

abline(v = date.depart.day.19, lty = 1, col = "yellow", lwd = 2)
abline(v = date.arrival.day.20, lty = 2, col = "yellow", lwd = 2)


## JAMES ##*************************************************************************************************
meta.James <- read.csv(file = paste0("James Island ATPU Data", "/", "ATPUmetadataJames.csv"))
ids <- unique(meta.James$individ_id)
ID <- ids[8]

light.James <- read.csv(file =paste0("James Island ATPU Data", "/", "ATPULightJames.csv"))
imm.James <- read.csv(file =paste0("James Island ATPU Data", "/", "ATPUImmersionJames.csv"))

lig <- light.James[light.James$individ_id == ID, ]
lig$date_time <- as.POSIXct(lig$date_time, tz = "GMT") #need twilight times in POSIX. class format
str(lig)
imm <- imm.James[imm.James$individ_id == ID, ]
imm$date_time <- as.POSIXct(imm$date_time, tz = "GMT") #need twilight times in POSIX. class format
str(imm)

ligimm <- merge(lig, imm, by = c("date_time"))
str(ligimm)

#split date and time for excel method
#ligimm$Date <- sapply(strsplit(as.character(ligimm$date_time), " "), "[", 1)
#ligimm$Time <- sapply(strsplit(as.character(ligimm$date_time), " "), "[", 2)
#ligimm$Date <- as.Date(ligimm$Date)
#ligimm$Time <- format(ligimm$Time,"%H:%M:%S")
#str(ligimm)
#write.csv(ligimm, file = paste0("James Island ATPU Data", "/", "FlightR Output James", "/", ID, "/", ID, ".ligimm.csv"), quote = F, row.names = F)

max(ligimm$raw_light)
min(ligimm$raw_light)

df <- data.frame(Date = ligimm$date_time, Light = ligimm$raw_light, Conductivity = ligimm$conductivity, drylen = NA, drybout = NA)
str(df)

df$drylen[1] <- ifelse(df$Conductivity == 0, 10, 0)
str(df)

start.time <- Sys.time()
for(i in 2:nrow(df)) {
  df$drylen[i] <- ifelse(df$Conductivity[i] == 0, df$drylen[i - 1] + 10, 0)
}
end.time <- Sys.time()
end.time - start.time #<2 min

start.time <- Sys.time()
for(i in 1:nrow(df)) {
  df$drybout[i] <- ifelse(df$drylen[i + 1] == 0, df$drylen[i], 0)
}
end.time <- Sys.time()
end.time - start.time #<2 min

max(df$drybout)

df2 <- df[which(df$drybout != 0), ]
#write.csv(df2, file = paste0(ID, "/", ID, ".dry.bout.csv")) 

df.6hrs <- df2[which(df2$drybout >= 360), ] #360 min = 6 hours

# all 6 hour dry periods
df.6hrs.19 <- subset(df.6hrs, format(as.Date(df.6hrs$Date), "%Y") == 2019)
date.depart.19 <- as.POSIXct(df.6hrs.19$Date[(length(df.6hrs.19$Date))], tz = "GMT")
df.6hrs.20 <- subset(df.6hrs, format(as.Date(df.6hrs$Date), "%Y") == 2020)
date.arrival.20 <- as.POSIXct(df.6hrs.20$Date[1], tz = "GMT")
date.depart.20 <- as.POSIXct(df.6hrs.20$Date[(length(df.6hrs.20$Date))], tz = "GMT")
df.6hrs.21 <- subset(df.6hrs, format(as.Date(df.6hrs$Date), "%Y") == 2021)
date.arrival.21 <- as.POSIXct(df.6hrs.21$Date[1], tz = "GMT")
date.depart.21 <- as.POSIXct(df.6hrs.21$Date[(length(df.6hrs.21$Date))], tz = "GMT")
df.6hrs.22 <- subset(df.6hrs, format(as.Date(df.6hrs$Date), "%Y") == 2022)

abline(v = c(date.depart.19, date.arrival.20), lty = c(1, 2), col = "blue", lwd = 2)
abline(v = c(date.depart.20, date.arrival.21), lty = c(1, 2), col = "blue", lwd = 2)
abline(v = date.depart.21, lty = 1, col = "blue", lwd = 2)

# 6 hour dry peridos during daylight
df.6hrs.day <- df.6hrs[which(df.6hrs$Light > 1.136), ]

df.6hrs.day.19 <- subset(df.6hrs.day, format(as.Date(df.6hrs.day$Date), "%Y") == 2019)
date.depart.day.19 <- as.POSIXct(df.6hrs.day.19$Date[(length(df.6hrs.day.19$Date))], tz = "GMT")
df.6hrs.day.20 <- subset(df.6hrs.day, format(as.Date(df.6hrs.day$Date), "%Y") == 2020)
date.arrival.day.20 <- as.POSIXct(df.6hrs.day.20$Date[1], tz = "GMT")
date.depart.day.20 <- as.POSIXct(df.6hrs.day.20$Date[(length(df.6hrs.day.20$Date))], tz = "GMT")
df.6hrs.day.21 <- subset(df.6hrs.day, format(as.Date(df.6hrs.day$Date), "%Y") == 2021)
date.arrival.day.21 <- as.POSIXct(df.6hrs.day.21$Date[1], tz = "GMT")
date.depart.day.21 <- as.POSIXct(df.6hrs.day.21$Date[(length(df.6hrs.day.21$Date))], tz = "GMT")
df.6hrs.day.22 <- subset(df.6hrs.day, format(as.Date(df.6hrs.day$Date), "%Y") == 2022)

abline(v = c(date.depart.day.19, date.arrival.day.20), lty = c(1, 2), col = "yellow", lwd = 2)
abline(v = c(date.depart.day.20, date.arrival.day.21), lty = c(1, 2), col = "yellow", lwd = 2)
abline(v = date.depart.day.21, lty = 1, col = "yellow", lwd = 2)