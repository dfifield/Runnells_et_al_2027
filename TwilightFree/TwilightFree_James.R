library(SGAT)
library(BAStag)
library(raster)
library(readr)
library(TwilightFree)
library(ncdf4)
library(caroline)

#Import SST file
sst <- stack("C:/R/ATPU/subset.nc",varname="sst",quick=TRUE)

setwd("C:/R/ATPU/Newfoundland")

lig1<-read.csv("ATPULightJames.csv")

#determine unique tag IDs
levels(lig1$individ_id)

#select one unique tag
sublig<-as.data.frame(subset(lig1, individ_id=="CANADA_112509807"))

#modify to match lux
sublig$date_time<-as.POSIXct(strptime(sublig$date_time, "%Y-%m-%d %H:%M:%S"))
sublig$dt2<-format(sublig$date_time,format="%d/%m/%Y %H:%M:%S")

write.delim(as.data.frame(cbind(sublig$dt2,sublig$log_light)), "CANADA_112509807.lux")


#subset and reconfigure temperature data
tem <-read.csv("ATPUSSTJames.csv")
subtem <-as.data.frame(subset(tem, individ_id=="CANADA_112509807"))
subtem$date_time<-as.POSIXct(strptime(subtem$date_time, "%Y-%m-%d %H:%M:%S"))
subtem$dt2<-format(subtem$date_time,format="%d/%m/%Y %H:%M:%S")

write.delim(as.data.frame(cbind(subtem$dt2,subtem$wet_min,subtem$wet_max, subtem$wet_mean, subtem$num_samples)), "CANADA_112509807.tem")

#read in "lux" file

lig<-readMTlux("CANADA_112509807.lux", skip=1)

#append SST data
lig<-readMTsst("CANADA_112509807.tem",d.lux = lig,skip=1)

zen <- 93.7503390852788
day <- as.POSIXct("2019-09-12 0:00:00", "GMT")
thresh <- calibrate(lig, day, -53.78, 49.579, zen)
thresh

#subset
offset = 15

#tag deployment
#start <- as.POSIXct("2019-08-12", tz = "GMT")

#departure from colony
start <- as.POSIXct("2019-09-05", tz = "GMT")

#date ranges with outliers to remove, if needed
#run first with full track
#outlier.1 <- as.POSIXct("2019-10-14", tz = "GMT")
#outlier.2 <- as.POSIXct("2019-10-15", tz = "GMT")
#outlier.3 <- as.POSIXct("2019-11-25", tz = "GMT")
#outlier.4 <- as.POSIXct("2019-11-29", tz = "GMT")

#tag retrieval
#end   <- as.POSIXct("2020-08-06", tz = "GMT")

#arrival at colony
end   <- as.POSIXct("2020-05-18", tz = "GMT")

#subset track to selected date ranges
lig <- subset(lig, Date>=start & Date<=end)
#lig <- subset(lig,Date>=start & Date <=outlier.1|Date >=outlier.2 & Date <=end)
#lig <- subset(lig,Date>=start & Date <=outlier.1|Date >=outlier.2 & Date <=outlier.3|Date >=outlier.4 & Date <=end)

#plot light graph
lightImage(lig, offset = offset, zlim = c(0.2552027, 11.34506), dt = 300)

#deployment and retrieval locations
#James
retrieved.at <- deployed.at <- c(-53.78, 49.579)


#Build Grid
grid <- makeGrid(c(-85, -1), c(25, 70), cell.size = 1/2, mask = "sea")  # give it more room than you think you need, and if the animal isn't going far, increase the number of cells
#plot(grid)

#Build Model

model <- TwilightFree(lig, alpha=c(1, .25), beta=c(1, .45),zenith = zen, threshold = thresh, deployed.at=deployed.at, retrieved.at = retrieved.at, sst=sst)

# fit the model using the forward-backward algorithm, SGAT::essie
#epislon1- locations for which the likelihood fall below its maximum are ignored.
#epsilon2- locations for which the probability below the maximum are ignored in the movement calculation.
fit <- SGAT::essie(model,grid,epsilon1=1.0E-4, epsilon2 = 1E-6)

#draw track
drawTracks(gls = trip(fit, type = "full"))

#derive coordinates
coords<-trip(fit)

#output coords csv
write.csv(coords, "CANADA_112509807_coords.csv")

