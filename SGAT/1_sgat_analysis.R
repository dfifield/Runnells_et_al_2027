###############################################################################
#project: ATPU GLS analysis method comparison
#1. SGAT analysis ATPU
#date: Nov 13, 2023
#author: Ariel Lenske
###############################################################################

#packages
library(tidyverse)
library(lubridate)
library(viridis)
library(terra)
library(tidyterra)
library(sf)
library(coda)
library(bayesplot)
library(GeoLight)
library(SGAT)
library(zoo)

#set system time zone to utc
Sys.setenv(TZ = "UTC")

###############################################################################
#SECTION 1 - setup####

#1.0 read in metadata file (includes twilight data)####

#Gull Island data
metaGull <- readRDS(file.path("data_raw", "ATPUmetadataGull_New.rds")) 
twlGull <- readRDS(file.path("data_raw", "ATPUTWlGull_New.rds")) 

#James Island data
metaJames <- readRDS(file.path("data_raw", "ATPUmetadataJames_New.rds")) 
twlJames <- readRDS(file.path("data_raw", "ATPUTWlJames_New.rds")) 

#2.0 combine twl data from the two islands into one dataframe####
twl <- bind_rows(twlGull, twlJames)

#3.0 combine metadata from the two islands into one dataframe####
meta <- bind_rows(metaGull, metaJames)

#4.0 convert twl data from geolight format to preprocessLight format####
twl <- twl %>%
  group_by(individ_id) %>% 
  group_modify(~ geolight.convert(tFirst = .x$tfirst, tSecond = .x$tsecond, type = .x$twl_type)) %>%
  ungroup() 

#5.0 filter to between departure and arrival times
twl <- left_join(twl, 
                 meta %>% dplyr::select(individ_id, departure, arrival)) %>%
  dplyr::filter(Twilight >= departure & Twilight <= arrival) %>%
  dplyr::select(-departure, -arrival)

#6.0 deal with missing twilights
#some twilights are missing from the data because they were filtered out due to 
#noisy twilight light readings, for SGAT need to mark these twilights as 
# 1 (The twilight is missing, but a twilight did occur.) and non-missing twilights as
# 0 (The twilight is not missing.)

#add date column to twl df
twl <- twl %>% 
  mutate(date = as.Date(Twilight))

#get dataframe with all dates between first and last twl date for each bird
twldates <- twl %>% 
  dplyr::select(individ_id, date) %>%
  distinct() %>%
  group_by(individ_id) %>%
  dplyr::summarise(min_date = min(date),
                   max_date = max(date)) %>%
  rowwise() %>% 
  do(data.frame(., date = seq(.$min_date, .$max_date, by = "1 day"))) %>%
  dplyr::select(-min_date, -max_date) %>%
  ungroup()

#duplicate dates so that have two twilights per day (one for sunrise and one for sunset)
twldates2 <- bind_rows(twldates %>% mutate(Rise = TRUE),
                       twldates %>% mutate(Rise = FALSE))

twldates2 <- left_join(twldates2, twl) %>%
  group_by(individ_id, date) %>%
  mutate(n = n()) %>% #identify dates with 3 twilights
  ungroup() %>%
  #order chronologically (doesn't work for dates with 3 twilights, which are fixed below)
  dplyr::arrange(individ_id, date, desc(Rise)) %>% 
  group_by(individ_id, date) %>%
  mutate(or = row_number()) %>%
  ungroup()

#pull out dates with 3 twilights and fix chronological ordering
twl3 <- twldates2 %>%
  dplyr::filter(n == 3) %>%
  group_by(individ_id, date) %>%
  arrange(Twilight) %>%
  mutate(or = row_number()) %>%
  ungroup()

#pull out dates without 3 twilights (rest of the data) 
twl2 <- twldates2 %>%
  dplyr::filter(n != 3) 

#combine twilight data back together and identify and remove extra twilights 
twlwm <- bind_rows(twl3, twl2) %>%
  dplyr::arrange(individ_id, date, or)%>%
  group_by(individ_id) %>%
  mutate(lagRise = dplyr::lag(Rise),
         leadRise = dplyr::lead(Rise),
         lagEqual = if_else(Rise == lagRise, 1, 0),
         leadEqual = if_else(Rise == leadRise, 1, 0),
         equal = lagEqual + leadEqual,
         keep = if_else((equal == 1 & n != 3) | (is.na(equal) & is.na(Twilight)), 0, 1),
         keep = if_else(is.na(keep), 1, keep)) %>%
  dplyr::filter(keep == 1) %>%
  ungroup() %>%
  dplyr::select(individ_id, Twilight, Rise, date, or)

#interpolate missing twilights
twl <- twlwm %>% 
  dplyr::arrange(individ_id, date, or) %>%
  group_by(individ_id, Rise) %>%
  mutate(missing = if_else(is.na(Twilight), 1, 0),
         Twilight = as_datetime(na.approx(Twilight))) %>%
  ungroup() %>%
  dplyr::select(-or)

rm(twl2, twl3, twldates, twldates2, twlwm)

#6.0 make list of deployment ids####
#list of all birds
dlist <- meta %>% 
  dplyr::select(individ_id) %>% 
  pull()

#list of birds for repeat runs
dlist.sub <- meta %>% 
  dplyr::filter(individ_id %in% c("CANADA_101512900", "CANADA_105519278", "CANADA_105519287",
                                  "CANADA_112508090", "CANADA_112509805", "CANADA_112509807")) %>%
  dplyr::select(individ_id) %>% 
  pull()

# #list of birds for SST model runs (James Island birds only)
# dlist.sst <- meta %>%
#   dplyr::filter(colony == "James") %>%
#   dplyr::select(individ_id) %>% 
#   pull()


#7.0 load land shape file for mapping####
land <- st_read(file.path("map_data", "land_polygon", "ne_10m_land.shp")) 

#8.0 set twilight error distribution####
alpha <- c(2, 1)

matplot(0:50, dlnorm(0:50, alpha[1], alpha[2]),
        type = "l", col = "orange", lty = 1, lwd = 2, ylab = "Density", xlab = "twilight error (min)")
abline(h = 0)

#9.0 set movement model distribution####
beta  <- c(1.0, 0.14)

matplot(0:100, dgamma(0:100, beta[1], beta[2]),
        type = "l", col = "orange", lty = 1,lwd = 2, ylab = "Density", xlab = "km/h")
abline(h = 0)

#10.0 set up landmask prior#### 

#load ocean raster
orast <- terra::rast(file.path("map_data", "oceanraster", "lsmask.oisst.nc"))
plot(orast)

#rotate raster to coordinates between -180 and 180
orast.ll <- terra::rotate(orast)
plot(orast.ll)

#define the extent of the mask
#(xmin, xmax, ymin, ymax)
e <- ext(-85, -1, 25, 70)
xlim <- c(-85, -1)
ylim <- c(25, 70)

#crop raster to above boundary
orast.m <- terra::crop(orast.ll, e)
plot(orast.m)

#set land (values == 0) to NA
orast.m[orast.m == 0] <- NA 
plot(orast.m)

#function for setting up the spatial probability as a prior for use during MCMC sampling later
lookup <- function(r, xlim, ylim) {
  r <- as.matrix(r, wide = TRUE)[nrow(r):1,]
  
  xbin <- seq(xlim[1], xlim[2], length = ncol(r) + 1)
  ybin <- seq(ylim[1], ylim[2], length = nrow(r) + 1)
  
  function(p) {
    r[cbind(.bincode(p[, 2], ybin), .bincode(p[, 1], xbin))]
  }
}

prob.a <- lookup(orast.m, xlim = xlim, ylim = ylim)

#landmask prior - land locations not allowed
log.prior <- function(p) {
  f <- prob.a(p)
  ifelse(is.na(f), -10, 0)
}

###############################################################################
#SECTION 2 - model runs####

#1.0 set burnin####
burnin <- 25000

##############################################################################
#SECTION 2.1 - run all birds no SST####

system.time({

  #2.0 loop through each bird####
  for (i in 1:length(dlist)){

    set.seed(1)

    #2.1 set up:####

    #print deploy id
    print(dlist[i])

    #filter to one bird
    twl.sub <- twl %>% filter(individ_id == dlist[i]) %>%
      arrange(Twilight)

    meta.sub <- meta %>% filter(individ_id == dlist[i])

    #set zenith and zenith0
    zenith <- meta.sub$zenith
    zenith0 <- zenith + 1.5

    #colony coordinates
    lon.deploy <- meta.sub$col_lon
    lat.deploy <- meta.sub$col_lat

    #2.2 calculate initial path####
    path <- thresholdPath(twl.sub$Twilight, twl.sub$Rise, zenith = zenith, tol=0.08)

    #pull out x0 and z0 from initial path location estimates
    x0 <- path$x
    z0 <- trackMidpts(x0)

    #plot initial path to check
    png(filename = file.path("figs", "sgat_model_diagnostics", "maps",
                             paste0(dlist[i], "_initial path.png")),
        width = 10, height = 10, units = "in", res = 300)

    print(ggplot() +
            geom_sf(data = land, fill = "grey35", color = "grey35", size = 0.2, alpha = 0.1) +
            coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
            geom_point(data = as.data.frame(path$x), aes(x = lon, y = lat), color = "cornflowerblue") +
            geom_path(data = as.data.frame(path$x), aes(x = lon, y = lat), color = "cornflowerblue") +
            geom_point(aes(lon.deploy, lat.deploy), color = "firebrick", size = 2.5))

    dev.off()

    #2.3 set up initial model run####
    model <- thresholdModel(twilight = twl.sub$Twilight,
                            rise = twl.sub$Rise,
                            twilight.model = "ModifiedLogNormal",
                            alpha = alpha,
                            beta = beta,
                            logp.x = log.prior, logp.z = log.prior,
                            x0 = x0,
                            z0 = z0,
                            zenith = zenith0,
                            fixedx = FALSE,
                            missing = twl.sub$missing)

    proposal.x <- mvnorm(S = diag(c(0.005,0.005)), n = nlocation(x0))
    proposal.z <- mvnorm(S = diag(c(0.005,0.005)), n = nlocation(z0))

    #2.4 Burn-in model run####
    fit.burn <- estelleMetropolis(model, proposal.x, proposal.z, iters = burnin, chains = 3)


    #2.5 Tuning model run####
    x0 <- chainLast(fit.burn$x)
    z0 <- chainLast(fit.burn$z)

    model <- thresholdModel(twilight = twl.sub$Twilight,
                            rise = twl.sub$Rise,
                            twilight.model = "LogNormal",
                            alpha = alpha,
                            beta = beta,
                            logp.x = log.prior, logp.z = log.prior,
                            x0 = x0,
                            z0 = z0,
                            zenith = zenith0,
                            fixedx = FALSE,
                            missing = twl.sub$missing)

    proposal.x <- mvnorm(S = diag(c(0.005, 0.005)), n = nlocation(x0))
    proposal.z <- mvnorm(S = diag(c(0.005, 0.005)), n = nlocation(z0))

    fit.tun <- estelleMetropolis(model, proposal.x, proposal.z, iters = 10000, chains = 3)

    for (k in 1:3) {
      proposal.x <- mvnorm(chainCov(fit.tun$x), s = 0.2)
      proposal.z <- mvnorm(chainCov(fit.tun$z), s = 0.2)

      fit.tun <- estelleMetropolis(model, proposal.x, proposal.z, x0 = chainLast(fit.tun$x),
                                   z0 = chainLast(fit.tun$z), iters = 10000, chains = 3)

    }

    #2.6 Final model run####
    proposal.x <- mvnorm(chainCov(fit.tun$x), s = 0.25)
    proposal.z <- mvnorm(chainCov(fit.tun$z), s = 0.25)

    fit <- estelleMetropolis(model, proposal.x, proposal.z, x0 = chainLast(fit.tun$x),
                             z0 = chainLast(fit.tun$z), iters = 5000, thin = 15, chains = 3)

    #2.7 save model results####

    saveRDS(fit, file.path("data_processed", "model_results",
                           paste0(dlist[i], "_run1_burnIN", burnin,".rds")))

    #2.8 produce quick map of model output####

    #set up data
    r <- rast(nrows = 2 * diff(ylim), ncols = 2 * diff(xlim), xmin = xlim[1] - 5,
              xmax = xlim[2] + 5, ymin = ylim[1] - 5, ymax = ylim[2] + 5, crs = crs(land))

    s <- SGAT::slices(type = "intermediate", breaks = "day", mcmc = fit, grid = r)
    sk <- SGAT::slice(s, sliceIndices(s))

    sm <- locationSummary(fit$x, time = fit$model$time, collapse = TRUE) %>%
      rename(Lon.50 = "Lon.50%",
             Lat.50 = "Lat.50%",
             Lon.2.5 = "Lon.2.5%",
             Lat.2.5 = "Lat.2.5%",
             Lon.97.5 = "Lon.97.5%",
             Lat.97.5 = "Lat.97.5%")

    #map
    png(file.path("figs", "sgat_model_diagnostics", "maps",
                  paste0(dlist[i], "_run1_burnIN", burnin, ".png")),
        width = 10, height = 10, units = "in", res = 300)

    print(ggplot() +
            geom_spatraster(data = rast(sk)) +
            scale_fill_viridis(direction = -1, na.value = "white") +
            geom_sf(data = land, fill = "grey35", color = "grey35", size = 0.2, alpha = 0.1) +
            coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
            geom_point(data = sm, aes(x = Lon.50, y = Lat.50), color = "red") +
            geom_path(data = sm, aes(x = Lon.50, y = Lat.50), color = "red", linewidth = 0.3) )

    dev.off()


    #2.9 diagnostic plots####
    cfit <- chainCoda(fit$x)
    nloc <- as.numeric(dim(cfit[[1]])[2])

    #rhat check
    rh <- gelman.diag(cfit, confidence = 0.9, transform = FALSE, autoburnin = FALSE,
                      multivariate = FALSE)

    rh.Lat <- data.frame(loc = names(rh$psrf[((nloc/2) + 1):nloc, 2]),
                         rhat = as.numeric(rh$psrf[((nloc/2) + 1):nloc, 2]),
                         date = as.Date(fit$model$time)) %>%
      mutate(rhat1.05 = ifelse(rhat >= 1.05, "yes", "no"),
             coords = "Lat") %>%
      filter(!is.na(rhat))

    rh.Lon <- data.frame(loc = names(rh$psrf[1:(nloc/2), 2]),
                         rhat = as.numeric(rh$psrf[1:(nloc/2), 2]),
                         date = as.Date(fit$model$time)) %>%
      mutate(rhat1.05 = ifelse(rhat >= 1.05, "yes", "no"),
             coords = "Lon") %>%
      filter(!is.na(rhat))

    rhat <- rbind(rh.Lat, rh.Lon)

    #save rhat
    saveRDS(rhat, file.path("data_processed", "model_results",
                            paste0(dlist[i], "_run1_burnIN", burnin, "_rhat.rds")))

    #plot rhat
    png(file.path("figs", "sgat_model_diagnostics", "rhat",
                  paste0(dlist[i], "_run1_burnIN", burnin, "_rhat_plot.png")),
        width = 9, height = 6, units = "in", res = 300)

    print(ggplot(data = rhat, aes(date, rhat, colour = rhat1.05)) +
            geom_point() +
            scale_color_grey() +
            facet_wrap(~coords) +
            ylim(0.99, 2) +
            geom_hline(yintercept = 1.1))

    dev.off()


    #multi-page plots (trace, dens, interval)

    #make new output folder named the deploy ID to hold the output plots
    dir.create(path = file.path("figs", "sgat_model_diagnostics",
                                paste0(dlist[i], "_run1")))


    lon.list <- names(cfit[[1]][1, 1:(nloc/2)])
    lat.list <- names(cfit[[1]][1, ((nloc/2)+1):nloc])

    npage <- ceiling((nloc/2)/(6*8))

    startv <- seq(1, nloc, by = c(6*8))

    for(k in 1:npage){

      #interval plots
      png(file.path("figs", "sgat_model_diagnostics",
                    paste0(dlist[i], "_run1"),
                    paste0(dlist[i], "_run1_burnIN", burnin, "_LAT_interval_Page", k,".png")),
          width = 9, height = 9, units = "in", res = 300)

      print(mcmc_intervals(cfit,
                           pars = c(lat.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]) ))

      dev.off()

      png(file.path("figs", "sgat_model_diagnostics",
                    paste0(dlist[i], "_run1"),
                    paste0(dlist[i], "_run1_burnIN", burnin, "_LON_interval_Page", k,".png")),
          width = 9, height = 9, units = "in", res = 300)

      print(mcmc_intervals(cfit,
                           pars = c(lon.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]) ))

      dev.off()

      #trace plots
      png(file.path("figs", "sgat_model_diagnostics",
                    paste0(dlist[i], "_run1"),
                    paste0(dlist[i], "_run1_burnIN", burnin, "_LAT_trace_Page", k,".png")),
          width = 18, height = 9, units = "in", res = 300)

      print(mcmc_trace(cfit,
                       pars = c(lat.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]),
                       facet_args = list(nrow = 6,
                                         ncol = 8,
                                         scales = "fixed")) )

      dev.off()

      png(file.path("figs", "sgat_model_diagnostics",
                    paste0(dlist[i], "_run1"),
                    paste0(dlist[i], "_run1_burnIN", burnin, "_LON_trace_Page", k,".png")),
          width = 18, height = 9, units = "in", res = 300)

      print(mcmc_trace(cfit,
                       pars = c(lon.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]),
                       facet_args = list(nrow = 6,
                                         ncol = 8,
                                         scales = "fixed")) )

      dev.off()

      #dens plot
      png(file.path("figs", "sgat_model_diagnostics",
                    paste0(dlist[i], "_run1"),
                    paste0(dlist[i], "_run1_burnIN", burnin, "_LAT_dens_Page", k,".png")),
          width = 18, height = 9, units = "in", res = 300)

      print(mcmc_dens_overlay(cfit,
                              pars = c(lat.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]),
                              facet_args = list(nrow = 6,
                                                ncol = 8,
                                                scales = "fixed")) )

      dev.off()

      png(file.path("figs", "sgat_model_diagnostics",
                    paste0(dlist[i], "_run1"),
                    paste0(dlist[i], "_run1_burnIN", burnin, "_LON_dens_Page", k,".png")),
          width = 18, height = 9, units = "in", res = 300)

      print(mcmc_dens_overlay(cfit,
                              pars = c(lon.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]),
                              facet_args = list(nrow = 6,
                                                ncol = 8,
                                                scales = "fixed")) )

      dev.off()

    }


  }
  rm(i,k)

})

###############################################################################
#SECTION 2.2 - repeat runs of a subset of birds####
# Gull - CANADA_101512900, CANADA_105519278, CANADA_105519287
# James - CANADA_112508090, CANADA_112509805, CANADA_112509807

num.additional.runs <- 4
run.list <- seq(2, num.additional.runs + 1)

system.time({

  #2.0 loop through each bird####
  for (i in 1:length(dlist.sub)){

    set.seed(2)

    #filter to one bird
    twl.sub <- twl %>% filter(individ_id == dlist.sub[i]) %>%
      arrange(Twilight)

    meta.sub <- meta %>% filter(individ_id == dlist.sub[i])

    #set zenith and zenith0
    zenith <- meta.sub$zenith
    zenith0 <- zenith + 1.5

    #colony coordinates
    lon.deploy <- meta.sub$col_lon
    lat.deploy <- meta.sub$col_lat

    for (t in 1:length(run.list)){

      #2.1 set up:####

      #print deploy id
      print(paste0(dlist.sub[i], " run: ", run.list[t]))

      #2.2 calculate initial path####
      path <- thresholdPath(twl.sub$Twilight, twl.sub$Rise, zenith = zenith, tol=0.08)

      #pull out x0 and z0 from initial path location estimates
      x0 <- path$x
      z0 <- trackMidpts(x0)


      #2.3 set up initial model run####
      model <- thresholdModel(twilight = twl.sub$Twilight,
                              rise = twl.sub$Rise,
                              twilight.model = "ModifiedLogNormal",
                              alpha = alpha,
                              beta = beta,
                              logp.x = log.prior, logp.z = log.prior,
                              x0 = x0,
                              z0 = z0,
                              zenith = zenith0,
                              fixedx = FALSE,
                              missing = twl.sub$missing)

      proposal.x <- mvnorm(S = diag(c(0.005,0.005)), n = nlocation(x0))
      proposal.z <- mvnorm(S = diag(c(0.005,0.005)), n = nlocation(z0))

      #2.4 Burn-in model run####
      fit.burn <- estelleMetropolis(model, proposal.x, proposal.z, iters = burnin, chains = 3)


      #2.5 Tuning model run####
      x0 <- chainLast(fit.burn$x)
      z0 <- chainLast(fit.burn$z)

      model <- thresholdModel(twilight = twl.sub$Twilight,
                              rise = twl.sub$Rise,
                              twilight.model = "LogNormal",
                              alpha = alpha,
                              beta = beta,
                              logp.x = log.prior, logp.z = log.prior,
                              x0 = x0,
                              z0 = z0,
                              zenith = zenith0,
                              fixedx = FALSE,
                              missing = twl.sub$missing)

      proposal.x <- mvnorm(S = diag(c(0.005, 0.005)), n = nlocation(x0))
      proposal.z <- mvnorm(S = diag(c(0.005, 0.005)), n = nlocation(z0))

      fit.tun <- estelleMetropolis(model, proposal.x, proposal.z, iters = 10000, chains = 3)

      for (k in 1:3) {
        proposal.x <- mvnorm(chainCov(fit.tun$x), s = 0.2)
        proposal.z <- mvnorm(chainCov(fit.tun$z), s = 0.2)

        fit.tun <- estelleMetropolis(model, proposal.x, proposal.z, x0 = chainLast(fit.tun$x),
                                     z0 = chainLast(fit.tun$z), iters = 10000, chains = 3)

      }

      #2.6 Final model run####
      proposal.x <- mvnorm(chainCov(fit.tun$x), s = 0.25)
      proposal.z <- mvnorm(chainCov(fit.tun$z), s = 0.25)

      fit <- estelleMetropolis(model, proposal.x, proposal.z, x0 = chainLast(fit.tun$x),
                               z0 = chainLast(fit.tun$z), iters = 5000, thin = 15, chains = 3)

      #2.7 save model results####

      saveRDS(fit, file.path("data_processed", "model_results",
                             paste0(dlist.sub[i], "_run", run.list[t], "_burnIN", burnin,".rds")))

      #2.8 produce quick map of model output####

      #set up data
      r <- rast(nrows = 2 * diff(ylim), ncols = 2 * diff(xlim), xmin = xlim[1] - 5,
                xmax = xlim[2] + 5, ymin = ylim[1] - 5, ymax = ylim[2] + 5, crs = crs(land))

      s <- SGAT::slices(type = "intermediate", breaks = "day", mcmc = fit, grid = r)
      sk <- SGAT::slice(s, sliceIndices(s))

      sm <- locationSummary(fit$x, time = fit$model$time, collapse = TRUE) %>%
        rename(Lon.50 = "Lon.50%",
               Lat.50 = "Lat.50%",
               Lon.2.5 = "Lon.2.5%",
               Lat.2.5 = "Lat.2.5%",
               Lon.97.5 = "Lon.97.5%",
               Lat.97.5 = "Lat.97.5%")

      #map
      png(file.path("figs", "sgat_model_diagnostics", "maps",
                    paste0(dlist.sub[i], "_run", run.list[t], "_burnIN", burnin, ".png")),
          width = 10, height = 10, units = "in", res = 300)

      print(ggplot() +
              geom_spatraster(data = rast(sk)) +
              scale_fill_viridis(direction = -1, na.value = "white") +
              geom_sf(data = land, fill = "grey35", color = "grey35", size = 0.2, alpha = 0.1) +
              coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
              geom_point(data = sm, aes(x = Lon.50, y = Lat.50), color = "red") +
              geom_path(data = sm, aes(x = Lon.50, y = Lat.50), color = "red", linewidth = 0.3) )

      dev.off()


      #2.9 diagnostic plots####
      cfit <- chainCoda(fit$x)
      nloc <- as.numeric(dim(cfit[[1]])[2])

      #rhat check
      rh <- gelman.diag(cfit, confidence = 0.9, transform = FALSE, autoburnin = FALSE,
                        multivariate = FALSE)

      rh.Lat <- data.frame(loc = names(rh$psrf[((nloc/2) + 1):nloc, 2]),
                           rhat = as.numeric(rh$psrf[((nloc/2) + 1):nloc, 2]),
                           date = as.Date(fit$model$time)) %>%
        mutate(rhat1.05 = ifelse(rhat >= 1.05, "yes", "no"),
               coords = "Lat") %>%
        filter(!is.na(rhat))

      rh.Lon <- data.frame(loc = names(rh$psrf[1:(nloc/2), 2]),
                           rhat = as.numeric(rh$psrf[1:(nloc/2), 2]),
                           date = as.Date(fit$model$time)) %>%
        mutate(rhat1.05 = ifelse(rhat >= 1.05, "yes", "no"),
               coords = "Lon") %>%
        filter(!is.na(rhat))

      rhat <- rbind(rh.Lat, rh.Lon)

      #save rhat
      saveRDS(rhat, file.path("data_processed", "model_results",
                              paste0(dlist.sub[i], "_run", run.list[t], "_burnIN", burnin, "_rhat.rds")))

      #plot rhat
      png(file.path("figs", "sgat_model_diagnostics", "rhat",
                    paste0(dlist.sub[i], "_run", run.list[t], "_burnIN", burnin, "_rhat_plot.png")),
          width = 9, height = 6, units = "in", res = 300)

      print(ggplot(data = rhat, aes(date, rhat, colour = rhat1.05)) +
              geom_point() +
              scale_color_grey() +
              facet_wrap(~coords) +
              ylim(0.99, 2) +
              geom_hline(yintercept = 1.1))

      dev.off()


      #multi-page plots (trace, dens, interval)

      #make new output folder named the deploy ID (plus run number) to hold the output plots
      dir.create(path = file.path("figs", "sgat_model_diagnostics",
                                  paste0(dlist.sub[i], "_run", run.list[t])))

      lon.list <- names(cfit[[1]][1, 1:(nloc/2)])
      lat.list <- names(cfit[[1]][1, ((nloc/2)+1):nloc])

      npage <- ceiling((nloc/2)/(6*8))

      startv <- seq(1, nloc, by = c(6*8))

      for(k in 1:npage){

        #interval plots
        png(file.path("figs", "sgat_model_diagnostics",
                      paste0(dlist.sub[i], "_run", run.list[t]),
                      paste0(dlist.sub[i], "_run", run.list[t], "_burnIN", burnin, "_LAT_interval_Page", k,".png")),
            width = 9, height = 9, units = "in", res = 300)

        print(mcmc_intervals(cfit,
                             pars = c(lat.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]) ))

        dev.off()

        png(file.path("figs", "sgat_model_diagnostics",
                      paste0(dlist.sub[i], "_run", run.list[t]),
                      paste0(dlist.sub[i], "_run", run.list[t], "_burnIN", burnin, "_LON_interval_Page", k,".png")),
            width = 9, height = 9, units = "in", res = 300)

        print(mcmc_intervals(cfit,
                             pars = c(lon.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]) ))

        dev.off()

        #trace plots
        png(file.path("figs", "sgat_model_diagnostics",
                      paste0(dlist.sub[i], "_run", run.list[t]),
                      paste0(dlist.sub[i], "_run", run.list[t], "_burnIN", burnin, "_LAT_trace_Page", k,".png")),
            width = 18, height = 9, units = "in", res = 300)

        print(mcmc_trace(cfit,
                         pars = c(lat.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]),
                         facet_args = list(nrow = 6,
                                           ncol = 8,
                                           scales = "fixed")) )

        dev.off()

        png(file.path("figs", "sgat_model_diagnostics",
                      paste0(dlist.sub[i], "_run", run.list[t]),
                      paste0(dlist.sub[i], "_run", run.list[t], "_burnIN", burnin, "_LON_trace_Page", k,".png")),
            width = 18, height = 9, units = "in", res = 300)

        print(mcmc_trace(cfit,
                         pars = c(lon.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]),
                         facet_args = list(nrow = 6,
                                           ncol = 8,
                                           scales = "fixed")) )

        dev.off()

        #dens plot
        png(file.path("figs", "sgat_model_diagnostics",
                      paste0(dlist.sub[i], "_run", run.list[t]),
                      paste0(dlist.sub[i], "_run", run.list[t], "_burnIN", burnin, "_LAT_dens_Page", k,".png")),
            width = 18, height = 9, units = "in", res = 300)

        print(mcmc_dens_overlay(cfit,
                                pars = c(lat.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]),
                                facet_args = list(nrow = 6,
                                                  ncol = 8,
                                                  scales = "fixed")) )

        dev.off()

        png(file.path("figs", "sgat_model_diagnostics",
                      paste0(dlist.sub[i], "_run", run.list[t]),
                      paste0(dlist.sub[i], "_run", run.list[t], "_burnIN", burnin, "_LON_dens_Page", k,".png")),
            width = 18, height = 9, units = "in", res = 300)

        print(mcmc_dens_overlay(cfit,
                                pars = c(lon.list[startv[k]:min((startv[k]+(6*8)-1), nloc/2)]),
                                facet_args = list(nrow = 6,
                                                  ncol = 8,
                                                  scales = "fixed")) )

        dev.off()

      }
    }


  }
  rm(i,k,t)

})

###############################################################################


