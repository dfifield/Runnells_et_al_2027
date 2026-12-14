###############################################################################
#project: ATPU GLS analysis method comparison
#3. map the track data for each bird
#date: Dec 20, 2023
#author: Ariel Lenske
###############################################################################

#packages
library(tidyverse)
library(ggplot2)
library(sf)
library(viridis)
library(patchwork)
library(lubridate)

#load gls location estimates
gls <- readRDS(file.path("data_processed", "sgat_loc_est_ATPU_all.rds"))
names(gls)

#read in deployment metadata
metaGull <- readRDS(file.path("data_raw", "ATPUmetadataGull_New.rds")) 
metaJames <- readRDS(file.path("data_raw", "ATPUmetadataJames_New.rds")) 

#combine metadata from the two islands into one dataframe
meta <- bind_rows(metaGull, metaJames)

#add an modelID column 
gls <- gls %>%
  mutate(model_id = paste0(id_method, "_run", iteration))

#list of deployment ids
dlist <- gls %>% dplyr::select(model_id) %>% distinct() %>% pull()

#setup basic things for map 
land <- st_read(file.path("map_data", "land_polygon", "ne_10m_land.shp")) 

#plot each bird separately
for(i in 1:length(dlist)){
  
  id <- dlist[i]
  bird <- gls %>% dplyr::filter(model_id == id) 
  
  ind_id <- bird %>% dplyr::select(individ_id) %>% distinct() %>% pull()
  dep <- meta %>% dplyr::filter(individ_id == ind_id) 
  
  
  #subsets of locations that converged (equinox and not equinox)
  ebird <- bird %>% dplyr::filter(equinox == "yes" & rhat1.05 == "converged") 
  oebird <- bird %>% dplyr::filter(equinox == "no" & rhat1.05 == "converged") 
  
  #subset of locations that did not converge 
  dncbird <- bird %>% dplyr::filter(rhat1.05 == "did not converge")
  
  
  stime <- min(bird$date_time) - hours(4)
  etime <- max(bird$date_time) + hours(4)
  
  lims <- c(stime, etime)
  
  xmin <- min(min(bird$long, na.rm = TRUE), min(dep$col_lon, na.rm = TRUE)) - 1
  xmax <- max(max(bird$long, na.rm = TRUE), max(dep$col_lon, na.rm = TRUE)) + 1
  ymin <- min(min(bird$lat, na.rm = TRUE), min(dep$col_lat, na.rm = TRUE)) - 1
  ymax <- max(max(bird$lat, na.rm = TRUE), max(dep$col_lat, na.rm = TRUE)) + 1

  #map
  p1 <- ggplot(data = land) +
    geom_sf(color = "black", fill = "grey90") +
    coord_sf(xlim = c(xmin, xmax), ylim = c(ymin, ymax), expand = FALSE) +

    geom_point(data = dncbird,
               aes(long, lat), size = 0.8, shape = 3, color = "black") +
    geom_point(data = ebird,
               aes(long, lat), size = 0.8, shape = 21, fill = "white", color = "grey40") +
    geom_point(data = oebird,
               aes(long, lat, color = date_time), alpha = 0.8, size = 1.5) +
    geom_point(data = dep,
               aes(col_lon, col_lat), color = "red", size = 2) +
    scale_color_gradientn(name = "timestamp",
                          colors = viridis(40, direction = -1, begin = 0, end = 1),
                          trans = "time") +
    theme(legend.position = "top") +
    guides(colour = guide_colourbar(barwidth=25)) +
    ylab("Latitude") + xlab("Longitude") +
    ggtitle(paste0(id, " ", dep$colony)) 
  
  #latitude vs time
  p2 <- ggplot() + 
    geom_ribbon(data = bird, aes(x = date_time, ymin = Lat.2.5, ymax = Lat.97.5),
                color = "lightblue", fill = "lightblue", alpha = 0.15) +
    geom_point(data = dncbird, 
               aes(x = date_time, y = lat), size = 1.1, shape = 3, color = "black") + 
    geom_point(data = ebird, 
               aes(x = date_time, y = lat), size = 1.1, shape = 21, fill = "white", color = "grey40") + 
    geom_point(data = oebird, aes(x = date_time, y = lat, color = date_time)) +
    scale_color_gradientn(name = "timestamp", #color scale formatting
                          colors = viridis(40, direction = -1, begin = 0, end = 1),
                          trans = "time") +
    scale_x_datetime(date_breaks = "1 month", #x axis formatting
                     date_minor_breaks = "1 month",
                     date_labels = "%d-%b",
                     timezone = "UTC",
                     expand = c(0, 0)) +
   theme(legend.position = "none", #more plot formatting
          panel.grid.minor.x = element_line(colour="lightgrey", linewidth = 0.5),
          panel.grid.major.x = element_line(colour="lightgrey", linewidth = 0.5)) +
    guides(colour = guide_colourbar(barwidth=25)) +
    ylab("Latitude") + xlab("Time")
  
  
  #longitude vs time
  p3 <- ggplot() + 
    geom_ribbon(data = bird, aes(x = date_time, ymin = Lon.2.5, ymax = Lon.97.5),
                color = "lightblue", fill = "lightblue", alpha = 0.15) +
    geom_point(data = dncbird, 
               aes(x = date_time, y = long), size = 1.1, shape = 3, color = "black") +
    geom_point(data = ebird, 
               aes(x = date_time, y = long), size = 1.1, shape = 21, fill = "white", color = "grey40") + 
    geom_point(data = oebird, aes(x = date_time, y = long, color = date_time)) +
    scale_color_gradientn(name = "timestamp", #color scale formatting
                          colors = viridis(40, direction = -1, begin = 0, end = 1),
                          trans = "time") +
    scale_x_datetime(date_breaks = "1 month", #x axis formatting
                     date_minor_breaks = "1 month",
                     date_labels = "%d-%b",
                     timezone = "UTC",
                     expand = c(0, 0)) +
    theme(legend.position = "none", #more plot formatting
          panel.grid.minor.x = element_line(colour="lightgrey", linewidth = 0.5),
          panel.grid.major.x = element_line(colour="lightgrey", linewidth = 0.5)) +
    guides(colour = guide_colourbar(barwidth=25)) +
    ylab("Longitude") + xlab("Time")
  
  
  png(filename = file.path("figs", "sgat_individual_bird_plots",
                           paste0(id, " ", dep$colony, ".png")),
      width=9, height=12, units="in", res=300,
      type = "cairo") 
  
  print(p1/p2/p3 +
          plot_layout(heights = c(2, 0.6, 0.6)))
  
  dev.off()
  
  
}
rm(i)