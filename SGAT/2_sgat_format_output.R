###############################################################################
#project: ATPU GLS analysis method comparison
#2. SGAT format output
#date: Dec 20, 2023
#author: Ariel Lenske
###############################################################################

#packages
library(tidyverse)
library(lubridate)
library(SGAT)
library(openxlsx)

#set system time zone to utc
Sys.setenv(TZ = "UTC")

###############################################################################
#SECTION 1 - median tracks####

#read in deployment metadata
metaGull <- readRDS(file.path("data_raw", "ATPUmetadataGull_New.rds")) 
metaJames <- readRDS(file.path("data_raw", "ATPUmetadataJames_New.rds")) 

#combine metadata from the two islands into one dataframe
meta <- bind_rows(metaGull, metaJames)

#list model results files
#model results
files <- list.files(file.path("data_processed", "model_results"),
                    pattern = "25000.rds", full.names = TRUE)

fnames <- list.files(file.path("data_processed", "model_results"),
                    pattern = "25000.rds")

#rhat values (measure of convergence)
rfiles <- list.files(file.path("data_processed", "model_results"),
                    pattern = "25000_rhat.rds", full.names = TRUE)

rfnames <- list.files(file.path("data_processed", "model_results"),
                     pattern = "25000_rhat.rds")


loc.list <- list()

##1. loop through each bird and pull out median track info from the model results files

for(i in 1:length(files)){
  
  #tagID based on file names
  ids <- data.frame(fname = fnames[i]) %>%
    mutate(individ_id = str_extract(fname, ".+?(?=_burnIN)")) %>%
    dplyr::select(individ_id) %>%
    pull()
  
  fit <- readRDS(files[i])
  rhat <- readRDS(rfiles[i])
  
  rhat_lat <- rhat %>% dplyr::filter(coords == "Lat") %>% tibble::rowid_to_column("ID") %>%
    dplyr::select(ID, rhat_lat = rhat)
  
  rhat_lon <- rhat %>% dplyr::filter(coords == "Lon") %>% tibble::rowid_to_column("ID") %>%
    dplyr::select(ID, rhat_lon = rhat)
  
  
  rhat <- left_join(rhat_lat, rhat_lon) %>% 
    mutate(rhat1.05 = ifelse(rhat_lat >= 1.05 & rhat_lon >= 1.05 | rhat_lon >= 1.05 | rhat_lat >= 1.05, 
                             "did not converge", "converged"))
    
  
  loc <- locationSummary(fit$x, time = fit$model$time, collapse = TRUE) 
  
  loc <- loc %>%
    tibble::rowid_to_column("ID") %>%
    mutate(date = as.Date(Time),
           individ_id = str_extract(ids, ".+?(?=_run)"),
           method = if_else(str_detect(ids, "SST"),"SGAT_SST", "SGAT_noSST"),
           id_method = paste0(substr(individ_id, 8, 16), "_", method),
           iteration = as.numeric(str_extract(ids,"(?<=run)[0-9]*")))
  
  
  loc <- loc %>%
    dplyr::select(ID,
                  date_time = Time,
                  long = 'Lon.50%',
                  lat = 'Lat.50%',
                  Lon.2.5 = "Lon.2.5%",
                  Lat.2.5 = "Lat.2.5%",
                  Lon.97.5 = "Lon.97.5%",
                  Lat.97.5 = "Lat.97.5%",
                  individ_id, method, id_method, iteration)
  
  loc <- left_join(loc, rhat)
  
  loc.list[[i]] <- loc
  
}
rm(i, rhat_lon, rhat_lat, rhat)


##2. combine into single data frame
locs <- bind_rows(loc.list)

##3. join with metadata and add useful filtering and plotting variables
locs <- left_join(locs, meta %>% 
                   dplyr::select(colony, individ_id)) %>%
  mutate(mon.day = as.numeric(format(date_time, format="%m.%d"))) %>%
  mutate(equinox = if_else(!((mon.day >= 2.21 & mon.day <= 4.04) |
                               (mon.day >= 9.07 & mon.day <= 10.20)), "no", "yes")) 

##4. subset to just output variables requested (filter out unconverged location estimates)
locs.sub.Gull <- locs %>%
  dplyr::filter(rhat1.05 == "converged" & colony == "Gull") %>%
  dplyr::select(date_time, long, lat, individ_id, method, id_method, iteration, equinox)

locs.sub.James <- locs %>%
  dplyr::filter(rhat1.05 == "converged" & colony == "James") %>%
  dplyr::select(date_time, long, lat, individ_id, method, id_method, iteration, equinox)


##5. save files
#outputs in requested format
#.rds files
saveRDS(locs.sub.Gull, file.path("data_processed", "Gull_SGAT_output.rds"))
saveRDS(locs.sub.James, file.path("data_processed", "James_SGAT_output.rds"))
#.xlsx
write.xlsx(locs.sub.Gull, file.path("data_processed", "Gull_SGAT_output.xlsx"),
           colNames = TRUE)
write.xlsx(locs.sub.James, file.path("data_processed", "James_SGAT_output.xlsx"),
           colNames = TRUE)


#output with more varibles
saveRDS(locs, file.path("data_processed", "sgat_loc_est_ATPU_all.rds"))


