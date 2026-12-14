# Get positions from twilights in dat, filtered by dates and individual ID in rec.
# Subsequently, filter out points where position estimation failed
get.pos <- function(rec, dat){
  message("Processing ", rec$label)
  dat <- filter(dat, individ_id == rec$individ_id, 
                between(tfirst, rec$departure, rec$arrival))
  
  # Get positions
  pos <-   coord(
    tFirst = dat$tfirst,
    tSecond = dat$tsecond,
    type = dat$twl_type,
    degElevation = rec$sol_angle
  )
  cat("\n")
  
  # Add locations to dat and remove any where position estimation failed, or
  # where points are outside study area limits
  ret <- dat %>% 
    mutate(long = pos[, 1], 
           lat = pos[, 2],
           label = rec$label,
           colony = rec$colony) %>% 
    # Remove failed positions and those outside study area
    filter(!is.na(long) & !is.na(lat),
           between(long, pos.limits$long["min"], pos.limits$long["max"]),
           between(lat, pos.limits$lat["min"], pos.limits$lat["max"]),
           ) %>% 
    st_as_sf(coords = c("long", "lat"), crs = 4326, remove = FALSE) 
  
  ret
}

# produce a leaflet map of pos, including positions on land if inc.land == TRUE
create.leaflet.map <- function(pos, inc.land = TRUE) {
  
  pos$month <- month(pos$tfirst)
  pal <- leaflet::colorFactor(
    c(
      Jan = "cyan",
      Feb = "magenta",
      Mar = "grey60",
      Apr = "black",
      May = "sienna",
      Jun = "red",
      Jul = "olivedrab1",
      Aug = "white",
      Sep = "plum1",
      Oct = "forestgreen",
      Nov = "yellow",
      Dec = "blue"
    ),
    domain = pos$month
  )
  
  birds <- unique(pos$label)
  m <-
    leaflet(data = pos,
            options = leafletOptions(preferCanvas = TRUE)) %>%
    # Options help to speed up rendering. NOTE - dont't use addProviderTiles
    # if you want to save the map and reload in a subsequent R session - it won't
    # work.
    addTiles(options = tileOptions(updateWhenZooming = FALSE,
                                   updateWhenIdle = FALSE))
  
  for (bird in birds) {
    # include positions on land?
    if (inc.land) {
      dat <- filter(pos, label == bird) # include land positions
    } else {
      dat <- dat <- filter(pos, label == bird, lsmask == 1) # remove positions on land
    }
    
    m <-   addCircleMarkers(
      m,
      lng = ~ long,
      lat = ~ lat,
      radius = 3,
      color = ~ pal(month),
      label = ~ tfirst,
      stroke = FALSE,
      fillOpacity = 0.75,
      group = bird,
      data = dat
    )
  }
  
  groups <- c(birds)
  m <- addLegend(m,
                 "topleft",
                 pal = pal,
                 values = ~ month,
                 title = "Month") %>%
    addMouseCoordinates() %>%
    addScaleBar(position = "bottomright", options = scaleBarOptions(imperial = FALSE)) %>%
    addLayersControl(overlayGroups = groups,
                     options = layersControlOptions(collapsed = FALSE)) %>%
    hideGroup(groups)
  m
}

# Save output positions for one colony removing land positions.
save_colony_output <- function(dat){
  outpos <- dat %>%
    filter(lsmask == 1) %>%
    mutate(
      date_time = tfirst,
      method = "GeoLight",
      individ_id = str_replace(individ_id, "CANADA_", ""),
      id_method = paste(individ_id, method, sep = "_"),
      iteration = 1
    ) %>%
    select(date_time, long, lat, individ_id, method, id_method, iteration) %>%
    st_drop_geometry()
  
  basefilename <- sprintf("%s_GeoLight_output", unique(dat$colony))
  message("Saving output for ", unique(dat$colony))
  
  saveRDS(outpos, file = here(genDataDir, paste0(basefilename, ".rds")))
  write.xlsx(outpos, file = here(genDataDir, paste0(basefilename, ".xlsx")),
             overwrite = TRUE)  
}

# Read a dataset (one method from one island) and deal with inconsistencies 
# in file naming, date formats, etc. 
# twl is the twilights 
# met contains metadata - most importantly the arrival and departure dates of 
#   each bird at the colony. These are used to filter the location data to only
#   include at-sea data.
read.dataset <- function(dataset, twl, met){
  message("Reading ", dataset$Island, " ", dataset$Method, " data...")
  
  filename <- here(genDataDir,
                   paste0(dataset$Island, "_", dataset$NameFormat, ".", 
                          dataset$FileType))
  if (dataset$FileType == "rds") {
    dat <- readRDS(filename)
  } else  if (dataset$FileType == "csv") {
    dat <- read_csv(filename, col_types = dataset$ColTypes)
  } else
    stop("Unknown FileType ", dataset$FileType)
  
  # Fix date format if needed
  if (!is.na(dataset$DateFormat))
    dat$date_time <- as.POSIXct(dat$date_time, format = dataset$DateFormat,
                                tz = "GMT")
  
  # Seatrack has name spelling issue
  if ("inivid_id" %in% names(dat)) {
    dat <- dat %>%
      rename(individ_id = inivid_id)
  }
  
  # munge data
  # 
  dat <- dat %>%
    mutate(
      colony = dataset$Island,
      individ_id = str_replace(individ_id, fixed("CANADA_"), ""),
      # deal with chr "" and convert NA to 1
      iteration = as.integer(iteration),
      iteration = case_when(is.na(iteration) ~ 1, .default = iteration),
      method = dataset$Method,
      # name in rds sometimes a bit different
      equinox =
        between(
          as.Date(date_time),
          as.Date(paste0(year(date_time), "-03-21")) - equi.remove.winter.side,
          as.Date(paste0(year(date_time), "-03-21")) + equi.remove.summer.side
        ) |
        between(
          as.Date(date_time),
          as.Date(paste0(year(date_time), "-09-21")) - equi.remove.summer.side,
          as.Date(paste0(year(date_time), "-09-21")) + equi.remove.winter.side
        )
    ) %>%
    select(method,
           colony,
           individ_id,
           date_time,
           equinox,
           iteration,
           long,
           lat) %>%
    # add departure/arrival dates
    left_join(select(met, individ_id, departure, arrival), by = c("individ_id")) %>% 
    # add good end dates
    left_join(good_end_dates, by = "individ_id")
  
  # Make sure all have a last date.
  stopifnot(all(!is.na(dat$last_date)))
  
  # Make sure all birds have departure/arrival dates
  stopifnot(!is.na(dat$arrival), !is.na(dat$departure))
  
  # Remove positions outside departure/arrival dates, after last_date, and
  # other problematic dates, if any.
  orig <- nrow(dat)
  dat <- filter(dat, between(date_time, departure, arrival),
                date_time < last_date,
                !(date(date_time) %in% remove_dates))
  if (orig > nrow(dat))
    message("\tremoved ", orig - nrow(dat), " positions outside departure/arrival dates")
    
  # Augment positions with twilight info to uniquely identify each position by
  # date and associated twilight pair so we can match corresponding
  # positions across methods later. Needed since daily positions times are not
  # consistent across methods.
  dat <- dat %>% 
    mutate(ind_iter = paste(.$individ_id, .$iteration, sep = "_iter_")) %>% 
    arrange(ind_iter) %>% 
    split(.$ind_iter) %>% 
    map_dfr(join.twl, twl = twl)
  
  # For anything except TwilightFree, assign "day" to be:
  #    -  the date of the time value half way between twilights (if 
  # present).
  #    - or just the date of date_time value (if method is "TwilightFree") after
  #      fixing a couple of niggles.
  #      
  # Note: Using mutate with case_when() (instead of an if/else) whined b/c it
  # computes both options for all rows and tfirst/tsecond are NA for
  # TwilightFree methods, so don't try to "tidyverse" this if into mutate/case_when.
  if (unique(dat$method) == "TwilightFree") {
    # Most TwilightFree times are close to noon, but one TwilightFree date_time
    # was 00:00:00 on Mar 15, and another is 00:01:00 on Mar 19 for one bird but
    # should be assigned to the previous day (Mar 14 and 18 respectively), so
    # fix that here.
    #
    # If position date_time is between midnight and midnight+MaxMidnightDiff, then
    # the position should belong to the previous day. (Ie. if difference between
    # posn time and midnight is between 0 and MaxMidnightDiff).
    dat <- dat %>%
      mutate(day = 
        case_when(
          between(as.integer(as_hms(as.POSIXct(date_time)) - hms::hms(0, 0, 0)),
                  0, MaxMidnightDiff)
          ~ date(date_time) - 1,
          .default = date(date_time)
        )
      )
  } else {
    dat$day <- date(dat$tfirst + (dat$tsecond - dat$tfirst) / 2)
  }
  
  dat
}

# Assign the twilight pair corresponding to each position in dat. Dat contain posns
# from one individ and method. TwilightFree doesn't use twilights so these
# positions will not have a match.
# 
# Approach: 
#   - For GeoLight, FlightR, and SGAT, match the position time to the closest 
#     tFirst. GeoLight and SGAT times should match exactly but FlightR seemed to
#     be off by a small amount sometimes.
#   - For ProbGLS and Seatrack, find the twl entry whose tfirst and tsecond bookends
#     the position time.
join.twl <- function(dat, twl) {
  
  # All positions times are the same for each iteration so only need message
  # once for each ind.
  if (unique(dat$iteration) == 1)
    message("\tMatching twilights for ", 
            unique(dat$colony), " ", 
            unique(dat$method), " ",
            unique(dat$individ_id), 
            " with ", nrow(dat), " positions"
            )
  
  twl <- filter(twl, individ_id == unique(dat$individ_id))
  meth <- unique(dat$method)
  if (meth %in% c("GeoLight", "SGAT", "FlightR")) {
    ans <- dat %>%
      fuzzy_left_join(
        twl,
        by = c("date_time" = "tfirst"),
        match_fun = my.match.fun,
        posn.n = nrow(dat),
        twl.n = nrow(twl)
      )
  } else if (meth %in% c("ProbGLS", "ProbGLS_NoSST", "Seatrack")){
    ans <- dat %>%
      fuzzy_left_join(
        twl,
        by = c("date_time" = "tfirst", "date_time" = "tsecond"),
        match_fun = list(`>=`, `<=`)
      )
  } else if (meth == "TwilightFree") {
    ans <- dat %>% 
      mutate(tfirst = NA,
             tsecond = NA,
             twl_type = NA)
  } else {
    stop("Join.twl: unknown method '", meth, "'")
  }
  
  # Check for non-matches - these will not be able to be used in distance comparisons
  # between methods later.
  if (meth != "TwilightFree" && any(is.na(ans$tfirst))) {
    message("\t", sum(is.na(ans$tfirst)), " positions failed to match a twilight time: ")
    print(filter(ans, is.na(tfirst)))
  }

  # Get rid of individ_id.x and individ_id.y if they were created by the 
  # joins above.
  if ("individ_id.x" %in% names(ans)) {
    ans <- ans %>% 
      rename(individ_id = individ_id.x) %>% 
      select(-individ_id.y)
  }
  ans
}

# This is the match_function for fuzzy_left_join used to match posns to twilghts.
#
# For each combination of posn date_time and twl$tfirst time, decide if the two
# times are the closest matching. Works by finding the smallest difference 
# between the two times.
# 
# The length of x and y is nrow(posns) * nrow(twl) - ie its a cross-product.
# x contains the position date_times repeated nrow(twl) times
# y contains the twl tfirst's repeated nrow(posns) times.
# 
# Thus:
#                x      y
#            1: posn_1 twl_1
#            2: posn_2 twl_1
#            3: posn_3 twl_1
#        ...
#     posn.n+1: posn_1 twl_2
#     posn.n+2: posn_2 twl_2
#     posn.n+3: posn_3 twl_2
#        ...
#
# This ordering is not convenient for what we need to do because we need to 
# extract all the posn_1 rows as a group and find the best twilight, then all 
# the posn_2's etc. The structure of the factor() in the map() below 
# accomplishes this.
# 
# Returns a logical vector of length nrow(posns) * nrow(twl) with TRUE for 
# to indicate best matching times.
my.match.fun <- function(x, y, posn.n, twl.n){
  diffs <- abs(as.POSIXct(x, tz = "GMT") - as.POSIXct(y, tz = "GMT"))
  
  # Beacuse of the ordering of values in x and y, we need to pluck off the
  # first element of each vector returned by map, then append the second
  # elements, then thirds, etc. The as.vector(t(simplify2array())) accomplishes
  # this.
  res <- split(diffs, factor(rep(1:posn.n, twl.n))) %>% 
    map(mark.match) %>% 
    simplify2array() %>% 
    t() %>% 
    as.vector
  res
}

# Called once for each position. Diffs is the difference in time between the
# given position's date_time and each twilight's tfirst. (n = twl.n).
#
# Find smallest value in diffs and set corresponding location in a logical
# result vector to true if smallest diff is less than the maximum allowable 
# difference (MaxDiffTime). This maximum prevents matches to some twilight 
# potentially days away from the position's date_time which happens when the twilight
# that matches the given position was not in the twilights data (ie some twilights
# are missing).
# 
# Returns a logical vector with one value potentially set to true. 
mark.match <- function(diffs) {
  res <- vector("logical", length(diffs))
  ind <- which.min(diffs)
  mindiff <- diffs[ind]
  if (mindiff <= MaxDiffTime) 
    res[ind] <- TRUE
  res
}


# Compare the positions of two GLS analyses by either method (type == "by.method") 
# or iteration (type == "by.iterations").
# 
# Comparisons are made both on an individual point basis (by calling ind.point.metrics())
# and for complete tracks (by calling whole.track.metrics) for a single individual.
#
# components - contains either the names of two methods or the numbers of two
#   iterations.
# pos - initially contains all positions and is then filtered
# equi - use only equinox points (TRUE) or exclude (FALSE)
# meth - only provided when by.iteration is true to indicate which method 
#   this comparison is for 
#    
# When type == "by.method" only iteration 1 is used and:
# For all cases except when one of the methods is "TwilightFree":
# positions are matched across methods by "individ_id", "iteration", 
# "tfirst", and "tsecond" so that each position of method 1 matches at most
# one positions of method 2.
# 
# For TwilightFree: positions are matched by "individ_id", "iteration",
# and "day" such that each TwilightFree position will match up to 2 positions from
# the other method and therefore result in two distance calculations. 
do.comparison <- function(components,
                          type = c("by.method", "by.iteration"),
                          pos,
                          equi,
                          meth = NULL,
                          ...
) {
  
  type <- match.arg(type)
  if (type == "by.method"){
    message("Comparing ", components[1], " with ", components[2], appendLF = FALSE)
  
    dat1 <- filter(pos, method == components[1], iteration == 1, equinox == equi)
    dat2 <- filter(pos, method == components[2], iteration == 1, equinox == equi)
    
    # Select join cols
    if (components[1] == "TwilightFree" || components[2] ==  "TwilightFree") {
      # Match positions by date. This will match a TwilightFree position to
      # both positions on that date from the other method if they both exist.
      by.vars <- c("colony", "individ_id", "iteration", "day")
    } else {
      # Match positions by the twilight that was associated with each.
      by.vars <- c("colony", "individ_id", "iteration", "day", "tfirst", "tsecond")
    }
  } else if (type == "by.iteration") {
    message("Comparing iteration ", components[1], " with ", components[2], 
            appendLF = FALSE)
    
    dat1 <- filter(pos, iteration == components[1], equinox == equi)
    dat2 <- filter(pos, iteration == components[2], equinox == equi)
    
    # Select join cols
    by.vars <- c("method", "colony", "individ_id", "day", "tfirst", "tsecond")
    
  } else
    stop("do.comparison: unkown comparison type: ", type)
  
  # Join corresponding rows across methods/iterations and remove individ_id
  # factor levels that aren't one of these two methods.
  joined_dat <- inner_join(dat1, dat2, by = by.vars) %>% 
    droplevels() 

  message(", n = ", nrow(joined_dat), " positions\n\tDoing individual point metrics...")
  
  #### Individual point metrics
  ind.res <- joined_dat %>%
    split(.$individ_id) %>%
    map(
      ind.point.metrics,
      type = type,
      equi = equi,
      components = components,
      meth = meth,
      ...
    )
  
  # Extract metrics
  ind.metrics <- map_dfr(ind.res, "res")
  
  # Show plots
  print(wrap_plots(map(ind.res, "plot")) +
          plot_annotation(
            title = paste0(
              "Great Circle Distance (km) ",
              ifelse(type == "by.method", "Method", "Iteration"),
              " Comparison",
              ifelse(equi, " (during equinox)", " (excluding equinox)"),
              ifelse(!is.null(meth), paste0(" for ", meth), "")
            ),
            subtitle = paste(components, collapse = " vs ")
          ))
  
  #### Whole track metrics
  message("\tDoing whole track metrics...")
  # Use only positions that were in common between dat1 and dat2 for these
  dat1 <- filter(dat1, id %in% joined_dat$id.x)
  dat2 <- filter(dat2, id %in% joined_dat$id.y)
  
  world <- ne_countries(scale = "medium", returnclass = "sf")
  
  whole.res <- unique(dat1$individ_id) %>%
    map(
      whole.track.metrics,
      dat1 = dat1,
      dat2 = dat2,
      type = type,
      equi = equi,
      components = components,
      meth = meth,
      basemap = world,
      ...
    )
  
  # Extract metrics
  whole.metrics = map_dfr(whole.res, "res")
  
  # Show plots
  print(
    wrap_plots(
      map(whole.res, "plot"),
      guides = "collect",
      heights = 1,
      widths = 1
    ) +
      plot_annotation(
        title = paste0(
          ifelse(type == "by.method", "Method", "Iteration"),
          " Comparison",
          ifelse(equi, " (during equinox)", " (excluding equinox)"),
          ifelse(!is.null(meth), paste0(" for ", meth), "")
        ),
        subtitle = paste(components, collapse = " vs ")
      )
  )
  
  rbind(ind.metrics, whole.metrics)
}

# Do comparison between all iterations for a single method (meth)
# pos - initially contains all positions and is then filtered
do.iter.method <- function(meth, pos, ...) {
  message("Comparing iterations for ", meth)
  pos.meth <- filter(pos, method == meth)
  res <- combn(
    unique(pos.meth$iteration),
    2,
    simplify = F,
    FUN = do.comparison,
    type = "by.iteration",
    pos = pos.meth,
    meth = meth,
    ...
  ) 
  res
}

# Get individual point metrics for two datasets representing either
# two methods (when type = "by.method") or iterations (when type = "by.iteration")
# for a single bird. Each row of dat contains both locations corresponding to a
# single twilight (or day for TwilightFree).
# 
# Positions are given by c(long.x, lat.x) and c(long.y, lat.y) for each row of dat. 
# 
# meth - only provided when by.iteration is true to indicate which method 
#   this comparison is for 
# equi - use only equinox points (TRUE) or exclude (FALSE)
# components - vector of length 2 giving the names of the two methods or iterations
#   being compared.
ind.point.metrics <- function(dat,
                              equi,
                              type,
                              components,
                              meth,
                              verbose = FALSE) {
  
  
  # Make sure just one bird is represented in dat
  if (length(unique(dat$individ_id)) > 1)
    stop("ind.point.metrics: more than one individual's data provided: ",
         paste(unique(dat$individ_id), collapse = ", "))
  
  if (verbose)
    message("\t\t", unique(dat$individ), " n = (", nrow(dat), ") postions")
  
  # Get direct great circle distances
  direct.dists <- dat %>% 
    split(1:nrow(.)) %>% 
    map_dbl(~distGeo(p1 = c(.$long.x, .$lat.x), p2 = c(.$long.y, .$lat.y)))/1000
  
  # Plot of distances vs time.
  dat$gcd <- direct.dists
  p <- ggplot(dat, aes(x = day, y = gcd)) +
    geom_line() +
    xlab("") + 
    ylab(paste0(unique(dat$individ_id)))
  p
  
  
  # Get latitudinal great circle distances
  lat.dists <- dat %>% 
    split(1:nrow(.)) %>% 
    map_dbl(~distGeo(p1 = c(.$long.x, .$lat.x), p2 = c(.$long.x, .$lat.y)))/1000
  
  base.res <- data.frame(
    comp.type = type,
    colony = unique(dat$colony),
    individ_id = unique(dat$individ),
    equinox = equi,
    component1 = components[1],
    component2 = components[2],
    method = ifelse(is.null(meth), NA, meth)
  ) 
  
  # create final result
  res <- 
    cbind(base.res,
    tribble(~metric.class, ~metric.name, ~metric.value, ~metric.n1, ~metric.n2,
            
    "ind", "mean.OWD", mean(direct.dists), length(direct.dists), length(direct.dists),
    "ind", "med.OWD", median(direct.dists), length(direct.dists), length(direct.dists),
    "ind", "sd.OWD", sd(direct.dists), length(direct.dists), length(direct.dists),
    "ind", "mean.lat.dist", mean(lat.dists), length(lat.dists), length(lat.dists),
    "ind", "med.lat.dist", median(lat.dists), length(lat.dists), length(lat.dists),
    "ind", "sd.lat.dist", sd(lat.dists), length(lat.dists), length(lat.dists)
    )
  )
  
  list(res = res, plot = p)
}


# Get whole track metrics for two sets of points (dat1 and dat2) representing either
# two methods (when type = "by.method") or iterations (when type = "by.iteration")
# for a single bird indicated by individ.
#
# Metrics include:
#   * kernel overlap
#   * earth movers distance
#   
# initially dat1 and dat2 contain data for all individuals and are filtered for
# bird given by "individ".
# 
# meth - only provided when by.iteration is true to indicate which method 
# this comparison is for
# equi - use only equinox points (TRUE) or exclude (FALSE).
whole.track.metrics <- function(individ,
                              dat1,
                              dat2,
                              type,
                              equi, 
                              components,
                              meth,
                              basemap,
                              lngcol = "long",
                              latcol = "lat",
                              verbose = FALSE
                              ) {

  dat1 <- filter(dat1, individ_id == individ)
  dat2 <- filter(dat2, individ_id == individ)
  dat <- rbind(dat1, dat2)

  # Make sure just one bird
  if (length(unique(dat$individ_id)) > 1)
    stop("whole.track.metrics: more than one individual's data provided: ",
         paste(unique(dat$individ_id), collapse = ", "))
  
  if (verbose)
    message("\t\t", individ, " n = (", nrow(dat1), ", ", nrow(dat2), ") positions")

  
  #### Create a plot of points to be compared ####
  #### 
  #### Create factor for iteration in case it's needed for map.
  map.dat <- dat %>%
    mutate(iteration = as.factor(iteration)) %>%
    st_as_sf(coords = c("long", "lat"),
             crs = 4326,
             remove = FALSE)
  
  
  p <- ggplot(basemap) +
    geom_sf() +
    ifelse(
      type == "by.method",
      geom_sf(
        data = map.dat,
        mapping = aes(col = method),
        alpha = 0.5
      ),
      geom_sf(
        data = map.dat,
        mapping = aes(col = iteration),
        alpha = 0.5
      )
    ) +
    coord_sf(xlim = c(min(map.dat$long), max(map.dat$long)), ylim = c(min(map.dat$lat), max(map.dat$lat))) +
    xlab(individ) +
    theme_bw()
  
  #### Get kernel overlap metric(s) ####
  #### 
  # KernelUD doesn't like factor columns for the animal ID
  idcol <- str_replace(type, fixed("by."), "")
  dat[, idcol] <- as.character(dat[, idcol])
  
  # Create a projection string assuming a lambert conic is good.
  # Longitude of center is mean of dat longitudes,
  # Latitudes of two standard parallels are 1/6 and 5/6 of
  # the latitudinal range of data.
  # See https://gis.stackexchange.com/questions/257153/lambert-conformal-conic-one-standard-parallel-choosing-latitude-of-origin-s
  lats <- dat[, latcol]
  span <- (range(lats) - min(lats))[2]
  lat1 <- min(lats) + (span/6)
  lat2 <- min(lats) + ((5/6) * span)
  
  prjString <- paste0("+proj=lcc +lon_0=", mean(dat[, lngcol]),
                      " +lat_1=", lat1, " +lat_2=", lat2, " +ellps=GRS80")
  
  shp <- sf::st_as_sf(dat, coords = c(lngcol, latcol), crs = sf::st_crs(4326)) %>%
    sf::st_transform(sf::st_crs(prjString)) %>%
    dplyr::select(all_of(idcol), geometry)
  
  # Normally I would just pipe the former to as_Spatial() but it has been
  # causing C_stack_limit errors which usually occur due to infinite recursion so...
  #
  # Note: kernelUD only wants 1 single animal ID column
  shp <-
    sp::SpatialPointsDataFrame(
      sf::st_coordinates(shp),
      dplyr::select(shp, all_of(idcol)) %>% sf::st_drop_geometry(),
      proj4string = sp::CRS(prjString)
    )
  
  # Get kernel overlap. "overlap" will be a 2 x 2 symmetric matrix of overlap
  # indices, where the diagonal is the overlap of each datset with itself.
  overlap <- kerneloverlap(shp, method = "BA", grid = nKernGrid)
  
  #### Get Earth movers distance ####
  ####
  shp1 <- SpatialPoints(dat1[,c(lngcol, latcol)]) 
  proj4string(shp1) <- CRS("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs") 
  shp2 <- SpatialPoints(dat2[,c(lngcol, latcol)]) 
  proj4string(shp2) <- CRS("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs") 
  emd.dist <- emd(shp1, shp2, gc = TRUE)

  # create versions with fall positions prior to equinox removed to handle
  # concern about points near colony in both fall and spring when doing emd.
  if (equi == FALSE) {
    dat1.fall.filt <- filter(dat1, date_time >= as.POSIXct(paste0(min(year(date_time)), "-09-21")))
    dat2.fall.filt <- filter(dat2, date_time >= as.POSIXct(paste0(min(year(date_time)), "-09-21")))
  
    # Now do emd with fall positions removed prior to equinox
    shp1.fall.filt <- SpatialPoints(dat1.fall.filt[,c(lngcol, latcol)]) 
    proj4string(shp1) <- CRS("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs") 
    shp2.fall.filt <- SpatialPoints(dat2.fall.filt[,c(lngcol, latcol)]) 
    proj4string(shp2) <- CRS("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs") 
    emd.dist.fall.filt <- emd(shp1.fall.filt, shp2.fall.filt, gc = TRUE)
  }
  
  # Create common result dataframe elements
  base.res <- data.frame(
    comp.type = type,
    colony = unique(dat$colony),
    individ_id = unique(dat$individ),
    equinox = equi,
    component1 = components[1],
    component2 = components[2],
    method = ifelse(is.null(meth), NA, meth)
  )

  # create final result. Note the as.numeric() is because emd() returns an
  # object of class "dist".
  res <- 
    cbind(base.res,
      tribble(~metric.class, ~metric.name, ~metric.value, ~metric.n1, ~metric.n2,
        "whole", "BA", overlap[1, 2], nrow(dat1), nrow(dat2),
        "whole", "emd", as.numeric(emd.dist), nrow(dat1), nrow(dat2),
      )
    )
  
  # Add in emd with fall positions before equinox (ie. near colony) removed
  # but only if were doing the regular non-equinox position chunk.
  if (equi == FALSE) {
    res <- res %>%
      bind_rows(cbind(
        base.res,
        tribble(
          ~ metric.class, ~ metric.name, ~ metric.value, ~ metric.n1, ~ metric.n2,
          "whole",
          "emd.fall.filt",
          as.numeric(emd.dist.fall.filt),
          nrow(dat1.fall.filt),
          nrow(dat2.fall.filt)
        )
      ))
  }  
  
  list(res = res, plot = p)
}



# Create a plot of comparison  metrics.
# 
# Params:
#   dat - data to plot
#   metrics - (possibly named) vector of n metrics to plot. Values must match values
#     in dat$metrics, If length(metrics) > 1 then names are used in 
#     legend and values are used to set the color aesthetic, otherwise names
#     are not needed.
#   type - either "by.method" or "by.iteration"
#   equi - should plot contain only equinox data (TRUE) or exclude it (FALSE)
#   xlab - x-axis label
#   ylab - y-axis label
#   legend.lab - label for legend if needed
#   title - plot title. Will have text automatically appended to indicate status
#    of "equi".
comparison.plot <- function(dat,
                          metrics,
                          type = c("by.method", "by.iteration"),
                          equi,
                          xlab,
                          ylab,
                          legend.lab,
                          title,
                          color = NULL) {
  type <- match.arg(type)
  dat <- dat %>%
    filter(comp.type == type,
           metric.name %in% metrics,
           equinox == equi)
  
  p <- ggplot(dat, mapping = aes(
    x = if (type == "by.method") 
      paste(component1, component2, sep = "_")
    else
        method,
    y = metric.value,
    # color by metric if more than one plotted
    color = if(length(metrics) > 1) 
      factor(metric.name, levels = metrics, labels = names(metrics))
    else if (!is.null(color))
      !!color
    else
      NULL
  )) +
    geom_boxplot() +
    theme(axis.text.x = element_text(
      angle = 45,
      vjust = 1,
      hjust = 1
    )) +
    xlab(xlab) +
    ylab(ylab) +
    labs(color = legend.lab) +
    ggtitle(paste0(title, ifelse(
      equi, " (during equinox)", " (excluding equinox)"
    )))
  p
}



# Filter light for one ind and run preProcesslight. Useful to figure out
# departure and arrival dates at burrow and thus useful dates for GLS analysis.
# Also useful for debugging when twilights are missing for some days.
#
# ind - Character string individual ID lt - The light record for all birds
# threshold - Light level threshold for transition at twilight 
do_pre <- function(ind, lt, threshold, ...) {
  raw <- filter (lt, individ_id == ind)
  message("Doing ", ind, ", ", max(year(lt$Date)))
  try(preprocessLight(raw,
                      threshold = threshold,
                      ...
                      ))
}