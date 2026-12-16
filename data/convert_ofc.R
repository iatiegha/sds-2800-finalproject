
library(R.matlab)

# Construct event-aligned spike count rasters
make_raster <- function(spike_times, event_times, start_ms = -500L, end_ms = 2500L) {
  
  # Identify valid events nd initialize a trial-by-time matrix
  valid <- which(is.finite(event_times))
  bins <- seq.int(start_ms, end_ms - 1L)
  raster <- matrix(0L, length(valid), length(bins),
                   dimnames = list(valid, bins))
  # Align spike times to each event and convert seconds to milliseconds
  for (j in seq_along(valid)) {
    relative_ms <- (spike_times - event_times[valid[j]]) * 1000
    
    # Retain spikes within the specified time window
    keep <- relative_ms >= start_ms & relative_ms < end_ms
    
    # Assign spikes to 1 ms bins and calculate spike counts
    index <- floor(relative_ms[keep] - start_ms) + 1L
    raster[j, ] <- tabulate(index, nbins = length(bins))
  }
  raster
}


# Convert Original MATLAB Data Into R Raster Files
convert_ofc <- function(archive = 'data.tar', output = 'ofc_raster_r',
                        ticks_per_second = 10000) {
  
  # Extract original data into a temporary directory
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  extracted <- tempfile('ofc_')
  dir.create(extracted)
  on.exit(unlink(extracted, recursive = TRUE), add = TRUE)
  untar(archive, exdir = extracted)
  
  # Identify trial event files across recording sessions
  event_files <- list.files(extracted, '^TrialEvents2[.]mat$',
                            recursive = TRUE, full.names = TRUE)
  stopifnot(length(event_files) > 0)
  
  # Define alignment events and trial-level behavioral variables
  anchors <- c(odor = 'OdorValveOn', choice = 'WaterPokeIn',
               reward = 'WaterValveOn')
  fields <- c('TrialStart', 'OdorCategory', 'OdorValveID', 'OdorValveOn',
              'OdorPokeIn', 'OdorPokeOut', 'WaterPokeIn', 'WaterPokeID',
              'WaterValveOn', 'WaterValveID', 'Correct', 'Error', 'choice',
              'outcome', 'abort', 'miss', 'block', 'ValidOdorPoke')
  
  # Extract rat, session, and trial information
  for (event_file in event_files) {
    folder <- dirname(event_file)
    session <- basename(folder)
    rat <- basename(dirname(folder))
    events <- readMat(event_file, fixNames = FALSE)
    start <- as.numeric(events$TrialStart)
    n <- length(start)
    
    # Replace missing or incompatible trial fields with NA values
    get_field <- function(k) {
      x <- events[[k]]
      if (length(x) == n) as.numeric(x) else rep(NA_real_, n)
    }
    
    # Construct a trial-level data frame containing behavioral information
    protocol <- if (is.null(events$protocol)) '' else paste(unlist(events$protocol),
                                                            collapse = '')
    trials <- data.frame(trial = seq_len(n), rat = rat, session = session,
                         protocol = protocol)
    for (k in fields) trials[[k]] <- get_field(k)
    
    # Calculate absolute event times and identify reward delivery
    for (a in names(anchors)) trials[[paste0(a, '_time_s')]] <- start + get_field(anchors[[a]])
    trials$reward_delivered <- ifelse(is.finite(trials$WaterValveID),
                                      as.integer(trials$WaterValveID > 0), NA_integer_)
    
    # Save trial information by rat and recording session
    dest <- file.path(output, rat, session)
    dir.create(dest, recursive = TRUE, showWarnings = FALSE)
    write.csv(trials, file.path(dest, 'trials.csv'), row.names = FALSE)
    
    # Extract neuronal spike times and convert ticks to seconds
    for (unit_file in list.files(folder, '^Sc.*[.]mat$', full.names = TRUE)) {
      unit <- tools::file_path_sans_ext(basename(unit_file))
      ts <- as.numeric(readMat(unit_file, fixNames = FALSE)$TS) / ticks_per_second
      ts <- sort(ts[is.finite(ts)])
      
      # Generate separate rasters aligned to odor, choice, and reward events
      for (a in names(anchors)) {
        event_times <- trials[[paste0(a, '_time_s')]]
        raster_data <- make_raster(ts, event_times)
        valid <- which(is.finite(event_times))
        
        # Store behavioral labels and neuronal recording metadata
        raster_labels <- as.list(trials[valid, c('OdorCategory', 'OdorValveID',
                                                 'WaterPokeID', 'Correct', 'Error',
                                                 'choice', 'outcome', 'reward_delivered',
                                                 'protocol', 'trial'), drop = FALSE])
        raster_site_info <- list(rat = rat, session = session, unit = unit,
                                 alignment = a, start_ms = -500L, bin_width_ms = 1L)
        
        # Save raster data, labels, and site information in R format
        save(raster_data, raster_labels, raster_site_info,
             file = file.path(dest, paste0(unit, '_', a, '.rda')))
      }
    }
    message(rat, '/', session, ' complete')
  }
  invisible(output)
}


```