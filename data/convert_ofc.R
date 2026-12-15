# install.packages('R.matlab')
library(R.matlab)

make_raster <- function(spike_times, event_times, start_ms = -500L, end_ms = 2500L) {
  valid <- which(is.finite(event_times))
  bins <- seq.int(start_ms, end_ms - 1L)
  raster <- matrix(0L, length(valid), length(bins),
                   dimnames = list(valid, bins))
  for (j in seq_along(valid)) {
    relative_ms <- (spike_times - event_times[valid[j]]) * 1000
    keep <- relative_ms >= start_ms & relative_ms < end_ms
    index <- floor(relative_ms[keep] - start_ms) + 1L
    raster[j, ] <- tabulate(index, nbins = length(bins))
  }
  raster
}

convert_ofc <- function(archive = 'data.tar', output = 'ofc_raster_r',
                        ticks_per_second = 10000) {
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  extracted <- tempfile('ofc_')
  dir.create(extracted)
  on.exit(unlink(extracted, recursive = TRUE), add = TRUE)
  untar(archive, exdir = extracted)
  event_files <- list.files(extracted, '^TrialEvents2[.]mat$', recursive = TRUE, full.names = TRUE)
  stopifnot(length(event_files) > 0)
  anchors <- c(odor = 'OdorValveOn', choice = 'WaterPokeIn', reward = 'WaterValveOn')
  fields <- c('TrialStart', 'OdorCategory', 'OdorValveID', 'OdorValveOn', 'OdorPokeIn', 'OdorPokeOut', 'WaterPokeIn', 'WaterPokeID', 'WaterValveOn', 'WaterValveID', 'Correct', 'Error', 'choice', 'outcome', 'abort', 'miss', 'block', 'ValidOdorPoke')
  for (event_file in event_files) {
    folder <- dirname(event_file)
    session <- basename(folder)
    rat <- basename(dirname(folder))
    events <- readMat(event_file, fixNames = FALSE)
    start <- as.numeric(events$TrialStart)
    n <- length(start)
    get_field <- function(k) {
      x <- events[[k]]
      if (length(x) == n) as.numeric(x) else rep(NA_real_, n)
    }
    protocol <- if (is.null(events$protocol)) '' else paste(unlist(events$protocol), collapse = '')
    trials <- data.frame(trial = seq_len(n), rat = rat, session = session, protocol = protocol)
    for (k in fields) trials[[k]] <- get_field(k)
    for (a in names(anchors)) trials[[paste0(a, '_time_s')]] <- start + get_field(anchors[[a]])
    trials$reward_delivered <- ifelse(is.finite(trials$WaterValveID), as.integer(trials$WaterValveID > 0), NA_integer_)
    dest <- file.path(output, rat, session)
    dir.create(dest, recursive = TRUE, showWarnings = FALSE)
    write.csv(trials, file.path(dest, 'trials.csv'), row.names = FALSE)
    for (unit_file in list.files(folder, '^Sc.*[.]mat$', full.names = TRUE)) {
      unit <- tools::file_path_sans_ext(basename(unit_file))
      ts <- as.numeric(readMat(unit_file, fixNames = FALSE)$TS) / ticks_per_second
      ts <- sort(ts[is.finite(ts)])
      for (a in names(anchors)) {
        event_times <- trials[[paste0(a, '_time_s')]]
        raster_data <- make_raster(ts, event_times)
        valid <- which(is.finite(event_times))
        raster_labels <- as.list(trials[valid, c('OdorCategory', 'OdorValveID', 'WaterPokeID', 'Correct', 'Error', 'choice', 'outcome', 'reward_delivered', 'protocol', 'trial'), drop = FALSE])
        raster_site_info <- list(rat = rat, session = session, unit = unit, alignment = a, start_ms = -500L, bin_width_ms = 1L)
        save(raster_data, raster_labels, raster_site_info, file = file.path(dest, paste0(unit, '_', a, '.rda')))
      }
    }
    message(rat, '/', session, ' complete')
  }
  invisible(output)
}
# Run after sourcing this script:
# convert_ofc('data.tar')
