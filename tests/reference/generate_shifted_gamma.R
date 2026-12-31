arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 1L || !dir.exists(arguments[[1L]])) {
  stop("Supply one existing output directory.")
}
output_directory <- arguments[[1L]]

stopifnot(getRversion() == "4.5.2",
          utils::packageVersion("EpiEstim") == "2.2-5",
          utils::packageVersion("primarycensored") == "1.6.0")

# The two-package comparison in docs/specs/continuous-delays.md.
check_delay <- function(first_lag, mean, sd, last_lag) {
  primarycensored_index <- 0:(last_lag - first_lag)
  epiestim_lag <- primarycensored_index + 1L
  unshifted_mean <- mean - first_lag
  mass <- function(upper) primarycensored::dprimarycensored(
    x = primarycensored_index, pdist = pgamma,
    shape = (unshifted_mean / sd)^2, scale = sd^2 / unshifted_mean,
    dprimary = dunif, pwindow = 1, swindow = 1, D = upper
  )
  epi <- EpiEstim::discr_si(k = c(0L, epiestim_lag), mu = unshifted_mean + 1, sigma = sd)
  raw <- mass(Inf)
  kept <- mass(max(primarycensored_index) + 1L)
  stopifnot(length(epi) == length(epiestim_lag) + 1L, epi[1L] == 0,
            length(raw) == length(primarycensored_index),
            length(kept) == length(primarycensored_index))
  epi <- epi[-1L]
  stopifnot(max(abs(raw - epi)) <= 1e-13,
            max(abs(kept - epi / sum(epi))) <= 1e-13)

  data.frame(
    first_lag = first_lag, mean = mean, sd = sd, last_lag = last_lag,
    lag = first_lag + primarycensored_index, epiestim_lag = epiestim_lag,
    primarycensored_index = primarycensored_index,
    epiestim_raw = sprintf("%.17g", epi),
    primarycensored_raw = sprintf("%.17g", raw),
    primarycensored_kept = sprintf("%.17g", kept),
    primarycensored_tail = sprintf("%.17g", 1 - sum(raw))
  )
}

reference <- rbind(
  check_delay(0, 1, 1, 2),
  check_delay(1, 1.5, 1, 4),
  check_delay(1, 2.6, 1.5, 6),
  check_delay(3, 4.6, 1.5, 8)
)
utils::write.table(
  reference, file = file.path(output_directory, "shifted_gamma.csv"),
  sep = ",", row.names = FALSE, quote = FALSE, eol = "\n"
)
