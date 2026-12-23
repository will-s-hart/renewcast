arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 1L || !dir.exists(arguments[[1L]])) {
  stop("Supply one existing output directory.")
}
output_directory <- arguments[[1L]]

if (utils::packageVersion("EpiEstim") != "2.2-5") {
  stop("Install EpiEstim 2.2-5 to regenerate these references.")
}

window_starts <- list(Flu1918 = 2:86, Measles1861 = 17:42)
for (dataset_name in names(window_starts)) {
  datasets <- new.env()
  utils::data(list = dataset_name, package = "EpiEstim", envir = datasets)
  dataset <- datasets[[dataset_name]]
  start_day <- window_starts[[dataset_name]]

  fit <- EpiEstim::estimate_R(
    incid = dataset$incidence,
    method = "non_parametric_si",
    config = EpiEstim::make_config(list(
      si_distr = dataset$si_distr,
      t_start = start_day,
      t_end = start_day + 6L,
      mean_prior = 5,
      std_prior = 5
    ))
  )
  estimates <- fit$R
  reference <- data.frame(
    dataset = dataset_name,
    start_day = estimates$t_start,
    end_day = estimates$t_end,
    reproduction_number_mean = sprintf("%.8f", estimates[["Mean(R)"]]),
    reproduction_number_sd = sprintf("%.8f", estimates[["Std(R)"]]),
    reproduction_number_percentile_2_5 =
      sprintf("%.8f", estimates[["Quantile.0.025(R)"]]),
    reproduction_number_percentile_97_5 =
      sprintf("%.8f", estimates[["Quantile.0.975(R)"]])
  )
  utils::write.table(
    reference, file = file.path(output_directory, paste0(dataset_name, ".csv")),
    sep = ",", row.names = FALSE, quote = FALSE, eol = "\n"
  )
}
