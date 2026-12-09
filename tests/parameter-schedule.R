library(landisR.bda)

agents <- data.frame(agent = "budworm", BDPCalibrator = 1L, SRDMode = "max",
  OutbreakPattern = "CyclicUniform", MinInterval = 20, MaxInterval = 30,
  TimeSinceLastEpidemic = 0L, TemporalType = "pulse", MinROS = 0L, MaxROS = 2L,
  Dispersal = FALSE, NeighborFlag = FALSE, NeighborRadius = 100L,
  NeighborWeight = 1, IntensityClass2_BDP = 0.25, IntensityClass3_BDP = 0.50)
hosts <- data.frame(agent = "budworm", species = "ABIE.BAL",
  minor_host_age = 10L, minor_host_srd = 0.25,
  secondary_host_age = 25L, secondary_host_srd = 0.50,
  primary_host_age = 50L, primary_host_srd = 1,
  resistant_host_age = 15L, resistant_host_vuln = 0.15,
  tolerant_host_age = 30L, tolerant_host_vuln = 0.40,
  vulnerable_host_age = 55L, vulnerable_host_vuln = 0.65, cfs_conifer = TRUE)
agent_changes <- data.frame(year = c(35L, 15L, 25L), agent = "budworm",
  OutbreakPattern = c("CyclicNormal", "CyclicNormal", "CyclicUniform"),
  Mean = c(NA, 45, NA), Sd = c(NA, 0, NA), BDPCalibrator = c(NA, 2L, NA),
  MinROS = c(NA, 1L, NA), MaxROS = c(NA, 3L, NA),
  IntensityClass2 = c(NA, 0.30, NA), IntensityClass3 = c(NA, 0.60, NA))
host_changes <- replace(hosts, names(hosts)[3:14],
  list(11L, 0.20, 26L, 0.45, 51L, 0.90, 16L, 0.10, 31L, 0.35, 56L, 0.60))
host_changes$cfs_conifer <- NULL
host_changes$year <- 15L
schedule <- bda_parameter_schedule(agent_changes, host_changes)
parameters <- bda_build(10L, agents, hosts, parameter_schedule = schedule)
parameters_at <- landisR.bda:::bda_parameters_at
before <- parameters_at(parameters, 10L)
after <- parameters_at(parameters, 20L)
back_to_uniform <- parameters_at(parameters, 30L)
back_to_normal <- parameters_at(parameters, 40L)
stopifnot(identical(before$interval, c(20, 30)),
  is.na(before$normal_mean), identical(after$normal_mean, 45),
  identical(after$normal_sd, 0), identical(after$calibrator, 2L),
  identical(after$min_ros, 1L), identical(after$max_ros, 3L),
  identical(after$thresholds, c(0.30, 0.60)),
  identical(as.numeric(after$species),
            c(11, 26, 51, 16, 31, 56, 0.20, 0.45, 0.90, 0.10, 0.35, 0.60, 1)),
  identical(back_to_uniform$interval, c(20, 30)),
  identical(back_to_normal, after))

directory <- tempfile()
dir.create(directory)
path <- file.path(directory, "base.txt")
writeLines(c('LandisData "Base BDA"', "Timestep 10", "BDAInputFiles agent.txt"), path)
settings <- vapply(agents[-1L], landisR.bda:::bda_build_text, character(1L))
host <- vapply(hosts[-1L], landisR.bda:::bda_build_text, character(1L))
writeLines(c('LandisData "BDA Agent"', "BDAAgentName budworm",
  paste(names(settings), settings), "BDASpeciesParameters", paste(host, collapse = " ")),
  file.path(directory, "agent.txt"))
stopifnot(identical(parameters, bda_read(path, parameter_schedule = schedule)))
unlink(directory, recursive = TRUE)

expect_error <- function(expr, message) {
  failure <- tryCatch(expr, error = identity)
  stopifnot(inherits(failure, "error"), grepl(message, conditionMessage(failure), fixed = TRUE))
}
expect_error(bda_parameter_schedule(species = transform(host_changes, primary_host_age = 1000)),
             "Invalid numeric value for primary_host_age")
expect_error(bda_parameter_schedule(agents = agent_changes[c(1L, 1L), ]), "unique combinations")
expect_error(bda_build(10L, agents, hosts, parameter_schedule =
  bda_parameter_schedule(species = transform(host_changes, species = "unknown"))),
  "Unknown scheduled host")
expect_error(bda_build(10L, agents, hosts, parameter_schedule =
  bda_parameter_schedule(agents = data.frame(year = 20L, agent = "budworm", MinROS = 3L))),
  "MinROS exceeds MaxROS")
expect_error(bda_build(10L, agents, hosts, parameter_schedule =
  bda_parameter_schedule(agents = data.frame(year = 20L, agent = "budworm",
    OutbreakPattern = "CyclicNormal"))), "CyclicNormal requires Mean and StDev")
