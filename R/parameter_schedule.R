bda_agent_schedule_columns <- c("BDPCalibrator", "OutbreakPattern", "Mean", "StDev",
  "MinInterval", "MaxInterval", "MinROS", "MaxROS", "IntensityClass2_BDP", "IntensityClass3_BDP")

bda_parameter_schedule <- function(agents = NULL, species = NULL) {
  if (is.null(agents) && is.null(species))
    stop("Supply an agent or species parameter schedule.", call. = FALSE)
  aliases <- c(Sd = "StDev", IntensityClass2 = "IntensityClass2_BDP",
               IntensityClass3 = "IntensityClass3_BDP")
  if (!is.null(agents))
    agents <- bda_schedule_table(agents, c("year", "agent"), bda_agent_schedule_columns, aliases)
  if (!is.null(species))
    species <- bda_schedule_table(species, c("year", "agent", "species"), bda_host_columns)
  structure(list(agents = agents, species = species), class = "landisR_bda_parameter_schedule")
}

bda_schedule_table <- function(table, key, allowed, aliases = NULL) {
  label <- if ("species" %in% key) "Species schedule" else "Agent schedule"
  bda_build_table(table, key, label)
  alias_columns <- intersect(names(table), names(aliases))
  names(table)[match(alias_columns, names(table))] <- unname(aliases[alias_columns])
  if (anyDuplicated(names(table)))
    stop(label, " contains both an alias and the corresponding parameter name.", call. = FALSE)
  values <- setdiff(names(table), key)
  unknown <- setdiff(values, allowed)
  if (length(unknown))
    stop(label, " has unsupported columns: ", paste(unknown, collapse = ", "), call. = FALSE)
  if (!nrow(table) || !length(values))
    stop(label, " must provide at least one parameter update.", call. = FALSE)
  if (!is.numeric(table$year))
    stop("Schedule year must be numeric.", call. = FALSE)
  table$year <- bda_number(table$year, "year", lower = 0, integer = TRUE)
  for (field in setdiff(key, "year")) {
    names_key <- table[[field]]
    if (!is.character(names_key) && !is.factor(names_key))
      stop(field, " must contain names.", call. = FALSE)
    names_key <- as.character(names_key)
    if (anyNA(names_key) || any(!nzchar(trimws(names_key))))
      stop(field, " must contain nonempty names.", call. = FALSE)
    table[[field]] <- names_key
  }
  if (anyDuplicated(table[key]))
    stop(label, " must have unique combinations of ", paste(key, collapse = ", "), call. = FALSE)

  for (field in values) {
    column <- table[[field]]
    if (!is.atomic(column) || !is.null(dim(column)))
      stop(field, " must contain scalar values.", call. = FALSE)
    provided <- !is.na(column)
    if (field == "OutbreakPattern") {
      if (any(!column[provided] %in% c("CyclicUniform", "CyclicNormal")))
        stop("OutbreakPattern must be CyclicUniform or CyclicNormal.", call. = FALSE)
      table[[field]] <- as.character(column)
      next
    }
    if ((!is.numeric(column) && !(is.logical(column) && !any(provided))) ||
        (is.numeric(column) && any(is.nan(column))))
      stop(field, " must contain numeric values or NA.", call. = FALSE)
    age <- endsWith(field, "_age")
    coefficient <- endsWith(field, "_srd") || endsWith(field, "_vuln")
    ros <- field %in% c("MinROS", "MaxROS")
    lower <- if (field == "Mean") -.Machine$integer.max else 0
    upper <- if (age) 999 else if (coefficient) 1 else if (ros) 3 else if (field == "Mean")
      .Machine$integer.max else Inf
    column[provided] <- bda_number(column[provided], field, lower, upper,
                                    integer = age || ros || field == "BDPCalibrator")
    table[[field]] <- as.numeric(column)
  }
  if (any(rowSums(!is.na(table[values])) == 0L))
    stop(label, " requires at least one change per row.", call. = FALSE)
  table
}

bda_attach_parameter_schedule <- function(parameters, schedule) {
  if (!inherits(schedule, "landisR_bda_parameter_schedule"))
    stop("Use bda_parameter_schedule() to create parameter_schedule.", call. = FALSE)
  unknown <- setdiff(c(schedule$agents$agent, schedule$species$agent), names(parameters))
  if (length(unknown))
    stop("Unknown Base BDA agent in parameter schedule: ", paste(unknown, collapse = ", "),
         call. = FALSE)
  lapply(parameters, function(agent) {
    agent_rows <- schedule$agents[which(schedule$agents$agent == agent$agent), , drop = FALSE]
    host_rows <- schedule$species[which(schedule$species$agent == agent$agent), , drop = FALSE]
    unknown <- setdiff(host_rows$species, rownames(agent$species))
    if (length(unknown))
      stop("Unknown scheduled host for ", agent$agent, ": ", paste(unknown, collapse = ", "),
           ". Define the species in the initial host table.", call. = FALSE)
    years <- sort(unique(c(agent_rows$year, host_rows$year)))
    if (!length(years)) return(agent)

    current <- agent
    normal <- !is.na(agent$normal_mean)
    # Keep the last settings of both distributions when switching patterns.
    calendar <- list(OutbreakPattern = if (normal) "CyclicNormal" else "CyclicUniform",
      Mean = agent$normal_mean, StDev = if (normal) agent$normal_sd else NA_real_,
      MinInterval = if (normal) NA_real_ else agent$interval[1L],
      MaxInterval = if (normal) NA_real_ else agent$interval[2L])
    host_fields <- bda_host_columns[c(seq.int(1L, 12L, 2L), seq.int(2L, 12L, 2L))]
    agent_index <- match(years, agent_rows$year)
    host_index <- if (!is.null(host_rows)) split(seq_len(nrow(host_rows)), host_rows$year)
    settings <- vector("list", length(years))
    for (i in seq_along(years)) {
      if (!is.na(agent_index[i])) {
        row <- as.list(agent_rows[agent_index[i], , drop = FALSE])
        row <- row[!vapply(row, is.na, logical(1L))]
        calendar_fields <- intersect(names(row), names(calendar))
        calendar[calendar_fields] <- row[calendar_fields]
        current <- bda_update_agent_parameters(current, row, calendar)
      }
      hosts <- host_rows[host_index[[as.character(years[i])]], , drop = FALSE]
      for (field in intersect(host_fields, names(hosts))) {
        provided <- !is.na(hosts[[field]])
        rows <- match(hosts$species[provided], rownames(current$species))
        current$species[rows, match(field, host_fields)] <- hosts[[field]][provided]
      }
      settings[[i]] <- current
    }
    attr(agent, "parameter_timeline") <- list(years = years, settings = settings)
    agent
  })
}

bda_update_agent_parameters <- function(agent, row, calendar) {
  invalid <- function(message)
    stop("Base BDA schedule for ", agent$agent, " at year ", row$year, ": ", message,
         call. = FALSE)
  if (calendar$OutbreakPattern == "CyclicNormal") {
    if (anyNA(c(calendar$Mean, calendar$StDev)))
      invalid("CyclicNormal requires Mean and StDev (Sd).")
    agent$normal_mean <- calendar$Mean
    agent$normal_sd <- calendar$StDev
    agent$interval <- c(0, 0)
  } else {
    interval <- round(c(calendar$MinInterval, calendar$MaxInterval))
    if (anyNA(interval))
      invalid("CyclicUniform requires MinInterval and MaxInterval.")
    if (interval[1L] > interval[2L] || any(interval > .Machine$integer.max))
      invalid("Invalid CyclicUniform bounds.")
    agent$interval <- interval
    agent$normal_mean <- NA_real_
    agent$normal_sd <- 0
  }
  scalars <- c(BDPCalibrator = "calibrator", MinROS = "min_ros", MaxROS = "max_ros")
  for (field in intersect(names(scalars), names(row)))
    agent[[scalars[[field]]]] <- as.integer(row[[field]])
  if (agent$min_ros > agent$max_ros) invalid("MinROS exceeds MaxROS.")
  thresholds <- c("IntensityClass2_BDP", "IntensityClass3_BDP")
  for (field in intersect(thresholds, names(row)))
    agent$thresholds[match(field, thresholds)] <- row[[field]]
  agent
}

bda_parameters_at <- function(parameters, year) {
  timeline <- attr(parameters, "parameter_timeline", exact = TRUE)
  if (is.null(timeline)) return(parameters)
  index <- findInterval(year, timeline$years)
  if (index == 0L) parameters else timeline$settings[[index]]
}
