# Preserve sequential agent and site visits, including sites with zero kills.
.bda_pnet_requests <- function(events) {
  empty <- data.frame(visit=integer(),cell_id=integer(),species=character(),age=integer(),above=integer(),requested=integer(),prescription=character())
  rows <- list(empty); last <- 0L
  for(e in events) if(!is.null(e)) {
    q <- e$cohort_requests
    if(!is.data.frame(q)) stop("Missing BDA cohort request journal.")
    if(nrow(q)) {q$visit <- q$visit+last;last <- max(q$visit);rows[[length(rows)+1L]] <- q}
  }
  do.call(rbind,rows)
}
