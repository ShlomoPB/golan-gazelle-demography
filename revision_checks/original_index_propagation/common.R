source("revision_checks/common.R")
out_dir <- "revision_checks/original_index_propagation"
read_audit <- function(name) read_table(file.path(out_dir, paste0(name, ".csv")))
draws <- read_audit("model_conditional_index_draws")
draw_ids <- sort(unique(draws$draw))
stopifnot(identical(draw_ids, 1:100), all(draws[, .(valid = identical(sort(camera), 1:60)), by = draw]$valid))
archived <- site[, .(draw = 0L, camera = Camera.ID, wolf_score = Null.Wolf.Abundance,
                      jackal_score = null.jackal.abundance, wolf_z, jackal_z)]
ref <- read_audit("archived_scaling")
draws[, `:=`(wolf_score = wolf_n / ref[species == "Wolf", max_mean],
              jackal_score = jackal_n / ref[species == "Jackal", max_mean])]
profile <- function(i) {
  if (i == 0L) return(copy(archived))
  draws[draw == i][order(camera)]
}

workers_from_cli <- function(default) {
  args <- commandArgs(trailingOnly = TRUE)
  n <- if (length(args)) as.integer(args[1]) else default
  stopifnot(length(args) <= 1L, is.finite(n), n >= 1)
  n
}

run_jobs <- function(jobs, fun, initialize, n_workers) {
  if (n_workers == 1L) {
    source(initialize, local = .GlobalEnv)
    return(lapply(jobs, get(fun, envir = .GlobalEnv)))
  }
  cl <- parallel::makePSOCKcluster(min(length(jobs), n_workers))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, function(path) {
    source(path, local = .GlobalEnv)
    NULL
  }, initialize)
  parallel::parLapplyLB(cl, jobs, function(x, name) get(name, envir = .GlobalEnv)(x), name = fun)
}
