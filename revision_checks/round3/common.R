source("revision_checks/common.R")

r3 <- "revision_checks/round3"
task <- function(name) {
  path <- file.path(r3, name)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}
write_result <- function(x, path, name) fwrite(x, file.path(path, paste0(name, ".csv")))

take <- function(file, keys, target) {
  for (e in parse(file)) if (is.call(e) && identical(e[[1]], quote(`<-`)) &&
      is.symbol(e[[2]]) && as.character(e[[2]]) %in% keys) eval(e, target)
  stopifnot(all(vapply(keys, exists, logical(1), envir = target, inherits = FALSE)))
}
input_hashes <- function(paths) {
  h <- tools::md5sum(unique(paths))
  stopifnot(all(!is.na(h)))
  h
}
finish <- function(path, hashes, suffix = "") {
  stopifnot(identical(hashes, input_hashes(names(hashes))))
  write_result(data.table(file = names(hashes), md5 = unname(hashes)), path, paste0("input_checksums", suffix))
  writeLines(trimws(capture.output(sessionInfo()), which = "right"),
             file.path(path, paste0("session_info", suffix, ".txt")))
}
capture_fit <- function(expr) {
  warnings <- character()
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = identity)
  list(fit = fit, warnings = unique(warnings), seconds = proc.time()[["elapsed"]] - t0)
}
