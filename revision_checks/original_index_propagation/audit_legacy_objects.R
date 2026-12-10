# Read-only inventory of the legacy binary workspaces accessible to this audit.
root <- normalizePath(file.path("data", "predator_index_archive", "verification_only"),
                      winslash = "/", mustWork = FALSE)
out <- "revision_checks/original_index_propagation"
dirs <- c("", "Wolf Reports and Excels", "R Codes", "Paper 2 - Trophic Thunder/Golan Codes and Dataframes for Github",
          "Golan Wolves GIS")
files <- sort(unique(c(list.files(root, pattern = "[.](RData|rds|rda)$", recursive = TRUE,
                                  all.files = TRUE, ignore.case = TRUE, full.names = TRUE),
                       unlist(lapply(file.path(root, dirs), list.files, pattern = "[.](RData|rds|rda)$",
                                     all.files = TRUE, ignore.case = TRUE, full.names = TRUE)))))
if (!length(files)) stop("No optional legacy workspaces in ", root,
                        ". The original read-only inventory is saved in legacy_object_inventory.csv.")
suppressPackageStartupMessages(library(unmarked))
locate <- function(object, id, depth = 0L) {
  if (inherits(object, "unmarkedFitPCount")) {
    y <- unmarked::getY(unmarked::getData(object))
    return(paste(id, object@mixture, paste(dim(y), collapse = "x"),
                 sum(y, na.rm = TRUE), object@K, paste(deparse(formula(object)), collapse = " "), sep = "; "))
  }
  if (inherits(object, "unmarkedRanef")) return(paste(id, "ranef", paste(dim(object@post), collapse = "x")))
  if (!is.list(object) || is.data.frame(object) || depth >= 3L) return(character())
  unlist(lapply(seq_along(object), function(i) locate(object[[i]],
    paste0(id, "[", if (is.null(names(object))) i else names(object)[i], "]"), depth + 1L)), use.names = FALSE)
}
inspect <- function(f) {
  e <- new.env(parent = emptyenv())
  n <- if (grepl("[.]rds$", f, ignore.case = TRUE)) {e$object <- readRDS(f); "object"} else load(f, envir = e)
  hits <- unlist(lapply(n, function(id) locate(e[[id]], id)))
  data.frame(file = substring(f, nchar(root) + 2L), objects = length(n),
             count_model_or_posterior = paste(hits, collapse = " | "), checksum = unname(tools::md5sum(f)))
}
ans <- do.call(rbind, lapply(files, inspect))
write.csv(ans, file.path(out, "legacy_object_inventory.csv"), row.names = FALSE)
print(ans[, setdiff(names(ans), "checksum")], row.names = FALSE)
