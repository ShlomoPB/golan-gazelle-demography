source("revision_checks/final_temporal_audit/common.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, args %in% names(indices))
variant <- args[1]
nm <- function(x) paste0("pooled_", variant, "_", x)
root <- "definitive_hierarchical_diel_checkpoints_apparent_primary"
d <- swap(single_data("Pooled species"), variant)
stopifnot(nrow(d) == 8256L, sum(d$success) == 3857L, sum(d$trials) == 143976L)
old_comparison <- fread("definitive_hierarchical_diel_ecological_model_comparison.csv")[response_class == "Pooled species"]
old_terms <- fread("definitive_hierarchical_diel_model_summary.csv")[response_class == "Pooled species"]
legacy_fit <- function(id) readRDS(file.path(root, paste0("apparent_primary__ecology_fREML__Pooled_species__", id, ".rds")))

indexed_result <- function(m, d, id, hierarchy, k, source) {
  list(aic = data.table(index = variant, candidate = id, AIC = AIC(m$fit), source),
       diagnostics = cbind(data.table(index = variant, candidate = id, source), fit_diag(m$fit, d, m$warnings)),
       terms = cbind(data.table(index = rep(variant, sum(vapply(m$fit$smooth, function(s)
         s$label %in% single$focal_terms, logical(1))))), single_test(m$fit, d, id, hierarchy, k)))
}

out <- list()
for (id in LETTERS[1:5]) {
  message("Pooled primary: ", variant, " / ", id)
  # A uses neither index; B with jackal replaced has exactly the same inputs.
  cached <- id == "A" || (variant == "archived" && id %in% c("C", "D", "E")) ||
    (variant == "hour_jackal" && id == "B")
  m <- if (cached) list(fit = legacy_fit(id), warnings = character()) else fit_single(d, id, "site_shape", 12L)
  if (variant == "archived" && id == "B") {
    old <- readRDS(file.path(root, "apparent_primary__final_fREML__Pooled_species__B.rds"))
    same_design(m$fit, old)
    stopifnot(abs(AIC(m$fit) - AIC(old)) < .10)
    rm(old)
  }
  out[[id]] <- indexed_result(m, d, id, "site_shape", 12L, if (cached) "Verified archived fit" else "Fresh fit")
  if (variant == "archived") {
    p <- out[[id]]$terms[effect == "wolf", raw_P]
    if (id == "B") stopifnot(abs(p - old_terms[stage == "Final fREML" & term == single$focal_terms["wolf"], P]) < 1e-5)
  }
  rm(m); invisible(gc())
}
a <- rbindlist(lapply(out, `[[`, "aic"))
a[, delta_AIC := AIC - min(AIC)]
selected <- a[delta_AIC <= 2][order(candidate)]$candidate[1]
a[, retained := candidate == selected]
if (variant == "archived") {
  stopifnot(selected == "B", max(abs(a$AIC - old_comparison$AIC[match(a$candidate, old_comparison$model_id)])) < .10)
}
save_csv(a, nm("aic"))
save_csv(rbindlist(lapply(out, `[[`, "diagnostics")), nm("diagnostics"))
terms <- rbindlist(lapply(names(out), function(id) {
  t <- out[[id]]$terms
  t[, `:=`(candidate = rep(id, .N), selected = rep(selected == id, .N))]
  t
}))
save_csv(terms, nm("terms"))

# Apply the original rule: in the selected model and supported in the full E
# model across all seven specifications. Stop early if no term can meet it.
if (variant != "archived") {
  survivor <- intersect(terms[selected == TRUE & !is.na(valid_P) & valid_P < .05, effect],
                        terms[candidate == "E" & !is.na(valid_P) & valid_P < .05, effect])
  checks <- list(cbind(data.table(spec = "primary"), terms[candidate == "E", .(effect, EDF, raw_P, valid_P)]))
  diagnostics <- list()
  s <- list(k8 = list(k = 8L), k16 = list(k = 16L), sun = list(time = "Sun time"),
            camera = list(hierarchy = "camera"), independent = list(history_type_i = "Independent 30-min histories"),
            sun_camera = list(time = "Sun time", hierarchy = "camera"))
  for (name in names(s)) {
    if (!length(survivor)) break
    spec <- s[[name]]
    message("Pooled robustness: ", variant, " / ", name)
    data <- swap(do.call(single_data, c(list(class_i = "Pooled species"),
      spec[intersect(names(spec), c("time", "history_type_i"))])), variant)
    k <- if (is.null(spec$k)) 12L else spec$k
    hierarchy <- if (is.null(spec$hierarchy)) "site_shape" else spec$hierarchy
    m <- fit_single(data, "E", hierarchy, k)
    t <- single_test(m$fit, data, "E", hierarchy, k)
    checks[[name]] <- cbind(data.table(spec = name), t[, .(effect, EDF, raw_P, valid_P)])
    survivor <- intersect(survivor, t[!is.na(valid_P) & valid_P < .05, effect])
    diagnostics[[name]] <- cbind(data.table(index = variant, spec = name), fit_diag(m$fit, data, m$warnings))
    save_csv(rbindlist(checks), nm("robustness_in_progress"))
    rm(m); invisible(gc())
  }
  save_csv(rbindlist(checks), nm("robustness_tests"))
  if (length(diagnostics)) save_csv(rbindlist(diagnostics), nm("robustness_diagnostics"))
  save_csv(data.table(index = variant, selected, term = c("wolf", "jackal", "interaction"),
                      specifications_run = length(checks), robust = c("wolf", "jackal", "interaction") %in% survivor &
                        length(checks) == 7L), nm("robustness_summary"))
}
