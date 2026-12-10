library(data.table)
rev <- "revision_checks/"
rt <- paste0(rev,"round3/temporal/")
rc <- paste0(rev,"round3/convergence/")
rs <- paste0(rev,"round3/spatial/")
keys <- c("fawn", "female", "male")
classes <- c("Juvenile", "Adult female", "Adult male")
pick <- function(x, name, keys) x[match(keys, x[[name]])]
check <- function(item, observed, manuscript, digits) {
  stopifnot(length(observed) == length(manuscript), !anyNA(observed))
  data.table(item, manuscript = paste(manuscript, collapse = " / "),
             repository = paste(signif(observed, 8), collapse = " / "),
             match = all(round(observed, digits) == manuscript))
}
ev <- fread("Gazella gazella_independent_events_30min_analysis_ready.csv")
noct <- fread("demographic_nocturnality_summary.csv")
post <- fread("publication_primary_spabundance_coefficients.csv")[term == "Null.Wolf.Abundance.z:null.jackal.abundance.z"]
slopes <- function(s) as.numeric(post[species == s, .(estimate,lwr,upr)])
enc <- fread(paste0(rev,"predator_index_uncertainty/spatial_fixed_index_sensitivity.csv"))[index == "archived" & term == "wolf_z:jackal_z"]
rate <- function(k) as.numeric(enc[key == k, .(estimate,lower,upper)])
ct <- fread(paste0(rev,"spatial_posterior_contrasts.csv"))[range == "supported_range" & comparison == "jackal_weakening_ratio_of_ratios"]
rho <- fread(paste0(rc,"archived_parameter_correlations.csv"))[chain == 0 &
  ((parameter1 == "state:(Intercept)" & parameter2 == "detection:(Intercept)") |
   (parameter2 == "state:(Intercept)" & parameter1 == "detection:(Intercept)"))]
rho <- unique(rho[, .(class, r)])
v1 <- fread(paste0(rc,"table_S18_convergence.csv"))[variant == "V1"]
m <- fread(paste0(rs,"table_S19_spatial_dependence.csv"))[source == "Archived nonspatial N-mixture" & weights == "Inverse distance"]
if (!nrow(m)) m <- fread(paste0(rs,"table_S19_spatial_dependence.csv"))[grepl("N-mixture",source) & weights == "Inverse distance"]
ar <- rbindlist(lapply(c("0.4","0.7"), function(x) fread(paste0(rt,"baseline_contrasts_rho",x,".csv"))))
tab <- rbindlist(list(
  check("Independent demographic events (total/J/F/M)", c(nrow(ev),table(ev$gazelle_class)[c("juvenile","female","male")]), c(3925,180,1477,2268), 0),
  check("Nocturnal shares (J/F/M, %)", noct$nocturnal_percentage, c(17.2,38.9,43.2), 1),
  check("Female posterior interaction (mean and 95% CrI)", slopes("Female"), c(.52,.04,1.02), 2),
  check("Male Table 1 posterior interaction (mean and 95% CrI)", slopes("Male"), c(.395,.025,.769), 3),
  check("Male main-text mean (2 decimal places)", slopes("Male")[1], .40, 2),
  check("Female encounter GLMM interaction", rate("female"), c(.51,.11,.91), 2),
  check("Male encounter GLMM interaction", rate("male"), c(.43,.10,.76), 2),
  check("Supported-range ratios of ratios (F/M/J)", pick(ct,"demographic_class",classes[c(2,3,1)])$median_ratio, c(1.52,1.38,1.48), 2),
  check("Intercept correlation range", range(rho$r), c(-.94,-.91), 2),
  check("V1 max R-hat (J/F/M)", pick(v1,"key",keys)$max_Rhat, c(1.011,1.076,1.150), 3),
  check("N-mixture inverse-distance Moran I (J/F/M)", pick(m,"class",classes)$moran_I, c(.068,.032,.087), 3),
  check("Baseline J-F Holm P (rho .4/.7)", ar[contrast == "Juvenile - Adult female"]$Holm_across_pairs, c(.128,.268), 3),
  check("Baseline J-M Holm P (rho .4/.7)", ar[contrast == "Juvenile - Adult male"]$Holm_across_pairs, c(.0012,.0144), 4)
))
stopifnot(identical(tab[match == FALSE]$item, "Male main-text mean (2 decimal places)"))
dir.create("release_tables", showWarnings = FALSE)
fwrite(tab,"release_tables/manuscript_number_verification.csv")
print(tab)
