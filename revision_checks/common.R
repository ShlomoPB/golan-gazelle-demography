library(data.table)

out_dir <- "revision_checks"
stopifnot(dir.exists(out_dir), file.exists("SiteCovs_060324.csv"))
read_table <- function(path) fread(path, na.strings = c("", "NA"))
save_table <- function(data, name) fwrite(data, file.path(out_dir, paste0(name, ".csv")))
z <- function(x) as.numeric(scale(x))
class_names <- c(fawn = "Juvenile", female = "Adult female", male = "Adult male")
site <- read_table("SiteCovs_060324.csv")[order(Camera.ID)]
stopifnot(identical(site$Camera.ID, 1:60), uniqueN(site$Polygon.Name) == 12L)
site[, `:=`(wolf_z = z(Null.Wolf.Abundance), jackal_z = z(null.jackal.abundance),
           open_z = z(Open.Spaces), human_z = z(human.abundance))]
obs <- read_table("ObsCovs_050524.csv")[order(`Camera Number`, `Round Number`)]
stopifnot(identical(obs$`Camera Number`, rep(1:60, each = 7)),
          identical(obs$`Round Number`, rep(1:7, 60)))

histories <- c(fawn = "gazelle_juvenile_abundance_60x7.csv",
               female = "gazelle_female_abundance_60x7.csv",
               male = "gazelle_male_abundance_60x7.csv")
read_history <- function(key) {
  d <- read_table(histories[[key]])[order(camera_name)]
  stopifnot(identical(d$camera_name, 1:60))
  as.matrix(d[, paste0("X", 1:7), with = FALSE])
}

spatial_fit_file <- "publication_wolf_jackal_interaction_nmix_spabundance_fits.rds"
spatial_terms <- c("Null.Wolf.Abundance.z", "null.jackal.abundance.z",
                   "Null.Wolf.Abundance.z:null.jackal.abundance.z")
read_spatial_fits <- function() {
  fits <- readRDS(spatial_fit_file)
  design <- with(site, cbind(wolf_z, jackal_z, wolf_z * jackal_z))
  stopifnot(identical(names(fits), names(class_names)))
  for (key in names(fits)) {
    stopifnot(isTRUE(all.equal(unname(fits[[key]]$X[, spatial_terms]), unname(design),
                              tolerance = 1e-12)),
              isTRUE(all.equal(unname(fits[[key]]$y), read_history(key),
                              check.attributes = FALSE)))
  }
  fits
}

save_figure <- function(plot, name, width, height) {
  ggplot2::ggsave(file.path(out_dir, paste0(name, ".pdf")), plot,
                  width = width, height = height, device = grDevices::cairo_pdf)
  ggplot2::ggsave(file.path(out_dir, paste0(name, ".png")), plot,
                  width = width, height = height, dpi = 350, bg = "white")
}
