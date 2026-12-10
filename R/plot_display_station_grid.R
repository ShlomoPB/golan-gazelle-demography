# Only a coarse Figure 1 overview. Never use this file as a model input.
d <- read.csv("data/display/camera_grid_0p05deg.csv", fileEncoding = "UTF-8-BOM")
stopifnot(identical(sort(as.integer(d$station_id)), 1:60),
          all(abs(d$approximate_east * 20 - round(d$approximate_east * 20)) < 1e-8),
          all(abs(d$approximate_north * 20 - round(d$approximate_north * 20)) < 1e-8))
cells <- aggregate(station_id ~ approximate_east + approximate_north, d, length)
dir.create("release_tables", showWarnings = FALSE)
pdf("release_tables/figure_01_generalized_array.pdf", width = 6, height = 6)
plot(cells$approximate_east, cells$approximate_north, type = "n", asp = 1/cos(mean(d$approximate_north)*pi/180),
     xlab = "Approximate longitude (degrees)", ylab = "Approximate latitude (degrees)",
     main = "Golan camera array (0.05-degree grid)")
grid()
points(cells$approximate_east, cells$approximate_north, pch = 21, cex = 2.8, bg = "#d6e8e6", col = "#37646a")
text(cells$approximate_east, cells$approximate_north, cells$station_id, cex = .8)
mtext("Labels give stations per cell. Display only; not for analysis.", side = 1, line = 3, cex = .72)
invisible(dev.off())
