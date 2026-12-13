# =============================================================================
# 11_map_Fig1.R — Fig. 1: study area and the 19 rhizosphere sampling sites
# Coastline: GSHHG v2.3.7 (full/high resolution) rasterised with GMT grdlandmask
#   gmt grdlandmask -R9.5/34.5/76.2/81.0 -I0.02/0.006 -Dh -N0/1 -Gsvalbard_landmask.nc
#   gmt grdlandmask -R11.55/12.35/78.86/78.98 -I0.0004/0.0001 -Df -N0/1 -Gnyalesund_landmask.nc
# Projection: UTM zone 33N (EPSG:32633)
# Output: figures/Fig1_study_area_map.(jpg|svg), tables/sampling_sites.tsv
# =============================================================================
source("scripts/00_helpers.R")
suppressPackageStartupMessages({ library(sf); library(terra) })
sf_use_s2(FALSE)
ps <- load_ps()
sd <- data.frame(sample_data(ps), check.names = FALSE)

dms <- function(x) {                                   # 78°55'34.5"  or 78°54.209'N
  x <- gsub("[NE ]", "", x)
  p <- as.numeric(strsplit(gsub("[°'\"]", " ", x), " +")[[1]])
  p <- p[!is.na(p)]; p[1] + (if (length(p) > 1) p[2] / 60 else 0) + (if (length(p) > 2) p[3] / 3600 else 0)
}
sites <- data.frame(Sample = rownames(sd), Location = sd$Location, Plant = sd$Plant_species,
                    Lat = sapply(sd$Latitude, dms), Lon = sapply(sd$Longitude, dms))
write.table(sites, file.path(DIR_TAB, "sampling_sites.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pts <- st_transform(st_as_sf(sites, coords = c("Lon", "Lat"), crs = 4326), 32633)
xy <- st_coordinates(pts); sites$X <- xy[, 1]; sites$Y <- xy[, 2]

land <- function(f) {
  r <- rast(file.path(DIR_DATA, "map", f)); r[r == 0] <- NA
  p <- st_as_sf(as.polygons(r, dissolve = TRUE)); st_crs(p) <- 4326
  st_transform(p, 32633)
}
sval <- land("svalbard_landmask.nc"); nya <- land("nyalesund_landmask.nc")

LAND <- "#e6e4dc"; SEA <- "#dce9f2"; EDGE <- "#9a978c"
# ---- a: Svalbard overview -----------------------------------------------------------------------
box <- st_transform(st_as_sfc(st_bbox(c(xmin = 11.70, xmax = 12.10, ymin = 78.89, ymax = 78.95), crs = 4326)), 32633)
lab_a <- st_transform(st_as_sf(data.frame(t = c("Spitsbergen", "Nordaustlandet", "Ny-Ålesund"),
                                          x = c(16.5, 22.5, 11.93), y = c(78.3, 79.75, 79.08)), coords = c("x", "y"), crs = 4326), 32633)
pa <- ggplot() +
  geom_sf(data = sval, fill = LAND, colour = EDGE, linewidth = 0.15) +
  geom_sf(data = box, fill = NA, colour = "#e34948", linewidth = 0.9) +
  geom_sf_text(data = lab_a[1:2, ], aes(label = t), size = 2.4, family = FONT, fontface = "italic", colour = "grey35") +
  geom_sf_text(data = lab_a[3, ], aes(label = t), size = 2.5, family = FONT, fontface = "bold", colour = "#e34948", nudge_y = 25000, nudge_x = -10000) +
  coord_sf(crs = 32633, xlim = c(330000, 900000), ylim = c(8450000, 8990000), expand = FALSE) +
  theme_void(base_family = FONT) +
  theme(panel.background = element_rect(fill = SEA, colour = "grey40", linewidth = 0.4),
        plot.title = element_text(face = "bold", size = 8.5)) +
  labs(title = "Svalbard")

# ---- b: Ny-Ålesund sites ---------------------------------------------------------------------------
loc_lab <- aggregate(cbind(X, Y) ~ Location, sites, mean)
loc_lab$n <- as.integer(table(sites$Location)[as.character(loc_lab$Location)])
loc_lab$text <- setNames(c("Kings Bay\n(Ny-\u00c5lesund)", "Gruvebadet\nAtmospheric Lab", "Hamnerabben\nAirport", "Coal Mining\nArea"),
                         LOCATION_LEVELS)[as.character(loc_lab$Location)]
loc_lab$text <- paste0(loc_lab$text, " (n = ", loc_lab$n, ")")
off <- data.frame(Location = LOCATION_LEVELS, dx = c(1700, -150, 0, 1300), dy = c(500, -750, 900, -700))
loc_lab <- merge(loc_lab, off)
xr <- range(sites$X) + c(-1800, 3300); yr <- range(sites$Y) + c(-1700, 2000)
sb_x <- xr[1] + 500; sb_y <- yr[1] + 450
fj <- st_transform(st_as_sf(data.frame(t = "Kongsfjorden", x = 12.02, y = 78.94), coords = c("x", "y"), crs = 4326), 32633)
pb <- ggplot() +
  geom_sf(data = nya, fill = LAND, colour = EDGE, linewidth = 0.2) +
  geom_sf_text(data = fj, aes(label = t), size = 2.6, family = FONT, fontface = "italic", colour = "#4b6f8a") +
  geom_point(data = sites, aes(X, Y, fill = Location, shape = Location), size = 2.6, colour = "white", stroke = 0.45) +
  geom_text(data = loc_lab, aes(X + dx, Y + dy, label = text, colour = Location), size = 2.5, family = FONT,
            fontface = "bold", lineheight = 0.9, show.legend = FALSE) +
  annotate("segment", x = sb_x, xend = sb_x + 1000, y = sb_y, yend = sb_y, linewidth = 0.8, colour = "grey20") +
  annotate("text", x = sb_x + 500, y = sb_y + 260, label = "1 km", size = 2.4, family = FONT, colour = "grey20") +
  annotate("text", x = xr[2] - 350, y = yr[2] - 600, label = "N", size = 3.2, family = FONT, fontface = "bold") +
  annotate("segment", x = xr[2] - 350, xend = xr[2] - 350, y = yr[2] - 1250, yend = yr[2] - 820,
           arrow = arrow(length = unit(1.4, "mm"), type = "closed"), linewidth = 0.4) +
  scale_fill_manual(values = COL_LOCATION, name = NULL) + scale_colour_manual(values = COL_LOCATION, guide = "none") +
  scale_shape_manual(values = SHP_LOCATION, name = NULL) +
  guides(fill = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  coord_sf(crs = 32633, xlim = xr, ylim = yr, expand = FALSE, label_graticule = "SW") +
  scale_x_continuous(breaks = seq(11.80, 12.00, 0.05)) + scale_y_continuous(breaks = seq(78.90, 78.95, 0.01)) +
  labs(x = NULL, y = NULL, title = "Brøggerhalvøya, Ny-Ålesund") +
  theme_bw(base_size = 7.5, base_family = FONT) +
  theme(panel.background = element_rect(fill = SEA), panel.grid = element_line(colour = "white", linewidth = 0.25),
        legend.position = "bottom", legend.text = element_text(size = 7), plot.title = element_text(face = "bold", size = 8.5))

p <- (pa | pb) + plot_layout(widths = c(0.75, 1.6)) +
  plot_annotation(tag_levels = "a", theme = theme(plot.tag = element_text(family = FONT, face = "bold")),
                  caption = paste0("Coastline: GSHHG v2.3.7 (full resolution); UTM zone 33N. Points = rhizosphere samples (n = ", nrow(sites), ")."),
                  ) & theme(plot.tag = element_text(family = FONT, face = "bold", size = 10),
                            plot.caption = element_text(family = FONT, size = 6.5, colour = "grey35"))
save_fig(p, "Fig1_study_area_map", 180, 105)
print(sites)
