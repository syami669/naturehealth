
# load packages -----------------------------------------------------------

library(sf)
library(terra)
library(dplyr)
library(tidyr)
library(janitor)
library(landscapemetrics)

library(future)
library(future.apply)
library(progressr)
# Optional parallel:
# library(future.apply) ; plan(multisession, workers = parallel::detectCores()-1)

options(dplyr.summarise.inform = FALSE)  # quiet summary notes

# load data ---------------------------------------------------------------

GPKG_MESH       <- "D:/projects/nz-analytics/data/Auckland_mesh.gpkg"   # meshblocks file
LAYER_MESH      <- "auckland_mesh"             # meshblocks layer name in that file

GPKG_GREEN      <- "D:/projects/nz-analytics/data/greenspaces_auckland_dissolved.gpkg"   # greenspace file
LAYER_GREEN_VEC <- "dissolved"             # greenspace polygon layer name
LAYER_GREEN_RAS <- NULL                     # if greenspace is a raster layer inside GPKG, set its name; else keep NULL

# CHANGE HERE if using a .tif greenspace
GREEN_TIF <- "D:/projects/nz-analytics/data/NDVIpositive.tif"


# ==== Coordinate system & resolution ====
CRS_METRIC <- "EPSG:2193"  # NZTM2000 (meters). Change if needed.
RES_M      <- 10           # raster cell size (m). Choose 10–30 m typically.

# ==== Buffer definition ====
BUFFER_MODE <- "polygon"  # "centroid" or "polygon"
BUFFERS_M   <- c(500, 300) # main + sensitivity radii (meters)

# ==== Metrics to compute (same set used in the paper) ====
METRIC_CODES <- c(
  "lsm_c_pland", "lsm_c_area_mn", "lsm_c_lpi",
  "lsm_c_pd", "lsm_c_cohesion", "lsm_c_ai", "lsm_c_shape_am"
)

# ==== Meshblock ID column (as stored in your mesh layer) ====
MB_ID <- "MB2025_V1_"           # change to your actual ID field


# read mesh ---------------------------------------------------------------

mesh <- st_read(GPKG_MESH, layer = LAYER_MESH, quiet = TRUE) |>
  st_make_valid() |>
  st_transform(CRS_METRIC)

# VECTOR ------------------------------------------------------------------

# stopifnot(MB_ID %in% names(mesh))
# if (is.null(LAYER_GREEN_RAS)) {
#   green_v <- vect(GPKG_GREEN, layer = LAYER_GREEN_VEC)
#   green_v <- project(green_v, CRS_METRIC)
#   
#   # Build template covering meshblocks + margin beyond largest buffer
#   mesh_v  <- vect(mesh)
#   ext_big <- buffer(mesh_v, width = max(BUFFERS_M) + 200) |> ext()
#   r_tmpl  <- rast(ext_big, resolution = RES_M, crs = CRS_METRIC)
#   
#   # Rasterize polygons to 1, background 0
#   r_green <- rasterize(green_v, r_tmpl, field = 1, background = 0)
#   r_green <- classify(r_green, rcl = matrix(c(-Inf,0,0, 0,Inf,1), ncol=3, byrow=TRUE))
#   r_green <- as.int(r_green)
#   names(r_green) <- "greenspace"
# }

# TIF ---------------------------------------------------------------------
stopifnot(exists("GREEN_TIF"))
ndvi <- terra::rast(GREEN_TIF)

# Align CRS (continuous → bilinear)
if (!terra::same.crs(ndvi, CRS_METRIC)) {
  ndvi <- terra::project(ndvi, CRS_METRIC, method = "bilinear")
}

NDVI_THRESH <- 0.3   # CHANGE HERE if needed (0.3–0.4 are common)
r_green <- terra::ifel(ndvi > NDVI_THRESH, 1L, 0L)
r_green <- terra::as.int(r_green)
names(r_green) <- "greenspace"




# build buffer ------------------------------------------------------------

make_buffers <- function(mesh_sf, radii, mode = c("centroid","polygon"), id_col = MB_ID) {
  mode <- match.arg(mode)
  
  bufs_list <- lapply(radii, function(rm) {
    base_geom <- if (mode == "centroid") st_centroid(mesh_sf) else mesh_sf
    b <- st_buffer(base_geom, dist = rm)
    b$buffer_m <- rm
    b
  })
  
  # rbind for sf works; don't name 'geometry' in select()
  buffers <- do.call(rbind, bufs_list) |>
    dplyr::select(dplyr::all_of(id_col), buffer_m)
  
  # keep as sf (should already be), just to be explicit:
  buffers <- sf::st_as_sf(buffers)
  buffers
}


buffers <- make_buffers(mesh, BUFFERS_M, BUFFER_MODE)
print(buffers)

# calculate matrics -------------------------------------------------------

metric_row <- function(poly_sf, r_cat, metric_codes = METRIC_CODES) {
  poly_v <- terra::vect(poly_sf)
  
  r_sub <- tryCatch({
    terra::mask(terra::crop(r_cat, poly_v), poly_v)
  }, error = function(e) NULL)
  
  # crop/mask failed or empty
  if (is.null(r_sub)) {
    return(tibble(PLAND=NA_real_, AREA_MN=NA_real_, LPI=NA_real_, PD=NA_real_,
                  COHESION=NA_real_, AI=NA_real_, SHAPE_AM=NA_real_))
  }
  
  n_valid <- tryCatch(
    as.numeric(terra::global(!is.na(r_sub), "sum", na.rm = TRUE)[1, 1]),
    error = function(e) 0
  )
  if (is.na(n_valid) || n_valid == 0) {
    return(tibble(PLAND=NA_real_, AREA_MN=NA_real_, LPI=NA_real_, PD=NA_real_,
                  COHESION=NA_real_, AI=NA_real_, SHAPE_AM=NA_real_))
  }
  
  n_class1 <- tryCatch(
    as.numeric(terra::global(r_sub == 1, "sum", na.rm = TRUE)[1, 1]),
    error = function(e) 0
  )
  if (is.na(n_class1) || n_class1 == 0) {
    return(tibble(PLAND=0, AREA_MN=NA_real_, LPI=NA_real_, PD=NA_real_,
                  COHESION=NA_real_, AI=NA_real_, SHAPE_AM=NA_real_))
  }
  
  # Compute metrics; note: metric column uses SHORT names: "pland","area_mn",...
  mets <- tryCatch(
    landscapemetrics::calculate_lsm(r_sub, what = metric_codes, progress = FALSE),
    error = function(e) NULL
  )
  if (is.null(mets) || nrow(mets) == 0) {
    return(tibble(PLAND=0, AREA_MN=NA_real_, LPI=NA_real_, PD=NA_real_,
                  COHESION=NA_real_, AI=NA_real_, SHAPE_AM=NA_real_))
  }
  
  # Keep class==1 rows and pivot wide on *short* metric names
  mets1 <- dplyr::filter(mets, level == "class", class == 1) |>
    dplyr::select(metric, value)
  wide  <- tidyr::pivot_wider(mets1, names_from = metric, values_from = value)
  
  # Ensure expected short-name columns exist
  needed <- c("pland","area_mn","lpi","pd","cohesion","ai","shape_am")
  for (nm in needed) if (!nm %in% names(wide)) wide[[nm]] <- NA_real_
  
  tibble(
    PLAND    = wide$pland,
    AREA_MN  = wide$area_mn,
    LPI      = wide$lpi,
    PD       = wide$pd,
    COHESION = wide$cohesion,
    AI       = wide$ai,
    SHAPE_AM = wide$shape_am
  )
}



# buffer_metric -----------------------------------------------------------
message("Computing metrics for ", nrow(buffers), " buffers…")

res_list <- vector("list", nrow(buffers))

for (i in seq_len(nrow(buffers))) {
  bf <- buffers[i, ]
  
  id_tbl <- tibble(
    !!MB_ID := bf[[MB_ID]],
    buffer_m = bf$buffer_m
  )
  
  met_tbl <- tryCatch(
    metric_row(bf, r_green),
    error = function(e) {
      tibble(
        PLAND = NA_real_, AREA_MN = NA_real_, LPI = NA_real_, PD = NA_real_,
        COHESION = NA_real_, AI = NA_real_, SHAPE_AM = NA_real_
      )
    }
  )
  
  res_list[[i]] <- dplyr::bind_cols(id_tbl, met_tbl)
  
  # [CHANGED] (reason: minimal progress heartbeat for long runs)
  if (i %% 1000 == 0) message("…", i, " / ", nrow(buffers))
}


mb_buffer_metrics <- dplyr::bind_rows(res_list) |>
  janitor::clean_names()



# output ------------------------------------------------------------------

# Save: CSV + vector GPKG (per radius) + separate raster GeoTIFF =====

out_dir        <- "D:/projects/nz-analytics/out"
out_gpkg_vec   <- file.path(out_dir, "outputs.gpkg")
out_raster_tif <- file.path(out_dir, "greenspace_binary.tif")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 7.1 Save the full tidy table (all radii)
write.csv(mb_buffer_metrics,
          file = file.path(out_dir, "meshblock_buffer_landscape_metrics.csv"),
          row.names = FALSE)

# 7.2 Find join key in mb_buffer_metrics (case/underscore agnostic)
norm <- function(x) gsub("[^A-Za-z0-9]", "", tolower(x))
id_y <- names(mb_buffer_metrics)[norm(names(mb_buffer_metrics)) == norm(MB_ID)]
stopifnot(length(id_y) == 1)

# Harmonize key types
mesh[[MB_ID]] <- as.character(mesh[[MB_ID]])
mb_buffer_metrics[[id_y]] <- as.character(mb_buffer_metrics[[id_y]])

# De-dup per (ID, buffer_m)
mb_buffer_metrics <- mb_buffer_metrics |>
  dplyr::distinct(!!rlang::sym(id_y), buffer_m, .keep_all = TRUE)

# 7.3 Start a fresh vector GPKG (remove old file if present to avoid layer clashes)
if (file.exists(out_gpkg_vec)) file.remove(out_gpkg_vec)

# 7.4 For each radius, join and write a vector layer
for (R in BUFFERS_M) {
  mb_r <- mb_buffer_metrics |> dplyr::filter(buffer_m == R)
  mesh_joined <- mesh |>
    dplyr::left_join(mb_r, by = setNames(id_y, MB_ID))
  
  sf::st_write(mesh_joined,
               out_gpkg_vec,
               layer = paste0("meshblocks_metrics_", R, "m"),
               append = TRUE, quiet = TRUE)
}

# Verify the vector gpkg exists
if (!file.exists(out_gpkg_vec)) {
  stop("Vector GPKG was not created: ", out_gpkg_vec)
}

# 7.5 Write the greenspace raster as a GeoTIFF (separate file; safest)
# Force 0/1 and a supported dtype
r_green <- terra::ifel(r_green > 0, 1L, 0L)
terra::writeRaster(
  r_green,
  filename = out_raster_tif,
  overwrite = TRUE,
  datatype = "INT1U",  # Byte (0–255)
  NAflag   = 255
)

# Verify the raster file exists
if (!file.exists(out_raster_tif)) {
  warning("Raster GeoTIFF was not created: ", out_raster_tif)
}

# 7.6 Final sanity prints
cat("✅ Vectors written to:", normalizePath(out_gpkg_vec, mustWork = FALSE), "\n")
print(sf::st_layers(out_gpkg_vec))

cat("✅ Raster written to:", normalizePath(out_raster_tif, mustWork = FALSE), "\n")
print(r_green)

