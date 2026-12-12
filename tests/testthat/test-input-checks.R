# --- clear errors for malformed inputs to process_data() / make_design_data() -------------------
# These used to fail with cryptic messages (e.g. "argument 1 is not a vector", "logical subscript
# too long") or deep inside fit_mmpp().

input_sightings <- function() {
  t0 <- as.POSIXct("2025-01-01", tz = "UTC")
  data.frame(id = c(1, 1, 1, 2, 2), timestamp = t0 + c(3, 40, 95, 10, 70) * 86400,
             cell = c(1, 2, 6, 9, 5))
}

test_that("process_data() explains missing columns, wrong timestamp types and NAs", {
  s <- input_sightings()
  expect_error(process_data(s[, -1], cell_name = "cell"), "must have columns 'id'.*missing: id")
  s2 <- s
  s2$timestamp <- as.Date(s2$timestamp)
  expect_error(process_data(s2, cell_name = "cell"), "must be a date-time \\(POSIXct\\), not Date")
  s3 <- s
  s3$timestamp <- format(s3$timestamp)
  expect_error(process_data(s3, cell_name = "cell"), "not character")
  s4 <- s
  s4$timestamp[2] <- NA
  expect_error(process_data(s4, cell_name = "cell"), "'timestamp'.*1 missing value.*row 2")
  s5 <- s
  s5$cell[3] <- NA
  expect_error(process_data(s5, cell_name = "cell"), "'cell'.*missing value.*row 3")
  # a valid call is unchanged
  expect_s3_class(process_data(s, cell_name = "cell", aug_timestamp = "1 month"), "tbl_df")
})

test_that("make_design_data() explains sightings outside the model and NA covariates", {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  hab <- terra::setValues(r, as.numeric(1:16))
  names(hab) <- "hab"
  proc <- process_data(input_sightings(), cell_name = "cell")

  # a sighting in a cell removed by rast_mask
  m <- terra::setValues(r, c(NA, rep(1, 15)))
  expect_error(make_design_data(proc, hab, rast_mask = m), "removed by 'rast_mask'")
  # a sighting cell that is not a raster cell number at all
  s <- input_sightings()
  s$cell[1] <- 99
  expect_error(make_design_data(process_data(s, cell_name = "cell"), hab),
               "terra cell number between 1 and 16")
  # NA covariate in a cell of the model (used to fail inside fit_mmpp)
  h2 <- hab
  h2[3] <- NA
  expect_error(make_design_data(proc, h2), "'hab' is missing \\(NA\\) in 1 cell.*cell 3.*rast_mask")
  # ... which rast_mask fixes
  m3 <- terra::setValues(r, c(1, 1, NA, rep(1, 13)))
  expect_s3_class(make_design_data(proc, h2, rast_mask = m3), "mmpp_ddl")

  # sf: the id column must be named like cell_name
  g <- sf::st_make_grid(sf::st_as_sfc(sf::st_bbox(c(xmin = 0, ymin = 0, xmax = 3, ymax = 3))),
                        n = c(3, 3))
  poly <- sf::st_sf(zone = letters[1:9], depth = 1:9, geometry = g)
  ss <- input_sightings()
  ss$site <- c("a", "b", "e", "i", "h")
  ps <- process_data(ss[, c("id", "timestamp", "site")], cell_name = "site")
  expect_error(make_design_data(ps, poly), "id column named 'site'")
  names(poly)[1] <- "site"
  expect_s3_class(make_design_data(ps, poly), "mmpp_ddl")
  ss$site[1] <- "z"
  ps2 <- process_data(ss[, c("id", "timestamp", "site")], cell_name = "site")
  expect_error(make_design_data(ps2, poly), "first: z.*not in the 'site' column")
})
