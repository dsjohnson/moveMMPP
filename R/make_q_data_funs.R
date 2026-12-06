###-----------------------------------------------------------------------------
### Q data for {terra} rasters
###-----------------------------------------------------------------------------
#' @importFrom terra compareGeom xFromCell yFromCell adjacent ncell values
#' @import dplyr
make_q_data_rast <- function(cell_data, directions = "rook", rast_mask = NULL, ...) {
  mask <- cell <- from_cell <- NULL

  if (!is.null(rast_mask)) {
    if (!terra::compareGeom(cell_data, rast_mask)) {
      stop("'cell_data' and 'rast_mask' must have the same geometry!")
    }
  }

  N <- terra::ncell(cell_data)

  q_r_data <- dplyr::tibble(
    cell = seq_len(N),
    x = terra::xFromCell(cell_data, seq_len(N)),
    y = terra::yFromCell(cell_data, seq_len(N))
  )
  q_r_data <- dplyr::bind_cols(q_r_data, terra::values(cell_data, dataframe = TRUE))

  if (!is.null(rast_mask)) {
    q_r_data$mask <- terra::values(rast_mask, dataframe = TRUE)[, 1]
    q_r_data <- q_r_data |>
      dplyr::filter(!is.na(mask)) |>
      dplyr::select(-mask)
  }

  q_r_data <- q_r_data |>
    dplyr::mutate(cellx = seq_len(dplyr::n()))

  # Vectorized adjacency table using integer lookup instead of %in% scans
  valid_cells <- q_r_data$cell
  cell_to_idx <- integer(N)
  cell_to_idx[valid_cells] <- q_r_data$cellx

  adj_mat <- terra::adjacent(cell_data, valid_cells, directions = directions)
  n_dir <- ncol(adj_mat)
  from_vec <- rep(valid_cells, each = n_dir)
  to_vec <- as.integer(t(adj_mat))
  keep <- !is.na(to_vec) & cell_to_idx[to_vec] > 0L
  from_vec <- from_vec[keep]
  to_vec <- to_vec[keep]

  to_idx <- cell_to_idx[to_vec]
  from_idx <- cell_to_idx[from_vec]

  covs <- q_r_data
  from_covs <- covs[from_idx, , drop = FALSE]
  colnames(from_covs) <- paste0("from_", colnames(from_covs))
  to_covs <- covs[to_idx, , drop = FALSE]

  q_m_data <- dplyr::bind_cols(
    dplyr::tibble(from_cell = from_vec, cell = to_vec),
    to_covs[, setdiff(names(to_covs), "cell"), drop = FALSE],
    from_covs[, setdiff(names(from_covs), "from_cell"), drop = FALSE]
  )
  attr(q_m_data, "directions") <- directions

  list(q_r = q_r_data, q_m = q_m_data)
}


###-----------------------------------------------------------------------------
### Q data for {sf} polygons
###-----------------------------------------------------------------------------
#' @importFrom sf st_drop_geometry st_geometry_type
#' @importFrom spdep poly2nb
#' @import dplyr
make_q_data_sf <- function(cell_data, cell_name, ...) {
  if (!all(sf::st_geometry_type(cell_data) %in% c("POLYGON", "MULTIPOLYGON"))) {
    stop("'cell_data' all geometry types must be POLYGON or MULTIPOLYGON!")
  }
  if (is.null(cell_name)) {
    cell_name <- "cell"
    cell_data$cell <- seq_len(nrow(cell_data))
  }
  cell_data$cellx <- seq_len(nrow(cell_data))
  names(cell_data)[names(cell_data) == cell_name] <- "cell"

  q_r_data <- sf::st_drop_geometry(cell_data)

  nb <- spdep::poly2nb(cell_data, queen = FALSE)
  n_nb <- vapply(nb, \(x) if (length(x) == 1L && x == 0L) 0L else length(x), integer(1L))
  from_idx <- rep(seq_len(nrow(cell_data)), times = n_nb)
  to_idx <- unlist(lapply(seq_along(nb), \(i) if (n_nb[i] > 0L) nb[[i]] else integer(0L)))
  num_neigh <- rep(n_nb, times = n_nb)

  ord <- order(from_idx, to_idx)
  from_idx <- from_idx[ord]
  to_idx <- to_idx[ord]
  num_neigh <- num_neigh[ord]

  to_covs <- q_r_data[to_idx, , drop = FALSE]
  from_covs <- q_r_data[from_idx, , drop = FALSE]
  colnames(from_covs) <- paste0("from_", colnames(from_covs))

  q_m_data <- dplyr::as_tibble(cbind(
    data.frame(from_cellx = from_idx, cellx = to_idx, num_neigh = num_neigh),
    to_covs[, setdiff(names(to_covs), "cellx"), drop = FALSE],
    from_covs[, setdiff(names(from_covs), "from_cellx"), drop = FALSE]
  ))
  rownames(q_m_data) <- NULL

  list(q_r = dplyr::as_tibble(q_r_data), q_m = q_m_data)
}
