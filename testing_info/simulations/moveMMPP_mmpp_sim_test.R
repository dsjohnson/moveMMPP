library(dplyr)
library(terra)
library(viridis)
library(ggplot2)
library(patchwork)
library(fields)
library(moveMMPP) 

#' =============================================================================
#' MMPP movement (sim_mmpp) -> opportunistic (community-science) sightings -> MMPP fit
#' =============================================================================
#' Same design as moveMMPP_sim_test.R, but the true movement is itself a CTMC on a fine grid,
#' simulated with moveMMPP::sim_mmpp() instead of langevinSSM::simLangevin(). Each replicate:
#'   1. simulates habitat covariates (simCov), an optional coastline (simLand) and an
#'      observer-effort surface on a fine "truth" grid of resolution simRes;
#'   2. builds the true rate matrix Q on that grid with the reversible logistic form
#'          q_ij = lam0 * logistic((x_j - x_i)' beta),   lam0 = 2 D / simRes^2,
#'      whose limiting UD is exactly  pi_i ~ exp(x_i' beta)  (same UD scale as the Langevin
#'      beta) and whose large-scale diffusion coefficient is D (per axis), i.e.
#'      sigma_eq = sqrt(2 D). The coastline is a hard barrier: land cells are removed from the
#'      grid (rast_mask), so the animal cannot enter them;
#'   3. simulates the true tracks ONCE with sim_mmpp() (start cells drawn from the true UD, so
#'      the tracks are stationary), and then the sightings for every meanSight from those same
#'      tracks: in each visited cell the animal is sighted at rate
#'      lambda_i = exp(alpha0 + alpha1 * effort_i) (Poisson over its residence time, which is
#'      exactly what sim_mmpp does internally; sightings do not affect movement). alpha0 is
#'      calibrated so that an animal is sighted on average meanSight times over its track;
#'   4. fits the moveMMPP model on grids of cell size mmppRes (a multiple of simRes; covariates
#'      averaged over the fine cells) to the sightings only, and compares the estimates with
#'      the truth: habitat selection (beta), diffusion (sigma_eq), detection (alpha0, alpha1)
#'      and the limiting UD vs the true UD aggregated to the fitted cells.
#'
#' Replicate isim uses the same simulated landscape, tracks and sightings in every scenario
#' (every meanSight shares the tracks; every mmppRes shares the sightings), so scenarios are
#' compared on identical data.
#'
#' With mmppRes == simRes and mmppForm == "logistic" the fitted model is the generating model
#' (up to the cropping of the domain), so that scenario is the correctly specified benchmark;
#' coarser grids show the cost of the cell-size approximation alone, without the
#' Langevin-to-CTMC model mismatch of moveMMPP_sim_test.R.
#'
#' -----------------------------------------------------------------------------
#' COMPUTING COST (read before choosing mmppResVec / simRes)
#' -----------------------------------------------------------------------------
#' One likelihood evaluation propagates the sighting probabilities over every inter-sighting
#' interval by uniformization: (number of reachable cells) x (number of uniformized jumps,
#' ~ 4 * 2D/h^2 * interval length). Both factors grow as the cell size h shrinks, so the cost
#' per evaluation grows roughly as h^-4 (16x per halving of h), and linearly in the total
#' inter-sighting time (which grows with meanSight). With D = 12.5 the animal crosses the whole
#' domain between most sightings, so all cells are active. Measured (2 threads, sca = 200,
#' D = 12.5, 100 animals x 1000 days, ~37 likelihood+gradient evaluations per fit incl. the
#' Hessian):
#'        h = 8:  ~0.2-2 min per fit          h = 5:  ~1-8 min per fit
#'        h = 2:  ~20 min (meanSight 1) to ~3 h (meanSight 20) per fit
#'        h = 1:  ~5 h (meanSight 1) to ~2 days (meanSight 20) per fit (extrapolated, x16 of h = 2)
#' i.e. with nthreads = 2, 100 replicates of the five h = 1 scenarios need ~1.7 years and of
#' the h = 2 scenarios ~40 days, versus ~2 days for all h = 5 and h = 8 scenarios. The cost is in the
#' fit, not in sim_mmpp. Options: drop or thin the fine-grid fits (e.g. nsimsByRes below), use
#' more threads (the likelihood scales ~linearly over intervals), and/or run several workers.
#'
#' Running in parallel / resuming: each (scenario, replicate) result is saved as a small .rds
#' in resultsDir/reps as soon as it is fitted, and claimed with a lock directory while it is
#' being computed. Several R sessions can therefore run this script at the same time (each
#' picks up unclaimed replicates), and an interrupted run resumes where it stopped (delete any
#' stale *.lock directories left by a killed session). The per-scenario .RData files in the
#' format of moveMMPP_sim_test.R (parMat, seMat, truthMat, parMatRaw, infoMat, coverage,
#' cur_params, plus fitStatus) are written once all replicates of a scenario are done.
#'
#' Time units: all rates (D, lam0, lambda) are per timeUnit, which is passed to
#' sim_mmpp(time_unit =) and process_data(time_unit =), so the fitted rates are on the same scale.

#' -----------------------------------------------------------------------------
#' Simulation parameters
#' -----------------------------------------------------------------------------
nsims <- 100
nbAnimals <- 100           # number of tracks
Tdur <- 1000               # track duration per animal (timeUnit), as obsPerAnimal * timeStep in the Langevin test
timeUnit <- "days"

#' Scenario grid: every combination of betaList x DVec x alpha1Vec x meanSightVec x mmppResVec
#' (one results file per combination; trim the vectors to run a subset)
betaList <- list(          # resource selection coefficients (cov_1, ..., cov_ncov, d2c[, d2coast])
  c(-4, 6, 5, -0.1))
DVec <- 12.5               # diffusion coefficient D (coordinate units^2 / timeUnit); sigma_eq = sqrt(2 D)
# (12.5 = sigma^2/gamma of the underdamped Langevin test with sigma = 2.5, gamma = 0.5)

includeBarrier <- TRUE     # coastline: land is removed from the grid (hard barrier) and d2coast is a covariate
if(includeBarrier) betaList <- lapply(betaList,function(x) c(x,-0.1)) # add d2coast covariate (UD ~ exp(-0.1 d2coast): coastal preference)

## specify scale and spatial autocorrelation for covariates
sca <- 200 # bounding box scale: the truth grid covers [-sca, sca]^2
covRange <- c(0.1,0.5) # lower and upper bounds for covariate spatial range parameter (lower has less spatial autocorrelation)
simRes <- 1 # cell size of the fine "truth" grid on which sim_mmpp moves the animal

## coastline placement (see simLand.R): the coast passes coastDist*udSD from the UD center (origin)
source("testing_info/simulations/simLand.R")
coastDist <- c(0.3, 1)   # in units of the d2c UD scale sqrt(sca / (2 |beta_d2c|))

#' -----------------------------------------------------------------------------
#' Sightings (opportunistic / community-science observation process)
#' -----------------------------------------------------------------------------
meanSightVec <- c(1, 2, 5, 10, 20) # expected number of sightings per animal over its track
alpha1Vec <- 2             # effect of observer effort (0-1 scale) on log sighting rate:
# exp(alpha1) = ratio of sighting rates at an access point vs far from any access point (0 = uniform effort)
nPorts <- 3                # number of access points (harbours, ramps, towns) generating effort
portRadius <- 1.5          # access points are placed within portRadius*udSD of the UD center (in water)
portScale <- c(0.3, 0.6)   # range for the effort decay scale, in units of udSD
sightErrSD <- 0            # SD of observer reporting error (coordinate units); 0 = sighting reported in the true cell

#' -----------------------------------------------------------------------------
#' MMPP model (moveMMPP)
#' -----------------------------------------------------------------------------
mmppResVec <- c(1, 2, 5, 8)   # cell size of the fitted MMPP grid (multiple of simRes; simRes = correctly specified)
# Fits are run from the coarsest to the finest grid (cheap scenarios finish first).
nsimsByRes <- c()          # optional per-cell-size number of replicates, e.g. c(`1` = 10, `2` = 30)
# (replicates 1..n of the named cell sizes only; the others use nsims), to afford the fine grids
mmppDomain <- "track"      # MMPP domain: "track" = extent of the true tracks (the study area),
# "sightings" = extent of the sightings only (what an analyst without telemetry would see;
# animals then spend time outside the domain)
mmppBuff <- 10             # buffer around the domain extent (coordinate units)
#' "mult"     : q_ij = exp(b0) * exp((x_j - x_i)'b)     (struc = "mult", norm = FALSE)  UD ~ exp(2 x'b) => beta = 2 b
#' "logistic" : q_ij = lambda * logistic((x_j - x_i)'b)  (struc = "logistic")           UD ~ exp(x'b)   => beta = b
#'              lambda = U*logistic(a0) (link "logit", bounded by U) or exp(a0) (link "log")
#' 'beta' columns of parMat are on the UD scale for both forms, so they are directly
#' comparable with the true beta; the raw MMPP estimates are kept in parMatRaw.
mmppForm <- "logistic"      # one of "mult", "logistic"
mmppForm <- match.arg(mmppForm, c("mult", "logistic"))
logisticLink <- "logit"     # "logistic" only: residency link, "logit" (rate bounded by U) or "log" (unbounded).
# With sparse sightings (intervals >> mixing time) the movement rate is weakly identified and,
# under "log", can drift upward without bound; the cost of each likelihood evaluation is
# proportional to rate * interval length, so the fit appears to hang. "logit" caps the rate at U.
logisticUmult <- 10         # "logistic" + "logit" only: U = logisticUmult * (2 D / h^2)
mmppClip <- 0               # optional cap on the total leaving rate of a cell (0 = none), see ?mmpp_control
eqPrec <- 1e-8              # uniformization precision (fit_mmpp eq_prec); 1e-6 is not measurably faster
fitMaxTime <- Inf           # elapsed-time limit (seconds) per fit_mmpp call (Inf = none). A fit that
# exceeds it is recorded as fitStatus "timeout" (NA estimates); it is NOT resimulated, since the
# same data are shared by all scenarios and resimulating would select "easy" data sets.
fitMaxIter <- 200           # nlminb iteration limit (iter.max); eval.max = 2 * fitMaxIter
priorSD <- NA               # optional N(start, priorSD^2) weak prior on beta_q_r and beta_q_m via pen_fun
# (NA = none, i.e. pure MLE); e.g. 5 keeps the optimizer off flat ridges when sightings are sparse

nthreads <- 5               # OpenMP threads per fit (~linear speed-up up to the number of physical cores)
maxTries <- 20              # maximum number of attempts to simulate a valid landscape/track set per replicate
makePlots <- TRUE           # plot the fitted vs true UD of every fit

#' Quick test: small grid, few animals, short tracks, 2 replicates of a few scenarios
testRun <- FALSE
if(testRun){
  nsims <- 2; nbAnimals <- 20; Tdur <- 100; sca <- 60; simRes <- 2
  DVec <- 2; alpha1Vec <- 2; meanSightVec <- c(5, 10); mmppResVec <- c(2, 4); nsimsByRes <- c()
  fitMaxTime <- 600
}

resultsDir <- "testing_info/simulations/results_mmpp"
repDir <- file.path(resultsDir, "reps")
dir.create(repDir, showWarnings = FALSE, recursive = TRUE)

# Gaussian random field covariates: langevinSSM::simCov (only this function is used from
# langevinSSM, so the covariates match those of the Langevin test). Define simCov() before
# sourcing this script to use another generator.
if(!exists("simCov")) simCov <- langevinSSM::simCov

#' -----------------------------------------------------------------------------
#' Helper functions
#' -----------------------------------------------------------------------------
rasterMetrics <- function(r1, r2) {
  
  # Ensure NAs match perfectly before calculating
  overlap_mask <- terra::mask(r1, r2)
  r2 <- terra::mask(r2, overlap_mask)
  
  # Extract values as vectors, dropping NAs
  v1 <- terra::values(overlap_mask, mat = FALSE, na.rm = TRUE)
  v2 <- terra::values(r2, mat = FALSE, na.rm = TRUE)
  
  if (length(v1) == 0 || length(v2) == 0) return(c(BA = NA, SchoenerD = NA, RMSE_log = NA))
  
  # Normalize to true probability distributions (sum to 1)
  p <- v1 / sum(v1)
  q <- v2 / sum(v2)
  
  # Bhattacharyya's Affinity (Pattern / Colocation)
  BA <- sum(sqrt(p * q))
  
  # Schoener's D (Absolute Probability Intersection)
  SchoenerD <- 1 - 0.5 * sum(abs(p - q))
  
  # RMSE of log(UD) (Magnitude / Intensity deviation)
  # Prevent log(0) by filtering out 0s if any exist
  valid_idx <- p > 0 & q > 0
  RMSE_log <- sqrt(mean((log(p[valid_idx]) - log(q[valid_idx]))^2))
  
  return(c(BA = BA, SchoenerD = SchoenerD, RMSE_log = RMSE_log))
}

# Observer effort: smooth surface from nPorts access points placed in water near the UD
# center, scaled to [0, 1] (1 at the busiest access point, ~0 far from all of them).
makeEffort <- function(template, udSD, water_mask = NULL) {
  xy <- terra::crds(template, na.rm = FALSE)
  cand <- which(sqrt(xy[, 1]^2 + xy[, 2]^2) < portRadius * udSD)
  if (!is.null(water_mask)) cand <- cand[which(terra::values(water_mask, mat = FALSE)[cand] == 1)]
  if (length(cand) < nPorts) stop("makeEffort: not enough water cells for access points")
  ports <- xy[sample(cand, nPorts), , drop = FALSE]
  sc <- stats::runif(nPorts, portScale[1], portScale[2]) * udSD
  eff <- numeric(nrow(xy))
  for (k in seq_len(nPorts)) {
    eff <- eff + exp(-((xy[, 1] - ports[k, 1])^2 + (xy[, 2] - ports[k, 2])^2) / (2 * sc[k]^2))
  }
  eff <- eff / max(eff)
  r <- terra::setValues(template[[1]], eff)
  names(r) <- "effort"
  attr(r, "ports") <- ports
  r
}

# Distance (coordinate units) from each water cell centre to the nearest land cell centre
# (0 on land); the CRS is set to "local" so that terra does not measure in metres.
distToCoast <- function(water) {
  w <- water; terra::crs(w) <- "local"
  d <- terra::distance(terra::ifel(w == 0, 1, NA))
  terra::crs(d) <- ""
  names(d) <- "d2coast"
  d
}

# Keep the largest rook-connected patch of allowed (1) cells, so that the CTMC is irreducible
# (water bodies cut off by land would otherwise have their own stationary distribution).
largestPatch <- function(m) {
  m2 <- m; terra::crs(m2) <- "local"
  p <- terra::patches(m2, directions = 4, zeroAsNA = TRUE)
  tb <- table(terra::values(p, mat = FALSE))
  out <- terra::ifel(p == as.numeric(names(tb)[which.max(tb)]), 1, NA)
  terra::crs(out) <- ""
  out
}

# True tracks with sim_mmpp() (no sightings: L = 0), one call per animal so that each starts
# in its own cell drawn from the true UD. Returns the path with the residence time (dur,
# timeUnit) of every visited cell and its coordinates.
simPaths <- function(Q, ud, cellXY, nbAnimals, Tdur, t0, timeUnit) {
  start <- sample.int(length(ud), nbAnimals, replace = TRUE, prob = ud)
  L0 <- numeric(length(ud))
  path <- vector("list", nbAnimals)
  for (k in seq_len(nbAnimals)) {
    s <- sim_mmpp(n = 1, max_time = Tdur, Q = Q, L = L0, start_loc = start[k],
                  start_time = t0, time_unit = timeUnit)
    path[[k]] <- data.frame(id = k, time = as.numeric(difftime(s$path$timestamp, t0, units = timeUnit)),
                            loc = s$path$loc)
  }
  path <- do.call(rbind, path)
  path$dur <- ave(path$time, path$id, FUN = function(t) diff(c(t, Tdur)))
  path$x <- cellXY[path$loc, 1]; path$y <- cellXY[path$loc, 2]
  path
}

# Sightings along given paths: in each visited cell, Poisson(lambda_cell * dur) sightings at
# uniform times within the stay (the observation mechanism of sim_mmpp()).
simSightings <- function(path, lambda, cellXY, t0, timeUnit) {
  n <- stats::rpois(nrow(path), lambda[path$loc] * path$dur)
  i <- rep(seq_len(nrow(path)), n)
  tt <- path$time[i] + stats::runif(length(i)) * path$dur[i]
  s <- data.frame(id = path$id[i], time = tt, cell = path$loc[i])
  s <- s[order(s$id, s$time), , drop = FALSE]
  s$timestamp <- t0 + s$time * moveMMPP:::secs_per_unit(timeUnit)
  s$x <- cellXY[s$cell, 1]; s$y <- cellXY[s$cell, 2]
  rownames(s) <- NULL
  s
}

rastDF <- function(r, name = "value") {
  d <- terra::as.data.frame(r, xy = TRUE, na.rm = TRUE)
  names(d)[3] <- name
  d
}

#' -----------------------------------------------------------------------------
#' Truth for replicate isim: landscape, Q, tracks and sightings for every meanSight.
#' Seeded by isim (and attempt) only, so it is identical for every mmppRes and worker.
#' -----------------------------------------------------------------------------
simTruth <- function(isim, beta, D_true, alpha1) {
  ncov <- length(beta) - 1 - includeBarrier
  covNames <- c(paste0("cov", 1:ncov), "d2c")
  potCovs <- covNames
  if(includeBarrier) potCovs <- c(potCovs, "d2coast")
  tries <- 0
  repeat {
    tries <- tries + 1
    set.seed(1000 * isim + tries, kind = "Mersenne-Twister", normal.kind = "Inversion")
    out <- tryCatch({
      #' --- 1. habitat, coastline and effort on the truth grid ---------------
      spatialCovs <- list()
      for(i in 1:ncov) {
        irange <- runif(1,covRange[1],covRange[2])
        spatialCovs[[i]] <- simCov(sca = sca, res = simRes, irange=irange, sigma2 = 0.1, kappa = 1.5)
        names(spatialCovs[[i]]) <- paste0("cov",i)
      }
      coords <- terra::crds(spatialCovs[[1]])
      dist2 <- (coords[, "x"]^2 + coords[, "y"]^2) / sca
      spatialCovs[[ncov + 1]] <- terra::setValues(spatialCovs[[1]][[1]], dist2)
      names(spatialCovs[[ncov + 1]]) <- "d2c"
      names(spatialCovs) <- covNames
      
      udSD <- sqrt(sca / (2 * abs(beta[ncov + 1])))   # d2c term: UD ~ N(0, udSD^2) per axis
      
      if(includeBarrier){
        # coastline (mainland + islands) through the animal's range; land cells are removed
        # from the grid, and only the water body containing most cells is kept
        water <- simLand(spatialCovs$cov1, udSD = udSD, coastDist = coastDist)
        spatialCovs$d2coast <- distToCoast(water)
        simMask <- largestPatch(water)
      } else {
        simMask <- NULL
      }
      
      effort <- makeEffort(spatialCovs$cov1, udSD, simMask)
      simCovs <- terra::rast(c(spatialCovs[potCovs], list(effort)))
      names(simCovs) <- c(potCovs, "effort")
      
      #' --- 2. true rate matrix Q ---------------------------------------------
      ddlSim <- make_design_data(cell_data = simCovs, rast_mask = simMask)
      qrSim <- ddlSim$q_r[order(ddlSim$q_r$cellx), , drop = FALSE]   # row i = cell i of Q
      cellXY <- as.matrix(qrSim[, c("x", "y")])
      
      # closed-form UD of the logistic CTMC: pi ~ exp(x' beta)
      eta <- as.vector(as.matrix(qrSim[, potCovs]) %*% beta)
      udTrue <- exp(eta - max(eta)); udTrue <- udTrue / sum(udTrue)
      
      mpSim <- mmpp_control(
        lambda = mmpp_model(~ effort, link = "log"),
        q_r = mmpp_model(~ 1, link = "log"),
        q_m = mmpp_model(reformulate(potCovs)),
        struc = "logistic")
      sp <- make_sim_par(make_sim_dm(ddlSim, mpSim),
                         list(beta_l = c(0, 0), beta_q_r = log(2 * D_true / simRes^2), beta_q_m = beta))
      
      #' --- 3. true tracks (sim_mmpp), then sightings for every meanSight ----
      tSim <- system.time(
        path <- simPaths(sp$Q, udTrue, cellXY, nbAnimals, Tdur, t0, timeUnit)
      )[["elapsed"]]
      sights <- list(); alpha0s <- c()
      for(meanSight in meanSightVec){
        # alpha0 such that the expected number of sightings per animal is meanSight
        a0 <- log(meanSight / Tdur) - log(sum(udTrue * exp(alpha1 * qrSim$effort)))
        s <- simSightings(path, exp(a0 + alpha1 * qrSim$effort), cellXY, t0, timeUnit)
        if(sightErrSD > 0) {
          s$x <- s$x + stats::rnorm(nrow(s), 0, sightErrSD)
          s$y <- s$y + stats::rnorm(nrow(s), 0, sightErrSD)
        }
        sights[[as.character(meanSight)]] <- s
        alpha0s[as.character(meanSight)] <- a0
      }
      list(simCovs = simCovs, simMask = simMask, qrSim = qrSim, udTrue = udTrue, path = path,
           sights = sights, alpha0s = alpha0s, potCovs = potCovs, tries = tries, tSim = tSim,
           movesPerAnimal = (nrow(path) - nbAnimals) / nbAnimals)
    }, error = function(e) e)
    if(!inherits(out, "error")) return(out)
    message("    Replicate ", isim, ": simulation attempt ", tries, " failed: ", conditionMessage(out))
    if(tries >= maxTries) stop("Replicate ", isim, ": no valid simulation after ", maxTries, " attempts")
  }
}

#' -----------------------------------------------------------------------------
#' Fit the MMPP for one (truth, meanSight, mmppRes). Returns a list with the estimates or a
#' fitStatus explaining why there are none.
#' -----------------------------------------------------------------------------
fitOne <- function(tr, meanSight, mmppRes, beta, D_true, alpha1, isim) {
  potCovs <- tr$potCovs; nbeta <- length(potCovs)
  sight <- tr$sights[[as.character(meanSight)]]
  path <- tr$path
  simCovs <- tr$simCovs; simMask <- tr$simMask
  r0 <- terra::ext(simCovs)
  aggFact <- round(mmppRes / simRes)
  info <- c(nSight = nrow(sight), nSighted = NA, nUsed = NA, nIntervals = NA, nDropped = NA, nCells = NA,
            propInDomain = NA, fitTime = NA, convergence = NA, tries = tr$tries, timeouts = 0,
            medMoves = NA, movesPerAnimal = tr$movesPerAnimal, simTime = tr$tSim, intervalTime = NA)
  fail <- function(status) list(status = status, info = info)
  
  #' --- 4. MMPP grid (domain = tracks or sightings + mmppBuff) ------------
  if(nrow(sight) == 0) return(fail("no sightings"))
  if(mmppDomain == "track"){
    domExt <- terra::ext(min(path$x), max(path$x), min(path$y), max(path$y)) + simRes / 2
  } else {
    domExt <- terra::ext(min(sight$x), max(sight$x), min(sight$y), max(sight$y)) + simRes / 2
  }
  domExt <- terra::intersect(domExt + mmppBuff, r0)
  # snap the domain to the coarse grid so that coarse cells are complete
  domExt <- terra::intersect(terra::ext(
    r0$xmin + floor((domExt$xmin - r0$xmin) / mmppRes) * mmppRes,
    r0$xmin + ceiling((domExt$xmax - r0$xmin) / mmppRes) * mmppRes,
    r0$ymin + floor((domExt$ymin - r0$ymin) / mmppRes) * mmppRes,
    r0$ymin + ceiling((domExt$ymax - r0$ymin) / mmppRes) * mmppRes), r0)
  
  # proportion of the true track time spent inside the MMPP domain (diagnostic)
  inDom <- path$x >= domExt$xmin & path$x <= domExt$xmax & path$y >= domExt$ymin & path$y <= domExt$ymax
  info["propInDomain"] <- sum(path$dur[inDom]) / sum(path$dur)
  
  # coarse covariates (mean over the fine water cells)
  cropCovs <- terra::crop(simCovs, domExt)
  cropMask <- if(includeBarrier) terra::crop(simMask, domExt) else NULL
  if(includeBarrier) cropCovs <- terra::mask(cropCovs, cropMask)
  cellData <- if(aggFact > 1) terra::aggregate(cropCovs, fact = aggFact, fun = mean, na.rm = TRUE) else cropCovs
  names(cellData) <- c(potCovs, "effort")
  
  maskRast <- NULL
  if(includeBarrier){
    # Allowed cells: coarse cells containing at least one fine water cell (so every sighting
    # falls in an allowed cell), keeping the largest connected patch (irreducible CTMC)
    maskRast <- terra::ifel(is.na(cropMask), 0, 1)
    if(aggFact > 1) maskRast <- terra::aggregate(maskRast, fact = aggFact, fun = max)
    maskRast <- largestPatch(maskRast)
  }
  
  # sightings -> MMPP cells
  sight$cell <- terra::cellFromXY(cellData, cbind(sight$x, sight$y))
  ok <- !is.na(sight$cell)
  if(!is.null(maskRast)) ok[ok] <- !is.na(terra::values(maskRast, mat = FALSE)[sight$cell[ok]])
  info["nDropped"] <- sum(!ok)
  sight <- sight[ok, , drop = FALSE]
  
  # animals with <= 1 sighting carry no information in the MMPP likelihood (it is
  # conditional on the first sighting) and are dropped by process_data()
  nPerAnimal <- table(factor(sight$id, levels = seq_len(nbAnimals)))
  info["nSighted"] <- sum(nPerAnimal >= 1)
  info["nUsed"] <- sum(nPerAnimal >= 2)
  info["nIntervals"] <- sum(pmax(nPerAnimal - 1, 0))
  if(info["nUsed"] == 0) return(fail("no animal with >= 2 sightings"))
  proc <- suppressWarnings(process_data(sight[, c("id", "timestamp", "cell")],
                                        cell_name = "cell", time_unit = timeUnit))
  ddl <- make_design_data(proc, cellData, rast_mask = maskRast)
  info["nCells"] <- nrow(ddl$q_r)
  
  #' --- 5. MMPP model specification and fit ----------------------------
  h <- mmppRes
  U <- NA
  lam0 <- 2 * D_true / h^2   # CTMC rate giving diffusion D (logistic form, b = 0)
  nS <- sum(!is.na(proc$cell))
  tS <- sum(as.numeric(proc$delta), na.rm = TRUE)
  startL <- c(log(max(nS / tS, 1e-6)), 0)
  
  if(mmppForm == "mult"){
    for(v in potCovs) ddl$q_m[[paste0("d_", v)]] <- ddl$q_m[[v]] - ddl$q_m[[paste0("from_", v)]]
    model_parameters <- mmpp_control(
      lambda = mmpp_model(~ effort, link = "log"),
      q_r = mmpp_model(~ 1, link = "log"),
      q_m = mmpp_model(reformulate(paste0("d_", potCovs)), link = "log"),
      struc = "mult", norm = FALSE, clip = mmppClip)
    # at b = 0 each rook rate is exp(b0) => D = exp(b0) h^2
    start <- list(beta_l = startL, beta_q_r = log(D_true / h^2), beta_q_m = rep(0, nbeta))
  } else {
    if(logisticLink == "logit"){
      U <- logisticUmult * lam0
      q_r_mod <- mmpp_model(~ 1, link = "logit", L = 0, U = U)
      startR <- qlogis(lam0 / U)
    } else {
      q_r_mod <- mmpp_model(~ 1, link = "log")
      startR <- log(lam0)
    }
    model_parameters <- mmpp_control(
      lambda = mmpp_model(~ effort, link = "log"),
      q_r = q_r_mod,
      q_m = mmpp_model(reformulate(potCovs)),  # link set to logistic by struc = "logistic"
      struc = "logistic", clip = mmppClip)
    start <- list(beta_l = startL, beta_q_r = startR, beta_q_m = rep(0, nbeta))
  }
  
  dtInt <- as.numeric(proc$delta)
  dtInt <- dtInt[is.finite(dtInt) & dtInt > 0]
  info["medMoves"] <- median(dtInt) * (2 * D_true / h^2)
  info["intervalTime"] <- tS   # total inter-sighting time: the fit cost is proportional to it
  
  # pen_fun is evaluated by fit_mmpp after every likelihood/gradient evaluation, so it is used
  # both for the optional weak prior and as the time-limit check. On timeout it signals a
  # condition of class "fitTimeout" (not "error"), which is not swallowed by optimx's internal
  # try() and therefore aborts fit_mmpp, including the Hessian. (A single evaluation running
  # in C++ is not interrupted.)
  idx <- 2 + seq_len(1 + nbeta)   # beta_q_r and beta_q_m (beta_l unpenalized)
  mu0 <- c(start$beta_q_r, start$beta_q_m)
  deadline <- Sys.time() + fitMaxTime
  penFun <- function(par){
    if(Sys.time() > deadline)
      stop(structure(class = c("fitTimeout", "condition"),
                     list(message = "fitMaxTime exceeded", call = NULL)))
    if(is.finite(priorSD)) sum(dnorm(par[idx], mu0, priorSD, log = TRUE)) else 0
  }
  
  t1 <- Sys.time()
  fit <- tryCatch(
    suppressMessages(fit_mmpp(proc, ddl, model_parameters = model_parameters,
                              start = start, nthreads = nthreads, eq_prec = eqPrec,
                              pen_fun = penFun,
                              control = list(maxit = fitMaxIter, maxfeval = 2 * fitMaxIter))),
    fitTimeout = function(e) "timeout",
    error = function(e) paste("fit error:", conditionMessage(e)))
  info["fitTime"] <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  if(is.character(fit)){
    if(fit == "timeout") info["timeouts"] <- 1
    return(fail(fit))
  }
  info["convergence"] <- fit$opt$convergence
  if(is.null(fit$vcov) || any(!is.finite(diag(fit$vcov))) || any(diag(fit$vcov) <= 0))
    return(fail("Hessian not positive definite"))
  
  #' --- 6. estimates on the UD / diffusion scale ------------------------
  pm <- fit$data_list$par_map
  V <- fit$vcov
  b_l <- fit$par[pm$beta_l]; se_l <- sqrt(diag(V)[pm$beta_l])
  b_r <- fit$par[pm$beta_q_r]; se_r <- sqrt(diag(V)[pm$beta_q_r])
  b_m <- fit$par[pm$beta_q_m]; se_m <- sqrt(diag(V)[pm$beta_q_m])
  if(length(b_m) != nbeta) return(fail("movement covariate dropped as constant"))
  
  if(mmppForm == "mult"){
    beta_mmpp <- 2 * b_m; se_beta <- 2 * se_m
    # D = exp(b0) h^2 => sigma_eq = h sqrt(2 exp(b0)); delta method on log scale
    sigma_eq <- h * sqrt(2 * exp(b_r)); se_sig <- sigma_eq * se_r / 2
  } else {
    beta_mmpp <- b_m; se_beta <- se_m
    if(logisticLink == "logit"){
      lam_hat <- U * plogis(b_r)
      dlam <- U * plogis(b_r) * (1 - plogis(b_r))
    } else {
      lam_hat <- exp(b_r); dlam <- lam_hat
    }
    # D = (lambda/2) h^2 => sigma_eq = sqrt(2 D) = h sqrt(lambda)
    sigma_eq <- h * sqrt(lam_hat); se_sig <- h * dlam * se_r / (2 * sqrt(lam_hat))
  }
  
  #' --- 7. UD comparison on the MMPP grid ------------------------------
  # true UD on the fine grid (closed form), cropped to the domain and summed to the MMPP cells
  trueFine <- terra::rast(simCovs[[1]]); names(trueFine) <- "UD"
  trueFine[tr$qrSim$cell] <- tr$udTrue
  trueFine <- terra::crop(trueFine, domExt)
  trueFine[is.na(trueFine)] <- 0
  trueCoarse <- if(aggFact > 1) terra::aggregate(trueFine, fact = aggFact, fun = sum, na.rm = TRUE) else trueFine
  names(trueCoarse) <- "UD"
  
  ud <- tryCatch(get_lim_ud(fit), error = function(e) e)
  if(inherits(ud, "error")) return(fail(paste("get_lim_ud error:", conditionMessage(ud))))
  mmppUD <- terra::rast(cellData[[1]]); names(mmppUD) <- "UD"
  mmppUD[ud$cell] <- ud$ud
  
  trueCoarse <- terra::mask(trueCoarse, mmppUD)
  trueCoarse <- trueCoarse / terra::global(trueCoarse, "sum", na.rm = TRUE)[[1]]
  metrics <- rasterMetrics(mmppUD, trueCoarse)
  if(is.na(metrics["BA"])) return(fail("raster metrics NA"))
  
  #' --- 9. plots -----------------------------------------------------
  if(makePlots){
    udDF <- rbind(
      data.frame(rastDF(log(mmppUD), "log_UD"), what = paste0("MMPP UD (", mmppForm, ", h = ", mmppRes, ")")),
      data.frame(rastDF(log(trueCoarse), "log_UD"), what = "True UD"))
    udDF <- udDF[is.finite(udDF$log_UD), ]
    lims <- range(udDF$log_UD)
    p1 <- ggplot(udDF) +
      geom_raster(aes(x = x, y = y, fill = log_UD)) +
      scale_fill_viridis_c(name = "log(UD)", limits = lims, na.value = "transparent") +
      geom_point(aes(x = x, y = y), data = sight, col = "orange", size = 0.6) +
      facet_wrap(~what) + coord_equal() + theme_minimal() +
      labs(title = paste0("Simulation ", isim, ", meanSight = ", meanSight), x = NULL, y = NULL)
    effPlot <- if(includeBarrier) terra::mask(cropCovs[["effort"]], cropMask) else cropCovs[["effort"]]
    pth <- path[path$id %in% head(unique(path$id), 5), ]
    p2 <- ggplot(rastDF(effPlot, "effort")) +
      geom_raster(aes(x = x, y = y, fill = effort)) +
      scale_fill_viridis_c(option = "magma", name = "effort") +
      geom_path(aes(x = x, y = y, group = id), data = pth, col = "grey80", linewidth = 0.2) +
      geom_point(aes(x = x, y = y), data = sight, col = "cyan", size = 0.6) +
      coord_equal(xlim = range(udDF$x), ylim = range(udDF$y)) + theme_minimal() +
      labs(subtitle = "Effort, 5 true paths, sightings", x = NULL, y = NULL)
    print(p1 + p2 + plot_layout(widths = c(2, 1)))
  }
  
  list(status = "ok", par = c(beta_mmpp, sigma_eq, b_l, metrics), se = c(se_beta, se_sig, se_l),
       raw = c(b_l, b_r, b_m), info = info)
}

#' -----------------------------------------------------------------------------
#' Simulation loop
#' -----------------------------------------------------------------------------
t0 <- as.POSIXct("2025-01-01 00:00:00", tz = "UTC")
mmppResVec <- sort(mmppResVec, decreasing = TRUE)   # cheap (coarse) fits first
if(any(mmppResVec < simRes | abs(mmppResVec/simRes - round(mmppResVec/simRes)) > 1e-8))
  stop("mmppRes must be a multiple of simRes")
nsimsFor <- function(mmppRes){
  n <- nsimsByRes[as.character(mmppRes)]
  if(length(n) == 1 && !is.na(n)) min(n, nsims) else nsims
}

scenParams <- function(betaName, D_true, meanSight, alpha1, mmppRes){
  cur_params <- list(truth = "sim_mmpp", beta = betaName, D = D_true, nsims = nsimsFor(mmppRes),
                     nbAnimals = nbAnimals, Tdur = Tdur, timeUnit = timeUnit,
                     includeBarrier = includeBarrier, meanSight = meanSight, alpha1 = alpha1,
                     sightErrSD = sightErrSD, sca = sca, simRes = simRes, mmppRes = mmppRes,
                     mmppForm = mmppForm, mmppDomain = mmppDomain)
  if(mmppForm == "logistic"){
    cur_params$logisticLink <- logisticLink
    if(logisticLink == "logit") cur_params$logisticUmult <- logisticUmult
  }
  if(mmppClip > 0) cur_params$mmppClip <- mmppClip
  if(is.finite(priorSD)) cur_params$priorSD <- priorSD
  cur_params
}
scenTag <- function(cur_params){
  tag <- paste(names(cur_params), cur_params, sep = "=", collapse = "_")
  # keep file names under the 255-byte limit of most file systems (cur_params is saved in the file)
  if(nchar(tag) > 200) tag <- paste(abbreviate(names(cur_params), 4, named = FALSE), cur_params, sep = "=", collapse = "_")
  tag
}
repFile <- function(cur_params, isim) file.path(repDir, sprintf("%s_isim=%03d.rds", scenTag(cur_params), isim))

for(ind in seq_along(betaList)){
  beta <- betaList[[ind]]
  betaName <- names(betaList)[ind]
  if(is.null(betaName) || !nzchar(betaName)) betaName <- paste0("set", ind)
  for(D_true in DVec){
    for(alpha1 in alpha1Vec){
      for(mmppRes in mmppResVec){
        for(isim in seq_len(nsimsFor(mmppRes))){
          todo <- Filter(function(m) !file.exists(repFile(scenParams(betaName, D_true, m, alpha1, mmppRes), isim)),
                         sort(meanSightVec))
          if(!length(todo)) next
          # claim (beta, D, alpha1, mmppRes, isim) so that parallel workers skip it
          lock <- file.path(repDir, sprintf("%s_D=%g_a1=%g_h=%g_isim=%03d.lock", betaName, D_true, alpha1, mmppRes, isim))
          if(!dir.create(lock, showWarnings = FALSE)) next
          message(sprintf("beta = %s, D = %g, alpha1 = %g, mmppRes = %g: simulation %d", betaName, D_true, alpha1, mmppRes, isim))
          tr <- tryCatch(simTruth(isim, beta, D_true, alpha1), error = function(e) e)
          for(meanSight in todo){
            cur_params <- scenParams(betaName, D_true, meanSight, alpha1, mmppRes)
            res <- if(inherits(tr, "error")) list(status = conditionMessage(tr), info = NULL) else
              fitOne(tr, meanSight, mmppRes, beta, D_true, alpha1, isim)
            res$truth <- if(inherits(tr, "error")) NULL else c(beta, sqrt(2 * D_true), tr$alpha0s[[as.character(meanSight)]], alpha1)
            saveRDS(res, repFile(cur_params, isim))
            message(sprintf("    meanSight = %g: %s (%.0f s; %s sightings, %s cells)", meanSight, res$status,
                            if(is.null(res$info)) NA else res$info[["fitTime"]],
                            if(is.null(res$info)) NA else res$info[["nSight"]],
                            if(is.null(res$info)) NA else res$info[["nCells"]]))
            if(res$status == "ok") print(rbind(estimate = res$par[seq_along(res$truth)], truth = res$truth,
                                               se = res$se), digits = 3)
          }
          unlink(lock, recursive = TRUE)
        }
      }
    }
  }
}

#' -----------------------------------------------------------------------------
#' Collate the per-replicate results into one .RData per scenario (format of moveMMPP_sim_test.R)
#' -----------------------------------------------------------------------------
for(ind in seq_along(betaList)){
  beta <- betaList[[ind]]
  betaName <- names(betaList)[ind]
  if(is.null(betaName) || !nzchar(betaName)) betaName <- paste0("set", ind)
  nbeta <- length(beta)
  parNames <- c(paste0("beta", 1:nbeta), "sigma_eq", "alpha0", "alpha1")
  for(D_true in DVec) for(alpha1 in alpha1Vec) for(meanSight in meanSightVec) for(mmppRes in mmppResVec){
    cur_params <- scenParams(betaName, D_true, meanSight, alpha1, mmppRes)
    ns <- cur_params$nsims
    files <- vapply(seq_len(ns), function(i) repFile(cur_params, i), "")
    done <- file.exists(files)
    cat(sprintf("\nbeta = %s, D = %g, alpha1 = %g, meanSight = %g, mmppRes = %g: %d / %d replicates done\n",
                betaName, D_true, alpha1, meanSight, mmppRes, sum(done), ns))
    if(!all(done)) next
    parMat <- matrix(NA, ns, length(parNames) + 3, dimnames = list(NULL, c(parNames, "BA", "SchoenerD", "RMSE_log")))
    seMat <- truthMat <- matrix(NA, ns, length(parNames), dimnames = list(NULL, parNames))
    parMatRaw <- matrix(NA, ns, 3 + nbeta, dimnames = list(NULL, c("beta_l0", "beta_l_effort", "beta_q_r", paste0("beta_q_m", 1:nbeta))))
    infoMat <- NULL
    fitStatus <- character(ns)
    for(i in seq_len(ns)){
      r <- readRDS(files[i])
      fitStatus[i] <- r$status
      if(!is.null(r$truth)) truthMat[i, ] <- r$truth
      if(!is.null(r$info)){
        if(is.null(infoMat)) infoMat <- matrix(NA, ns, length(r$info), dimnames = list(NULL, names(r$info)))
        infoMat[i, ] <- r$info
      }
      if(r$status == "ok"){ parMat[i, ] <- r$par; seMat[i, ] <- r$se; parMatRaw[i, ] <- r$raw }
    }
    # 95% CI coverage of the truth (successful fits)
    coverage <- colMeans(abs(parMat[, parNames, drop = FALSE] - truthMat) <= 1.96 * seMat, na.rm = TRUE)
    print(table(fitStatus))
    print(rbind(mean = colMeans(parMat, na.rm = TRUE)[parNames], truth = colMeans(truthMat, na.rm = TRUE), coverage = coverage), digits = 3)
    fileName <- file.path(resultsDir, paste0("mmpp_sim_results_", scenTag(cur_params), ".RData"))
    save(parMat, seMat, truthMat, parMatRaw, infoMat, coverage, fitStatus, cur_params, file = fileName)
  }
}
