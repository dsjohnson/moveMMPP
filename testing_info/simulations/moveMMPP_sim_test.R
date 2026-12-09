library(dplyr)
library(terra)
library(viridis)
library(ggplot2)
library(patchwork)
library(fields)
library(langevinSSM) # remotes::install_github('bmcclintock/langevinSSM')
library(moveMMPP)    # remotes::install_github('bmcclintock/moveMMPP')

#' =============================================================================
#' Langevin movement -> opportunistic (community-science) sightings -> MMPP fit
#' =============================================================================
#' Each replicate:
#'   1. simulates habitat covariates (simCov), an optional coastline (simLand) and
#'      fine-scale tracks from langevinSSM::simLangevin (no measurement error; the
#'      true continuous path mu.x, mu.y at every timeStep is used);
#'   2. simulates an observer-effort surface (access points such as harbours, boat
#'      ramps or towns, with effort decaying with distance) and generates sightings
#'      as a Poisson process along the true path with rate
#'          lambda(s) = exp(alpha0 + alpha1 * effort(s)),
#'      i.e. a sighting occurs in [t, t + timeStep) with probability
#'      1 - exp(-lambda(s_t) * timeStep). Sightings are reported as the MMPP grid cell
#'      (optionally after adding observer reporting error). alpha0 is calibrated so
#'      that an animal is sighted on average meanSight times over its track;
#'   3. fits the moveMMPP model (CTMC on a grid of resolution mmppRes, detection
#'      lambda ~ effort) to the sightings only, and compares the estimates with the truth:
#'      habitat selection (beta, Langevin UD scale), diffusion (sigma_eq), detection
#'      (alpha0, alpha1), and the limiting UD vs the true Langevin UD.
#'
#' Time units: simLangevin time is mapped to days (1 time unit = 1 day), so MMPP
#' rates are per simulation time unit.

#' -----------------------------------------------------------------------------
#' Simulation parameters
#' -----------------------------------------------------------------------------
nsims <- 100
nbAnimals <- 100 # number of tracks
obsPerAnimal <- 100000 # number of simulated (true) locations per track
timeStep <- 0.01 # time scale of simulation (should be small to help prevent discretization error)
# track duration per animal = obsPerAnimal * timeStep time units

models <- "underdamped"

betaList <- list(             # resource selection coefficients for the spatial covariates (cov_1, cov_2, ... cov_ncov, d2c)
  c(-4, 6, 5, -0.1))    

sigmaList <- list(      # diffusion (or speed) parameter
  2.5)

gamma <- 0.5 # friction parameter (smaller value -> more directional persistence); ignored unless model=="underdamped"

includeBarrier <- TRUE
if(includeBarrier) betaList <- lapply(betaList,function(x) c(x,-0.1)) # add d2coast covariate

## specify scale and spatial autocorrelation for covariates
sca <- 200 # bounding box scale for Langevin diffusion
covRange <- c(0.1,0.5) # lower and upper bounds for covariate spatial range parameter (lower has less spatial autocorrelation)
langRes <- 1 # cell resolution for Langevin diffusion simulation

## coastline placement (see simLand.R): the coast passes coastDist*udSD from the UD center (origin)
source("testing_info/simulations/simLand.R")
coastDist <- c(0.3, 1)   # in units of the d2c UD scale sqrt(sca / (2 |beta_d2c|))
landBuff <- 3            # MMPP mask keeps land cells within landBuff (coordinate units) of the coast

#' -----------------------------------------------------------------------------
#' Sightings (opportunistic / community-science observation process)
#' -----------------------------------------------------------------------------
meanSightVec <- c(1, 2, 5, 10, 20) # expected number of sightings per animal over its track
alpha1 <- 2                # effect of observer effort (0-1 scale) on log sighting rate:
# exp(alpha1) = ratio of sighting rates at an access point vs far from any access point
nPorts <- 3                # number of access points (harbours, ramps, towns) generating effort
portRadius <- 1.5          # access points are placed within portRadius*udSD of the UD center (in water)
portScale <- c(0.3, 0.6)   # range for the effort decay scale, in units of udSD
sightErrSD <- 0            # SD of observer reporting error (coordinate units); 0 = sighting reported in the true cell

#' -----------------------------------------------------------------------------
#' MMPP model (moveMMPP)
#' -----------------------------------------------------------------------------
mmppResVec <- c(5, 8)      # cell resolution of the MMPP grid (multiple of langRes)
mmppDomain <- "track"      # MMPP domain: "track" = extent of the true tracks (the study area; as obsExt in
# walk_sim_test.R), "sightings" = extent of the sightings only (what an analyst
# without telemetry would see; animals then spend time outside the domain)
mmppBuff <- 10             # buffer around the domain extent (coordinate units)
#' "mult"     : q_ij = exp(b0) * exp((x_j - x_i)'b)     (struc = "mult", norm = FALSE)  UD ~ exp(2 x'b) => beta = 2 b
#' "logistic" : q_ij = lambda * logistic((x_j - x_i)'b)  (struc = "logistic")           UD ~ exp(x'b)   => beta = b
#'              lambda = U*logistic(a0) (link "logit", bounded by U) or exp(a0) (link "log")
#' 'beta' columns of parMat are on the Langevin (UD) scale for both forms, so they are directly
#' comparable with the true beta; the raw MMPP estimates are kept in parMatRaw.
mmppForm <- "logistic"      # one of "mult", "logistic"
mmppForm <- match.arg(mmppForm, c("mult", "logistic"))
logisticLink <- "logit"     # "logistic" only: residency link, "logit" (rate bounded by U) or "log" (unbounded).
# With sparse sightings (intervals >> mixing time) the movement rate is weakly identified and,
# under "log", can drift upward without bound; the cost of each likelihood evaluation is
# proportional to rate * interval length, so the fit appears to hang. "logit" caps the rate at U.
logisticUmult <- 10         # "logistic" + "logit" only: U = logisticUmult * (2 D / h^2)
mmppClip <- 0               # optional cap on the total leaving rate of a cell (0 = none), see ?mmpp_control
eqPrec <- 1e-8              # uniformization precision (fit_mmpp eq_prec)
fitMaxTime <- 3600          # elapsed-time limit (seconds) per fit_mmpp call (Inf = none); a fit that times out
# is recorded (infoMat "timeouts") and the replicate is resimulated
fitMaxIter <- 200           # nlminb iteration limit (iter.max); eval.max = 2 * fitMaxIter
priorSD <- NA               # optional N(start, priorSD^2) weak prior on beta_q_r and beta_q_m via pen_fun
# (NA = none, i.e. pure MLE); e.g. 5 keeps the optimizer off flat ridges when sightings are sparse

nthreads <- 5
maxTries <- 20              # maximum number of resimulations per replicate before giving up

dir.create("testing_info/simulations/results", showWarnings = FALSE, recursive = TRUE)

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
  if (!is.null(water_mask)) cand <- cand[terra::values(water_mask, mat = FALSE)[cand] == 1]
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

# Sightings along the true (fine-scale) path: thinning of a Poisson process with rate
# lambda(s) = exp(alpha0 + alpha1 * effort(s)) evaluated on the fine effort raster.
simSightings <- function(track, effort, alpha0, alpha1, timeStep, sightErrSD = 0) {
  xy <- cbind(track$mu.x, track$mu.y)
  e <- terra::extract(effort, xy)[, 1]
  e[is.na(e)] <- min(terra::values(effort), na.rm = TRUE)
  lam <- exp(alpha0 + alpha1 * e)
  hit <- stats::runif(length(lam)) < 1 - exp(-lam * timeStep)
  out <- data.frame(id = track$id[hit], time = track$date[hit],
                    x = xy[hit, 1], y = xy[hit, 2])
  if (sightErrSD > 0) {
    out$x <- out$x + stats::rnorm(nrow(out), 0, sightErrSD)
    out$y <- out$y + stats::rnorm(nrow(out), 0, sightErrSD)
  }
  out
}

rastDF <- function(r, name = "value") {
  d <- terra::as.data.frame(r, xy = TRUE, na.rm = TRUE)
  names(d)[3] <- name
  d
}

#' -----------------------------------------------------------------------------
#' Simulation loop
#' -----------------------------------------------------------------------------
t0 <- as.POSIXct("2025-01-01 00:00:00", tz = "UTC")

for(ind in 1:length(sigmaList)){
  
  sigma <- sigmaList[[ind]]
  beta <- betaList[[ind]]
  
  ncov <- length(beta) - 1 - includeBarrier # number of spatial covariates to be generated using simCov
  
  # Covariates of the potential (beta order: cov1..cov3, d2c[, d2coast])
  covNames <- c(paste0("cov", 1:ncov), "d2c")
  potCovs <- covNames
  if(includeBarrier) potCovs <- c(potCovs, "d2coast")
  nbeta <- length(potCovs)
  
  for(model in models){
    
    #' -----------------------------------------------------------------------------
    #' Discretization & Stability Checks
    #' -----------------------------------------------------------------------------
    if (model == "underdamped") {
      exp_step <- (sigma / sqrt(2 * gamma)) * timeStep
      if ((gamma * timeStep) > 0.1) {
        warning(sprintf("Temporal instability risk: gamma * timeStep (%.3f) is large. Euler integration may be unstable. Consider decreasing timeStep.",
                        gamma * timeStep),immediate. = TRUE)
      }
    } else if (model == "overdamped") {
      exp_step <- sigma * sqrt((pi / 2) * timeStep)
    }
    step_ratio <- exp_step / langRes
    if (step_ratio > 0.25) {
      warning(sprintf(
        "Expected step length (%.4f) is large relative to langRes (%g). Consider decreasing timeStep or increasing langRes.",
        exp_step, langRes
      ), immediate. = TRUE)
    }
    
    # Long-run diffusion coefficient D of the simulated Langevin process (per axis, position units^2 / time):
    # overdamped D = sigma^2/2; underdamped D = sigma^2/gamma
    D_true <- if(model == "underdamped") sigma^2/gamma else sigma^2/2
    sigma_eq_true <- sqrt(2 * D_true)
    
    for(meanSight in meanSightVec){
      
      for(mmppRes in mmppResVec){
        
        if(mmppRes < langRes || abs(mmppRes/langRes - round(mmppRes/langRes)) > 1e-8)
          stop("mmppRes must be a multiple of langRes")
        
        parNames <- c(paste0("beta", 1:nbeta), "sigma_eq", "alpha0", "alpha1")
        parMat <- matrix(NA, nrow = nsims, ncol = length(parNames) + 3)
        colnames(parMat) <- c(parNames, "BA", "SchoenerD", "RMSE_log")
        seMat <- matrix(NA, nrow = nsims, ncol = length(parNames), dimnames = list(NULL, parNames))
        truthMat <- matrix(NA, nrow = nsims, ncol = length(parNames), dimnames = list(NULL, parNames))
        parMatRaw <- matrix(NA, nrow = nsims, ncol = 2 + 1 + nbeta)
        colnames(parMatRaw) <- c("beta_l0", "beta_l_effort", "beta_q_r", paste0("beta_q_m", 1:nbeta))
        infoMat <- matrix(NA, nrow = nsims, ncol = 12)
        colnames(infoMat) <- c("nSight", "nSighted", "nUsed", "nIntervals", "nDropped", "nCells",
                               "propInDomain", "fitTime", "convergence", "tries", "timeouts", "medMoves")
        # medMoves = median inter-sighting interval * true per-cell leaving rate (2D/h^2), i.e. the
        # expected number of cell moves between successive sightings; when it is much larger than
        # the number of moves needed to cross the domain, successive sightings are effectively
        # independent draws from the UD and the movement rate is (nearly) unidentifiable
        
        cur_params <- list(
          model = model,
          nsims = nsims,
          nbAnimals = nbAnimals,
          obsPerAnimal = obsPerAnimal,
          timeStep = timeStep,
          sigma = sigma,
          gamma = gamma,
          includeBarrier = includeBarrier,
          meanSight = meanSight,
          alpha1 = alpha1,
          sightErrSD = sightErrSD,
          sca = sca,
          langRes = langRes,
          mmppRes = mmppRes,
          mmppForm = mmppForm,
          mmppDomain = mmppDomain
        )
        if(mmppForm == "logistic"){
          cur_params$logisticLink <- logisticLink
          if(logisticLink == "logit") cur_params$logisticUmult <- logisticUmult
        }
        if(mmppClip > 0) cur_params$mmppClip <- mmppClip
        if(is.finite(priorSD)) cur_params$priorSD <- priorSD
        
        param_tags <- paste(names(cur_params), cur_params, sep = "=", collapse = "_")
        # keep file names under the 255-byte limit of most file systems (cur_params is saved in the file)
        if(nchar(param_tags) > 200)
          param_tags <- paste(abbreviate(names(cur_params), 4, named = FALSE), cur_params, sep = "=", collapse = "_")
        fileName <- paste0("testing_info/simulations/results/mmpp_sim_results_", param_tags, ".RData")
        
        print(cur_params)
        
        if(!file.exists(fileName)){
          
          #' -----------------------------------------------------------------------------
          #' Begin simulation here
          #' -----------------------------------------------------------------------------
          set.seed(1,kind="Mersenne-Twister",normal.kind="Inversion")
          for(isim in 1:nsims){
            
            message("Simulation ",isim)
            
            done <- FALSE
            tries <- 0
            timeouts <- 0
            while(!done && tries < maxTries){
              tries <- tries + 1
              if(tries > 1) message("    Retrying Simulation ", isim, " (attempt ", tries, ")")
              
              res <- tryCatch({
                
                #' --- 1. habitat, coastline and true tracks ------------------------------
                if(model=="underdamped"){
                  par <- list(beta=beta,sigma=sigma,gamma=gamma)
                } else {
                  par <- list(beta=beta,sigma=sigma)
                }
                
                spatialCovs <- list()
                for(i in 1:ncov) {
                  irange <- runif(1,covRange[1],covRange[2])
                  spatialCovs[[i]] <- simCov(sca = sca, res = langRes, irange=irange, sigma2 = 0.1, kappa = 1.5)
                  names(spatialCovs[[i]]) <- paste0("cov",i)
                }
                coords <- terra::crds(spatialCovs[[1]])
                dist2 <- (coords[, "x"]^2 + coords[, "y"]^2) / sca
                spatialCovs[[ncov + 1]] <- terra::setValues(spatialCovs[[1]][[1]], dist2)
                names(spatialCovs[[ncov + 1]]) <- "d2c"
                names(spatialCovs) <- covNames
                
                udSD <- sqrt(sca / (2 * abs(beta[ncov + 1])))   # d2c term: UD ~ N(0, udSD^2) per axis
                
                if(includeBarrier){
                  # simulate coastline (mainland + islands) through the animal's range
                  water <- simLand(spatialCovs$cov1, udSD = udSD, coastDist = coastDist)
                  barrier <- suppressMessages(prepBarrier(water))
                  spatialCovs$d2coast <- barrier
                } else {
                  barrier <- NULL
                  water <- NULL
                }
                
                trk <- suppressMessages(simLangevin(
                  model = model,
                  nbAnimals = nbAnimals,
                  obsPerAnimal = obsPerAnimal,
                  timeStep = timeStep,
                  par = par,
                  barrier = barrier,
                  spatialCovs = spatialCovs
                ))
                lambdaBar <- attr(trk, "lambda")
                
                #' --- 2. observer effort and sightings ---------------------------------
                effort <- makeEffort(spatialCovs$cov1, udSD, water)
                
                # calibrate alpha0 so that the expected number of sightings per animal is
                # meanSight: E[lambda] under the true UD times the track duration
                fullUD <- suppressMessages(getUD(spatialCovs, beta = beta, barrier = barrier,
                                                 lambda = lambdaBar, plot = FALSE, log = TRUE))
                pUD <- exp(terra::values(fullUD, mat = FALSE))
                pUD[is.na(pUD)] <- 0
                pUD <- pUD / sum(pUD)
                Tdur <- obsPerAnimal * timeStep
                alpha0 <- log(meanSight / Tdur) - log(sum(pUD * exp(alpha1 * terra::values(effort, mat = FALSE))))
                
                sight <- simSightings(trk, effort, alpha0, alpha1, timeStep, sightErrSD)
                # No minimum-sample-size check here: low-information replicates are kept, so the
                # results are not conditioned on "lucky" data. The only replicates that are
                # resimulated are those that cannot be fitted at all (process_data() stops when no
                # animal has >= 2 sightings).
                
                #' --- 3. MMPP grid (domain = sightings + mmppBuff) --------------------
                if(mmppDomain == "track"){
                  domExt <- terra::ext(min(trk$mu.x), max(trk$mu.x), min(trk$mu.y), max(trk$mu.y))
                } else {
                  domExt <- terra::ext(min(sight$x), max(sight$x), min(sight$y), max(sight$y))
                }
                domExt <- terra::intersect(domExt + mmppBuff, terra::ext(spatialCovs$cov1))
                aggFact <- round(mmppRes / langRes)
                # snap the domain to the coarse grid so that coarse cells are complete
                r0 <- terra::ext(spatialCovs$cov1)
                domExt <- terra::ext(
                  r0$xmin + floor((domExt$xmin - r0$xmin) / mmppRes) * mmppRes,
                  r0$xmin + ceiling((domExt$xmax - r0$xmin) / mmppRes) * mmppRes,
                  r0$ymin + floor((domExt$ymin - r0$ymin) / mmppRes) * mmppRes,
                  r0$ymin + ceiling((domExt$ymax - r0$ymin) / mmppRes) * mmppRes)
                domExt <- terra::intersect(domExt, r0)
                
                cropCovs <- lapply(spatialCovs, function(x) terra::crop(x, domExt))
                cropEffort <- terra::crop(effort, domExt)
                cropBarrier <- if(includeBarrier) terra::crop(barrier, domExt) else NULL
                cropWater <- if(includeBarrier) terra::ifel(terra::crop(water, domExt) > 0, 1, NA) else NULL
                
                # proportion of true locations inside the MMPP domain (diagnostic)
                inDom <- trk$mu.x >= domExt$xmin & trk$mu.x <= domExt$xmax &
                  trk$mu.y >= domExt$ymin & trk$mu.y <= domExt$ymax
                propInDomain <- mean(inDom)
                
                # coarse covariates (mean over fine cells)
                coarse <- function(x) if(aggFact > 1) terra::aggregate(x, fact = aggFact, fun = mean, na.rm = TRUE) else x
                cellData <- terra::rast(c(lapply(cropCovs[potCovs], coarse), list(coarse(cropEffort))))
                names(cellData) <- c(potCovs, "effort")
                
                maskRast <- NULL
                if(includeBarrier){
                  # Allowed cells: water plus land within landBuff of the coast (true locations can
                  # reach slightly inland, and coarse cells straddling the coast must be kept)
                  maskRast <- terra::ifel(cropBarrier > -landBuff, 1, NA)
                  if(aggFact > 1) maskRast <- terra::aggregate(maskRast, fact = aggFact, fun = max, na.rm = TRUE)
                }
                
                # sightings -> MMPP cells
                sight$cell <- terra::cellFromXY(cellData, cbind(sight$x, sight$y))
                ok <- !is.na(sight$cell)
                if(!is.null(maskRast)) ok <- ok & !is.na(terra::values(maskRast, mat = FALSE)[sight$cell])
                nDropped <- sum(!ok)
                if(nDropped > 0) message("    ", nDropped, " sighting(s) outside the allowed MMPP cells dropped")
                sight <- sight[ok, , drop = FALSE]
                sight$timestamp <- t0 + sight$time * 86400
                
                # animals with <= 1 sighting carry no information in the MMPP likelihood (it is
                # conditional on the first sighting) and are dropped by process_data()
                nPerAnimal <- table(factor(sight$id, levels = unique(trk$id)))
                nSighted <- sum(nPerAnimal >= 1)
                nUsed <- sum(nPerAnimal >= 2)
                nIntervals <- sum(pmax(nPerAnimal - 1, 0))
                if(nUsed == 0) stop("No animal with >= 2 sightings")
                proc <- suppressWarnings(process_data(sight[, c("id", "timestamp", "cell")],
                                                      cell_name = "cell", time_unit = "days"))
                ddl <- make_design_data(proc, cellData, rast_mask = maskRast)
                nCells <- nrow(ddl$q_r)
                
                #' --- 4. MMPP model specification and fit ----------------------------
                h <- mmppRes
                U <- NA
                lam0 <- 2 * D_true / h^2   # CTMC rate giving diffusion D (logistic form, b = 0)
                # starting value for detection from the raw sighting rate
                nS <- sum(!is.na(proc$cell))
                tS <- sum(as.numeric(proc$delta), na.rm = TRUE)
                startL <- c(log(max(nS / tS, 1e-6)), 0)
                
                if(mmppForm == "mult"){
                  for(v in potCovs) ddl$q_m[[paste0("d_", v)]] <- ddl$q_m[[v]] - ddl$q_m[[paste0("from_", v)]]
                  qmForm <- reformulate(paste0("d_", potCovs))
                  model_parameters <- mmpp_control(
                    lambda = mmpp_model(~ effort, link = "log"),
                    q_r = mmpp_model(~ 1, link = "log"),
                    q_m = mmpp_model(qmForm, link = "log"),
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
                medMoves <- median(dtInt) * (2 * D_true / h^2)
                
                # pen_fun is evaluated by fit_mmpp after every likelihood/gradient evaluation, so it
                # is used both for the optional weak prior and as the time-limit check. On timeout it
                # signals a condition of class "fitTimeout" (not "error"), which is not swallowed
                # by optimx's internal try() and therefore aborts fit_mmpp, including the Hessian.
                # (setTimeLimit() cannot be used: its error is caught by optimx's try() and the
                # Hessian is then still computed at the runaway parameter values.)
                idx <- 2 + seq_len(1 + nbeta)   # beta_q_r and beta_q_m (beta_l unpenalized)
                mu0 <- c(start$beta_q_r, start$beta_q_m)
                deadline <- Sys.time() + fitMaxTime
                penFun <- function(par){
                  if(Sys.time() > deadline)
                    stop(structure(class = c("fitTimeout", "condition"),
                                   list(message = "fitMaxTime exceeded", call = NULL)))
                  if(is.finite(priorSD)) sum(dnorm(par[idx], mu0, priorSD, log = TRUE)) else 0
                }
                
                # the time limit is checked between likelihood evaluations (a single evaluation
                # running in C++ is not interrupted)
                tFit <- system.time(
                  fit <- tryCatch(
                    suppressMessages(fit_mmpp(proc, ddl, model_parameters = model_parameters,
                                              start = start, nthreads = nthreads, eq_prec = eqPrec,
                                              pen_fun = penFun,
                                              control = list(maxit = fitMaxIter, maxfeval = 2 * fitMaxIter))),
                    fitTimeout = function(e){
                      timeouts <<- timeouts + 1
                      stop("MMPP fit exceeded fitMaxTime = ", fitMaxTime, " s (medMoves = ",
                           round(medMoves), ")")
                    })
                )[["elapsed"]]
                conv <- fit$opt$convergence
                if(is.null(fit$vcov) || any(!is.finite(diag(fit$vcov))) || any(diag(fit$vcov) <= 0))
                  stop("MMPP fit: Hessian not positive definite")
                
                list(trk = trk, sight = sight, proc = proc, fit = fit, ddl = ddl,
                     cropCovs = cropCovs, cropBarrier = cropBarrier, cropWater = cropWater,
                     cellData = cellData, maskRast = maskRast, effort = cropEffort,
                     lambdaBar = lambdaBar, alpha0 = alpha0, aggFact = aggFact,
                     nSighted = nSighted, nUsed = nUsed, nIntervals = nIntervals,
                     nDropped = nDropped, nCells = nCells, propInDomain = propInDomain,
                     tFit = tFit, conv = conv, h = h, U = U, medMoves = medMoves)
              }, error = function(e) e)
              
              if(inherits(res, "error")){
                message("    Simulation ", isim, " failed: ", conditionMessage(res))
                next
              }
              
              #' --- 5. estimates on the Langevin scale -----------------------------
              fit <- res$fit
              pm <- fit$data_list$par_map
              V <- fit$vcov
              b_l <- fit$par[pm$beta_l]; se_l <- sqrt(diag(V)[pm$beta_l])
              b_r <- fit$par[pm$beta_q_r]; se_r <- sqrt(diag(V)[pm$beta_q_r])
              b_m <- fit$par[pm$beta_q_m]; se_m <- sqrt(diag(V)[pm$beta_q_m])
              names(b_m) <- colnames(fit$data_list$X_q_m)
              if(length(b_m) != nbeta) {
                message("    Simulation ", isim, ": a movement covariate was dropped as constant; resimulating")
                next
              }
              
              if(mmppForm == "mult"){
                beta_mmpp <- 2 * b_m; se_beta <- 2 * se_m
                # D = exp(b0) h^2 => sigma_eq = h sqrt(2 exp(b0)); delta method on log scale
                sigma_eq <- res$h * sqrt(2 * exp(b_r)); se_sig <- sigma_eq * se_r / 2
              } else {
                beta_mmpp <- b_m; se_beta <- se_m
                if(logisticLink == "logit"){
                  lam_hat <- res$U * plogis(b_r)
                  dlam <- res$U * plogis(b_r) * (1 - plogis(b_r))
                } else {
                  lam_hat <- exp(b_r); dlam <- lam_hat
                }
                # D = (lambda/2) h^2 => sigma_eq = sqrt(2 D) = h sqrt(lambda)
                sigma_eq <- res$h * sqrt(lam_hat); se_sig <- res$h * dlam * se_r / (2 * sqrt(lam_hat))
              }
              
              #' --- 6. UD comparison on the MMPP grid ------------------------------
              # true Langevin UD on the fine grid of the domain, aggregated (summed) to MMPP cells
              trueUD <- suppressMessages(getUD(res$cropCovs, beta = beta, barrier = res$cropBarrier,
                                               lambda = res$lambdaBar, plot = FALSE, log = TRUE,
                                               maskRast = res$cropWater))
              trueFine <- exp(trueUD)
              trueFine[is.na(trueFine)] <- 0
              trueCoarse <- if(res$aggFact > 1) terra::aggregate(trueFine, fact = res$aggFact, fun = sum, na.rm = TRUE) else trueFine
              names(trueCoarse) <- "UD"
              
              ud <- tryCatch(get_lim_ud(fit), error = function(e) e)
              if(inherits(ud, "error")){
                message("    Simulation ", isim, ": get_lim_ud failed: ", conditionMessage(ud))
                next
              }
              mmppUD <- terra::rast(res$cellData[[1]]); names(mmppUD) <- "UD"
              mmppUD[ud$cell] <- ud$ud
              
              # compare on the MMPP cells (truth restricted to the same cells)
              trueCoarse <- terra::mask(trueCoarse, mmppUD)
              trueCoarse <- trueCoarse / terra::global(trueCoarse, "sum", na.rm = TRUE)[[1]]
              metrics <- rasterMetrics(mmppUD, trueCoarse)
              if(is.na(metrics["BA"])) {
                message("    Simulation ", isim, ": raster metrics evaluated to NA; resimulating")
                next
              }
              
              #' --- 7. store -----------------------------------------------------
              parMat[isim, ] <- c(beta_mmpp, sigma_eq, b_l, metrics)
              seMat[isim, ] <- c(se_beta, se_sig, se_l)
              truthMat[isim, ] <- c(beta, sigma_eq_true, res$alpha0, alpha1)
              parMatRaw[isim, ] <- c(b_l, b_r, b_m)
              infoMat[isim, ] <- c(nrow(res$sight), res$nSighted, res$nUsed, res$nIntervals, res$nDropped, res$nCells, res$propInDomain,
                                   res$tFit, res$conv, tries, timeouts, res$medMoves)
              done <- TRUE
              
              #' --- 8. plots -----------------------------------------------------
              udDF <- rbind(
                data.frame(rastDF(log(mmppUD), "log_UD"), what = paste0("MMPP UD (", mmppForm, ")")),
                data.frame(rastDF(log(trueCoarse), "log_UD"), what = "True UD"))
              udDF <- udDF[is.finite(udDF$log_UD), ]
              lims <- range(udDF$log_UD)
              
              p1 <- ggplot(udDF) +
                geom_raster(aes(x = x, y = y, fill = log_UD)) +
                scale_fill_viridis_c(name = "log(UD)", limits = lims, na.value = "transparent") +
                geom_point(aes(x = x, y = y), data = res$sight, col = "orange", size = 0.6) +
                facet_wrap(~what) + coord_equal() + theme_minimal() +
                labs(title = paste("Simulation", isim), x = NULL, y = NULL)
              
              effPlot <- if(includeBarrier) terra::mask(res$effort, res$cropWater) else res$effort
              p2 <- ggplot(rastDF(effPlot, "effort")) +
                geom_raster(aes(x = x, y = y, fill = effort)) +
                scale_fill_viridis_c(option = "magma", name = "effort") +
                #geom_path(aes(x = mu.x, y = mu.y, group = id), data = res$trk[seq(1, nrow(res$trk), by = 20), ],
                #          col = "grey80", linewidth = 0.2) +
                geom_point(aes(x = x, y = y), data = res$sight, col = "cyan", size = 0.6) +
                coord_equal(xlim = range(udDF$x), ylim = range(udDF$y)) + theme_minimal() #+
                #labs(subtitle = "Effort, paths, sightings", x = NULL, y = NULL)
              
              print(p1 + p2 + plot_layout(widths = c(2, 1)))
              
              cat("current (estimate / truth):\n")
              print(rbind(estimate = parMat[isim, parNames], truth = truthMat[isim, ], se = seMat[isim, ]))
              print(parMat[isim, c("BA", "SchoenerD", "RMSE_log")])
              print(infoMat[isim, ])
              cat("\n overall mean:\n")
              print(apply(parMat, 2, mean, na.rm = TRUE))
            }
            if(!done) warning("Simulation ", isim, " failed after ", maxTries, " attempts", immediate. = TRUE)
          }
          
          # 95% CI coverage of the truth
          coverage <- colMeans(abs(parMat[, parNames, drop = FALSE] - truthMat) <= 1.96 * seMat, na.rm = TRUE)
          print(coverage)
          
          save(parMat, seMat, truthMat, parMatRaw, infoMat, coverage, cur_params, file = fileName)
        } else {
          load(fileName)
          print(apply(parMat,2,mean,na.rm=TRUE))
          print(coverage)
        }
      }
    }
  }
}
