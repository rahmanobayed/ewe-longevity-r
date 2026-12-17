# -----------------------------------------------------------------------------
# simulate_data.R
# Simulates sheep flock recording data with the same structure as a national
# genetic evaluation database (animals, reproduction, wool and weight tables).
#
# The real analysis used confidential industry data. These simulated data let
# anyone reproduce the workflow. Ewe exit from the flock follows an
# age-dependent annual hazard, so the data behave like a real ageing population.
# -----------------------------------------------------------------------------

simulate_flock_data <- function(n_flocks      = 6,
                                years         = 2003:2015,
                                lambs_per_cg  = 120,
                                sires_per_flk = 12,
                                lastdrop      = 2018,
                                late_start    = "FLK06",  # flock that only starts recording at age 3
                                seed          = 2024) {
  set.seed(seed)

  flocks <- sprintf("FLK%02d", seq_len(n_flocks))
  site_of_flock <- setNames(rep(c("SITE_A", "SITE_B"), length.out = n_flocks), flocks)
  flock_effect  <- setNames(rnorm(n_flocks, 0, 0.25), flocks)   # management differences

  # ---- Base animals: sires and dams with unknown parents -------------------
  sires <- data.frame(
    lpid  = sprintf("S%05d", seq_len(n_flocks * sires_per_flk)),
    flock = rep(flocks, each = sires_per_flk),
    bv    = rnorm(n_flocks * sires_per_flk, 0, 0.35),
    stringsAsFactors = FALSE
  )
  n_dams <- n_flocks * 400
  dams <- data.frame(
    lpid  = sprintf("D%05d", seq_len(n_dams)),
    flock = rep(flocks, each = 400),
    bv    = rnorm(n_dams, 0, 0.35),
    stringsAsFactors = FALSE
  )

  # ---- Lambs: one contemporary group per flock x year of birth -------------
  grid <- expand.grid(flock = flocks, yob = years, stringsAsFactors = FALSE)
  n_tot <- nrow(grid) * lambs_per_cg
  animals <- data.frame(
    id    = seq_len(n_tot),
    lpid  = sprintf("A%06d", seq_len(n_tot)),
    flock = rep(grid$flock, each = lambs_per_cg),
    yob   = rep(grid$yob,   each = lambs_per_cg),
    stringsAsFactors = FALSE
  )
  animals$site <- unname(site_of_flock[animals$flock])

  pick_parent <- function(pool, flk) {
    vapply(flk, function(f) sample(pool$lpid[pool$flock == f], 1), character(1))
  }
  animals$sire <- pick_parent(sires, animals$flock)
  animals$dam  <- pick_parent(dams,  animals$flock)

  # Additive genetic value for longevity: parent average + Mendelian sampling
  sire_bv <- setNames(sires$bv, sires$lpid)
  dam_bv  <- setNames(dams$bv,  dams$lpid)
  animals$bv <- 0.5 * sire_bv[animals$sire] + 0.5 * dam_bv[animals$dam] +
    rnorm(n_tot, 0, sqrt(0.5) * 0.35)

  animals$sex       <- sample(c("F", "M"), n_tot, replace = TRUE)
  animals$birthtype <- sample(1:2, n_tot, replace = TRUE, prob = c(0.65, 0.35))
  animals$reartype  <- ifelse(animals$birthtype == 1,
                              sample(0:1, n_tot, replace = TRUE, prob = c(0.08, 0.92)),
                              sample(0:2, n_tot, replace = TRUE, prob = c(0.05, 0.25, 0.70)))
  animals$damage    <- sample(2:7, n_tot, replace = TRUE)          # dam age at lambing (years)
  animals$birthdate <- as.Date(paste0(animals$yob, "-08-15")) + sample(-20:20, n_tot, replace = TRUE)

  # ---- Ewe exit: age-dependent annual hazard (demographic process) ---------
  # P(exit during year a) = logistic(-2.4 + 0.45 * (a - 1) + flock effect - genetic value)
  exit_age <- rep(10L, n_tot)                      # survivors are culled for age at 10
  alive    <- rep(TRUE, n_tot)
  for (a in 1:9) {
    p_exit <- plogis(-2.4 + 0.45 * (a - 1) + flock_effect[animals$flock] - animals$bv)
    leave  <- alive & (runif(n_tot) < p_exit)
    exit_age[leave] <- a
    alive[leave] <- FALSE
  }
  # Observation stops at the last data extract (right censoring)
  animals$true_exit_age <- exit_age
  last_obs_age <- pmin(exit_age, lastdrop - animals$yob)

  # ---- Recording tables (females only, as in the ewe analysis) -------------
  fem <- animals[animals$sex == "F", ]
  fem_last <- last_obs_age[animals$sex == "F"]
  first_wool_age <- ifelse(fem$flock == late_start, 3, 1)

  make_records <- function(ages_list, ids) {
    data.frame(id = rep(ids, lengths(ages_list)), age_yr = unlist(ages_list))
  }

  wool_ages <- Map(function(f, l) if (l >= f) seq(f, l) else integer(0), first_wool_age, fem_last)
  wool <- make_records(wool_ages, fem$id)
  wool$age <- wool$age_yr * 365 + sample(-30:30, nrow(wool), replace = TRUE)   # days
  wool$gfw <- round(rnorm(nrow(wool), 4.5, 0.6), 2)                           # greasy fleece weight

  wt_ages <- Map(function(f, l) if (l >= f) seq(f, l) else integer(0), first_wool_age, fem_last)
  weight <- make_records(wt_ages, fem$id)
  weight$age <- weight$age_yr * 365 + sample(-30:30, nrow(weight), replace = TRUE)
  weight$wt  <- round(rnorm(nrow(weight), 55, 7), 1)

  rep_ages <- lapply(fem_last, function(l) if (l >= 2) seq(2, l) else integer(0))
  repro <- make_records(rep_ages, fem$id)
  names(repro)[names(repro) == "age_yr"] <- "age"
  repro$ageatlambing <- repro$age * 365 + sample(-15:15, nrow(repro), replace = TRUE)
  repro$fert <- rbinom(nrow(repro), 1, 0.85)
  repro$nlb  <- ifelse(repro$fert == 1, sample(1:2, nrow(repro), replace = TRUE, prob = c(0.7, 0.3)), 0)
  repro$nlw  <- ifelse(repro$nlb > 0, rbinom(nrow(repro), repro$nlb, 0.86), 0)

  wool$age_yr   <- NULL
  weight$age_yr <- NULL

  list(animals = animals, repro = repro, wool = wool, weight = weight,
       sires = sires, dams = dams, lastdrop = lastdrop)
}
