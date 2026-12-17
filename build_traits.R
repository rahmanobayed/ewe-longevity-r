# -----------------------------------------------------------------------------
# build_traits.R
# Derives ewe longevity, reproductive-life and stayability (survival) traits
# from routine recording data, where the reason a ewe left the flock is not
# recorded. A ewe's time in flock is inferred from her last record of any kind.
# -----------------------------------------------------------------------------

library(dplyr)
library(tidyr)

# Age (days) at first and last record in one recording table
record_ages <- function(tbl, age_col, prefix) {
  tbl %>%
    group_by(id) %>%
    summarise(first = min(.data[[age_col]]), last = max(.data[[age_col]]), .groups = "drop") %>%
    rename_with(~ paste0(prefix, "_", .x), c(first, last))
}

# Step 1: link every ewe to her first and last record across all tables
link_record_ages <- function(dat) {
  dat$animals %>%
    select(id, lpid, sire, dam, flock, site, yob, birthtype, reartype, sex, damage) %>%
    left_join(record_ages(dat$repro,  "ageatlambing", "R"),  by = "id") %>%
    left_join(record_ages(dat$wool,   "age",          "W"),  by = "id") %>%
    left_join(record_ages(dat$weight, "age",          "Wt"), by = "id") %>%
    mutate(
      age_f_rec = pmin(R_first, W_first, Wt_first, na.rm = TRUE),
      age_l_rec = pmax(R_last,  W_last,  Wt_last,  na.rm = TRUE),
      btrt = case_when(
        birthtype == 1 & reartype == 1 ~ "11",
        birthtype == 1 & reartype <  1 ~ "10",
        birthtype >  1 & reartype == 1 ~ "21",
        birthtype >  1 & reartype <  1 ~ "20",
        birthtype >  1 & reartype >  1 ~ "22"
      ),
      damage_sq = damage^2,
      CG = paste(site, flock, yob, sep = "_")          # contemporary group
    )
}

# Step 2: data-quality filters
#  - females only, with records
#  - cohort old enough to express longevity by the last extract
#  - cohort recorded from early in life; otherwise early exits are invisible
#    and longevity would be biased upwards
filter_cohorts <- function(ewes, lastdrop, min_years_in_flock = 3, recorded_prior_to_age = 2) {
  ewes <- ewes %>%
    filter(sex == "F", !is.na(age_l_rec), yob <= lastdrop - min_years_in_flock)

  cg_ok <- ewes %>%
    group_by(CG) %>%
    summarise(min_first = min(age_f_rec), n = n(), .groups = "drop") %>%
    filter(min_first <= 365 * recorded_prior_to_age)

  dropped <- setdiff(unique(ewes$CG), cg_ok$CG)
  if (length(dropped) > 0) {
    message(length(dropped), " contemporary groups removed: recording started too late")
  }
  filter(ewes, CG %in% cg_ok$CG)
}

# Step 3: longevity traits, capped at the age when culling for age occurs
add_longevity <- function(ewes, max_years_in_flock = 8) {
  cap <- max_years_in_flock
  ewes %>%
    mutate(
      TIF = pmin(age_l_rec / 365, cap),                  # total time in flock (years)
      PL  = pmin(pmax(age_l_rec - 365, 0) / 365, cap)    # productive life from first joining
    )
}

# Step 4: reproductive life = years from first lambing (age 2) until the
# first (R_life1) or second (R_life2) dry year; missing years count as dry
add_reproductive_life <- function(ewes, repro) {
  rep_ind <- repro %>%
    filter(id %in% ewes$id, age >= 2) %>%
    select(id, age, fert)
  max_age <- max(rep_ind$age)

  rep_ind <- rep_ind %>%
    complete(id, age = 2:max_age, fill = list(fert = 0)) %>%
    arrange(id, age) %>%
    group_by(id) %>%
    mutate(ydry = cumsum(1 - fert))

  life1 <- rep_ind %>% filter(ydry <= 1) %>% summarise(R_life1 = max(age) - 2, .groups = "drop")
  life2 <- rep_ind %>% filter(ydry <= 2) %>% summarise(R_life2 = max(age) - 2, .groups = "drop")

  lifetime <- repro %>%
    filter(id %in% ewes$id) %>%
    group_by(id) %>%
    summarise(lifetime_nlb = sum(nlb, na.rm = TRUE),
              lifetime_nlw = sum(nlw, na.rm = TRUE), .groups = "drop")

  ewes %>%
    left_join(life1, by = "id") %>%
    left_join(life2, by = "id") %>%
    left_join(lifetime, by = "id")
}

# Step 5: stayability = survival to age k (binary 0/1).
# Set to NA where a cohort could not yet reach age k by the last extract
# (right censoring) or where no ewe in the contemporary group reached age k.
add_stayability <- function(ewes, lastdrop, ages = 3:7) {
  for (k in ages) {
    s <- paste0("S", k)
    ewes[[s]] <- as.integer(ewes$age_l_rec >= k * 365)
    ewes[[s]][ewes$yob + k > lastdrop] <- NA
  }
  ewes %>%
    group_by(CG) %>%
    mutate(across(all_of(paste0("S", ages)),
                  ~ if (all(is.na(.x)) || mean(.x, na.rm = TRUE) == 0) NA_integer_ else .x)) %>%
    ungroup()
}

# Survival-analysis view: time = years observed, event = left the flock
# before the last extract (otherwise right-censored)
add_survival_time <- function(ewes, lastdrop) {
  ewes %>%
    mutate(
      time_yrs = age_l_rec / 365,
      exited   = as.integer(yob + round(time_yrs) < lastdrop)
    )
}

build_all_traits <- function(dat, min_years_in_flock = 3, recorded_prior_to_age = 2,
                             max_years_in_flock = 8) {
  link_record_ages(dat) %>%
    filter_cohorts(dat$lastdrop, min_years_in_flock, recorded_prior_to_age) %>%
    add_longevity(max_years_in_flock) %>%
    add_reproductive_life(dat$repro) %>%
    add_stayability(dat$lastdrop) %>%
    add_survival_time(dat$lastdrop)
}
