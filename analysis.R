# -----------------------------------------------------------------------------
# analysis.R
# Summaries, survival analysis, model comparison and figures.
# -----------------------------------------------------------------------------

library(dplyr)
library(tidyr)
library(ggplot2)
library(survival)

theme_set(theme_minimal(base_size = 13))

# Descriptive statistics for each trait
trait_summary <- function(ewes, traits = c("TIF", "PL", "R_life1", "R_life2",
                                           "lifetime_nlb", "lifetime_nlw")) {
  ewes %>%
    select(all_of(traits)) %>%
    pivot_longer(everything(), names_to = "trait", values_to = "value") %>%
    filter(!is.na(value)) %>%
    group_by(trait) %>%
    summarise(n = n(), mean = mean(value), sd = sd(value),
              min = min(value), max = max(value), .groups = "drop") %>%
    mutate(across(c(mean, sd, min, max), ~ round(.x, 2)))
}

# Proportion of ewes surviving to each age (stayability rate), by flock
stayability_rates <- function(ewes, ages = 3:7) {
  ewes %>%
    select(flock, all_of(paste0("S", ages))) %>%
    pivot_longer(-flock, names_to = "age", values_to = "stay") %>%
    filter(!is.na(stay)) %>%
    mutate(age = as.integer(sub("S", "", age))) %>%
    group_by(flock, age) %>%
    summarise(n = n(), survival_rate = mean(stay), .groups = "drop")
}

# Kaplan-Meier survival curves by flock, with right censoring
km_by_flock <- function(ewes) {
  fit <- survfit(Surv(time_yrs, exited) ~ flock, data = ewes)
  s <- summary(fit, times = seq(0, 10, by = 0.25), extend = TRUE)
  list(
    fit    = fit,
    curves = data.frame(flock = sub("flock=", "", as.character(s$strata)),
                        time = s$time, surv = s$surv,
                        lower = s$lower, upper = s$upper),
    median = summary(fit)$table[, "median"]
  )
}

# Cox proportional hazards model: do reproduction and birth type change exit risk?
cox_model <- function(ewes) {
  coxph(Surv(time_yrs, exited) ~ btrt + damage + strata(flock), data = ewes)
}

# Compare fixed-effect models for time in flock using AIC
compare_models <- function(ewes) {
  d <- ewes %>% filter(!is.na(btrt), !is.na(R_life1), !is.na(lifetime_nlw))
  models <- list(
    base          = TIF ~ btrt + CG + damage + damage_sq,
    plus_Rlife1   = TIF ~ btrt + CG + damage + damage_sq + R_life1,
    plus_nlw      = TIF ~ btrt + CG + damage + damage_sq + lifetime_nlw,
    plus_both     = TIF ~ btrt + CG + damage + damage_sq + R_life1 + lifetime_nlw
  )
  fits <- lapply(models, lm, data = d)
  data.frame(
    model     = names(fits),
    n         = vapply(fits, nobs, numeric(1)),
    r_squared = round(vapply(fits, function(m) summary(m)$r.squared, numeric(1)), 3),
    AIC       = round(vapply(fits, AIC, numeric(1)), 1),
    row.names = NULL
  ) %>%
    mutate(delta_AIC = AIC - min(AIC)) %>%
    arrange(AIC)
}

# ---- Figures -----------------------------------------------------------------
plot_km <- function(km) {
  ggplot(km$curves, aes(time, surv, colour = flock, fill = flock)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.12, colour = NA) +
    geom_step(linewidth = 0.8) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    labs(title = "Ewe survival in the flock (Kaplan-Meier)",
         subtitle = "Right-censored at the last data extract; shaded bands are 95% confidence intervals",
         x = "Age (years)", y = "Ewes remaining in flock", colour = "Flock", fill = "Flock")
}

plot_stayability <- function(rates) {
  ggplot(rates, aes(age, survival_rate, colour = flock)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    labs(title = "Stayability: proportion of ewes surviving to each age",
         x = "Age (years)", y = "Survival rate", colour = "Flock")
}

plot_tif <- function(ewes) {
  ggplot(ewes, aes(TIF, fill = flock)) +
    geom_histogram(binwidth = 0.5, colour = "white", alpha = 0.85) +
    facet_wrap(~ flock) +
    labs(title = "Distribution of time in flock (TIF)",
         subtitle = "Capped at 8 years, when ewes are culled for age",
         x = "Time in flock (years)", y = "Number of ewes") +
    theme(legend.position = "none")
}
