# -----------------------------------------------------------------------------
# run_pipeline.R
# Run from the project folder:  Rscript run_pipeline.R
# Required packages: dplyr, tidyr, ggplot2, survival, scales
# -----------------------------------------------------------------------------

source("R/simulate_data.R")
source("R/build_traits.R")
source("R/prepare_pedigree.R")
source("R/analysis.R")

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

# 1. Data (simulated; replace with a database extract for real analyses)
dat <- simulate_flock_data()

# 2. Traits
ewes <- build_all_traits(dat, min_years_in_flock = 3, recorded_prior_to_age = 2,
                         max_years_in_flock = 8)

# Basic checks before anything is written out
stopifnot(
  all(ewes$sex == "F"),
  all(ewes$TIF >= 0 & ewes$TIF <= 8),
  all(ewes$PL <= ewes$TIF, na.rm = TRUE),
  all(ewes$R_life1 <= ewes$R_life2, na.rm = TRUE)
)

# 3. Pedigree for animal models
pedigree <- prepare_pedigree(dat$animals[dat$animals$id %in% ewes$id, c("lpid", "sire", "dam")])

# 4. Analysis
summary_tbl <- trait_summary(ewes)
rates       <- stayability_rates(ewes)
km          <- km_by_flock(ewes)
cox         <- cox_model(ewes)
models      <- compare_models(ewes)

print(summary_tbl)
print(models)
print(round(km$median, 2))
print(summary(cox)$coefficients)

# 5. Outputs
write.csv(select(ewes, -sex), "outputs/ewe_traits.csv", row.names = FALSE)
write.csv(pedigree,     "outputs/pedigree.csv",          row.names = FALSE)
write.csv(summary_tbl,  "outputs/trait_summary.csv",     row.names = FALSE)
write.csv(rates,        "outputs/stayability_rates.csv", row.names = FALSE)
write.csv(models,       "outputs/model_comparison.csv",  row.names = FALSE)

ggsave("outputs/figures/km_survival_by_flock.png", plot_km(km),            width = 8, height = 5, dpi = 150)
ggsave("outputs/figures/stayability_rates.png",    plot_stayability(rates), width = 8, height = 5, dpi = 150)
ggsave("outputs/figures/time_in_flock.png",        plot_tif(ewes),          width = 9, height = 6, dpi = 150)

message("Done: ", nrow(ewes), " ewes in ", length(unique(ewes$CG)),
        " contemporary groups; outputs written to outputs/")
