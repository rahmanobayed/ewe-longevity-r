# Ewe longevity and survival analysis in R

A reproducible R workflow for deriving **survival (longevity) traits** from routine livestock recording data and analysing **how long ewes remain in the flock**. It is based on the methods from my PhD (University of New England, 2024), rebuilt here on simulated data because the original industry data are confidential.

**Author:** Dr Md Obayed Al Rahman · ORCID [0000-0002-2830-1951](https://orcid.org/0000-0002-2830-1951)

## The problem

Breeders rarely record *why* or *when* a ewe leaves the flock, so there is no direct survival measure. This workflow infers each ewe's time in flock from her last record of any kind (reproduction, wool or weight). It then applies data-quality rules so that incomplete recording does not bias the results.

## What the workflow does

| Step | Script | Method |
|---|---|---|
| 1. Simulate data | `R/simulate_data.R` | Flock recording tables with pedigree and genetic effects; ewes exit through an **age-dependent annual hazard** (a demographic process) and are **right-censored** at the last data extract |
| 2. Link records | `R/build_traits.R` | First and last record age for each ewe across three recording tables |
| 3. Quality control | `R/build_traits.R` | Removes cohorts too young to express longevity and **contemporary groups that began recording too late** (early exits would be invisible) |
| 4. Derive traits | `R/build_traits.R` | Time in flock (TIF), productive life, reproductive life (to first or second dry year), lifetime lambs born and weaned, **stayability** (survival to ages 3 to 7) with censoring handled |
| 5. Pedigree | `R/prepare_pedigree.R` | Adds missing parents, codes unknowns, orders parents before offspring for animal-model software such as ASReml |
| 6. Analysis | `R/analysis.R` | **Kaplan-Meier survival curves**, **Cox proportional hazards** model, stayability rates by age, model comparison with AIC |

## Run it

```r
install.packages(c("dplyr", "tidyr", "ggplot2", "survival", "scales"))
```
```bash
Rscript run_pipeline.R
```

Outputs are written to `outputs/`: trait file, pedigree, summary tables and figures (`outputs/figures/`).

## Outputs

- `km_survival_by_flock.png`: survival of ewes in the flock by age, with 95% confidence bands
- `stayability_rates.png`: proportion of ewes surviving to each age
- `time_in_flock.png`: distribution of time in flock by flock
- `model_comparison.csv`: AIC comparison of fixed-effect models for time in flock

## Relevance beyond sheep

The same building blocks (age-structured survival, censoring, hazard models and data-quality rules for messy operational records) underpin population, demographic and epidemiological models used in biosecurity and ecology.

## Notes

- All data are **simulated**. No industry, breeder or database information is included.
- Genetic parameters in the PhD were estimated with ASReml (licensed). This workflow prepares ASReml-ready trait and pedigree files but does not require ASReml.
- Reproductive life for the youngest cohorts is a lower bound, because ewes may still be in the flock at the last extract.

## Related publications

- Rahman, M.O.A., Brown, D.J. & Walkom, S.F. (2021). Defining longevity and estimating genetic parameters in Australian Merino ewes. *Proc. Assoc. Advmt. Anim. Breed. Genet.* 24, 312-315.
- Rahman, M.O.A. (2024). *Breeding for ewe longevity in Australian sheep.* PhD thesis, University of New England.
