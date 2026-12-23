# ==============================================================================
# Programa Monitora | hierarchical multi-species N-mixture model
# 01 - Fit model
# with long-format (flat indexing) likelihood
# author: Elildo Carvalho Jr @ICMBio/CENAP
#
# NB! requires model in txt file (scripts/model-20261201.txt)
# AI assistance: data-prep for flat-indexing refactoring,
# and debugging support by Gemini (Google); verified by author
# ==============================================================================


# ==============================================================================
# 1. load libraries, data
# ==============================================================================
rm(list = ls())

library(tidyverse)
library(jagsUI)

# load data (previously prepared)
data_long <- readRDS("data/data_long.rds")
# str(data_long)

data_mapped <- readRDS("data/data_mapped.rds")
units_df <- readRDS("data/units_df.rds")
pop_attr <- readRDS("data/pop_attr.rds")
pa_attr <- readRDS("data/pa_attr.rds")

jags_data <- readRDS("data/jags_data.rds")
str(jags_data)


# ==============================================================================
# 2. parameters to monitor and initial values
# ==============================================================================
params <- c(
  # core trends & state summaries
  "n", "r", "mu.r", "b0",
  
  # r[j] coefficients and hyperparameters
  "b0_r",
  "b_forest_loss", "b_area", "b_hunt", "b_pop_size", "b_body_mass",
  "b_mgmt", "b_troph", "b_threat",
  "sigma.pa.r", "sigma.sp.r", "sigma.r.resid",
  
  # abundance & detection hyperparameters
  "mu.a0.global", "sigma.a0.pa.global", "sigma.a0.sp.global",
  "mu.b0.global", "sigma.b0.pa.global", "sigma.b0.sp.global", "sigma.b0.resid",
  "mu.sigma.obs", "sigma.obs.sp",
  "eps_year"
  
  # PPC summaries
  #"y.rep", "exp_obs"
  #"fit.obs", "fit.rep", "bayesian.p"
)

# get largest count for each unit (ensures initial n >= max observed)
unit_max_y <- data_mapped |>
  group_by(unit_id) |>
  summarise(max_y = max(y, na.rm = TRUE), .groups = "drop")

unit_inits <- units_df |>
  left_join(unit_max_y, by = "unit_id") |>
  arrange(unit_id) |>
  mutate(init_n = pmax(max_y + 1L, 1L, na.rm = TRUE))

# inits <- function() {
#   list(
#     n            = unit_inits$init_n+2,
#     mu.a0.global = rnorm(1, 0, 0.5),
#     mu.b0.global = rnorm(1, 0, 0.5),
#     b0_r         = rnorm(1, 0, 0.2)
#   )
# }


inits <- function() {
  list(
    n                  = pmin(unit_inits$init_n, 140),
    mu.a0.global       = runif(1, 1.2, 1.6),
    sigma.a0.pa.global = runif(1, 0.1, 0.5),
    sigma.a0.sp.global = runif(1, 0.1, 0.4),
    sigma.a0.site      = runif(1, 0.2, 0.6),
    mu.b0.global       = rnorm(1, -2.5, 0.1),
    sigma.b0.sp.global = runif(1, 0.1, 0.5),
    sigma.b0.resid     = runif(1, 0.05, 0.2),
    mu.r.global        = rnorm(1, 0, 0.05),
    sigma.r.pa         = runif(1, 0.02, 0.15),
    sigma.r.sp         = runif(1, 0.02, 0.15),
    sigma.r.resid      = runif(1, 0.02, 0.15),
    sigma.obs          = runif(1, 0.30, 0.38),
    sigma.year.pa      = runif(jags_data$npa, 0.05, 0.3)
  )
}

inits()


# ==============================================================================
# 3. mcmc parameters (JAGS)
# ==============================================================================
ni <- 150000
nt <- 100
nb <- 50000

nc <- 3

# check number of posterior samples in results
((ni - nb) * nc) / nt

system.time(
  res <- jagsUI::jags(
    data               = jags_data,
    inits              = inits,
    parameters.to.save = params,
    model.file         = "scripts/nmix-model.txt",
    n.chains           = nc,
    n.thin             = nt,
    n.iter             = ni,
    n.burnin           = nb,
    parallel           = TRUE
  )
)


# save it
saveRDS(res, "results/res.rds")


# elapsed/3600
193842.97/3600
# model fitting took 53.8 hours
