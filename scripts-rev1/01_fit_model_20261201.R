# ==============================================================================
# Programa Monitora
# Analise de dados: Modelo multi-regiao, multi-especies, N-mixture
# Abordagem: tss (time for space substitution) com indexacao plana (flat indexing)
# Autor: Elildo Carvalho Jr @ICMBio/CENAP
# Data: 27 nov 2026
#
# NB! O modelo seat salvo como arquivo txt (ex.: scripts-rev1/model-20261127.txt).
#     Caso seja preciso editar o modelo, fazer diretamente no arquivo txt.
# ==============================================================================


# ==============================================================================
# 1. AMBIENTE E PACOTES
# ==============================================================================
rm(list = ls())

library(tidyverse)
library(jagsUI)

# Carregar dados previamente preparados
data_long <- readRDS("data-rev1/data_long.rds")
# str(data_long)

data_mapped <- readRDS("data-rev1/data_mapped.rds")
units_df <- readRDS("data-rev1/units_df.rds")
pop_attr <- readRDS("data-rev1/pop_attr.rds")
pa_attr <- readRDS("data-rev1/pa_attr.rds")

jags_data <- readRDS("data-rev1/jags_data.rds")
str(jags_data)



# ==============================================================================
# 2. PARAMETROS A MONITORAR E VALORES INICIAIS (INITS)
# ==============================================================================
params <- c(
  # Abundancia, deteccao e tendencia
  "n", "p", "r", "mu.r", "phi_avail", #"rho_bb", #"theta_avail",
  
  # Coeficientes e hiperparametros de r[j]
  "b0_r",
  "b_forest_loss", "b_area", "b_hunt", "b_pop_size", "b_body_mass",
  "b_mgmt", "b_troph", "b_threat",
  "sigma.pa.r", "sigma.sp.r", "sigma.r.resid",
  
  # Hiperparametros de abundancia e deteccao
  "mu.a0.global", "sigma.a0.global", "mu.a0.pa", "sigma.a0.pa",
  "mu.b0.global", "sigma.b0.global", 
  "sigma.obs.sp", "mu.sigma.obs", "sigma.b0.pa.global",
  "sigma.b0.sp.global", "sigma.b0.resid",
  
  # Ajuste do modelo (posterior predictive check)
  "fit.obs", "fit.rep", "bayesian.p", "y.rep",
  #"fit.ft.cap.obs", "fit.ft.cap.rep", "bayesian.p.ft.cap",
  #"fit.ft.unit.obs", "fit.ft.unit.rep", "bayesian.p.ft.unit",
  #"fit.ft.unit.cap.obs", "fit.ft.unit.cap.rep", "bayesian.p.ft.unit.cap",
  "y.rep", "exp_obs"
)

# Maior contagem observada por unidade (garante n inicial >= max observado)
unit_max_y <- data_mapped |>
  group_by(unit_id) |>
  summarise(max_y = max(y, na.rm = TRUE), .groups = "drop")

unit_inits <- units_df |>
  left_join(unit_max_y, by = "unit_id") |>
  arrange(unit_id) |>
  mutate(init_n = pmax(max_y + 1L, 1L, na.rm = TRUE))

inits <- function() {
  list(
    n            = unit_inits$init_n+2,
    #M_avail = jags_data$y+1,
    #z_avail      = rep(1L, jags_data$nobs),
    mu.a0.global = rnorm(1, 0, 0.5),
    mu.b0.global = rnorm(1, 0, 0.5),
    b0_r         = rnorm(1, 0, 0.2)
  )
}

inits()


# ==============================================================================
# 3. CONFIGURACAO E EXECUCAO DO MCMC (JAGS)
# ==============================================================================
# Parametros de teste rapido; ajustar para producao (ex.: ni = 100000) apos validar
# ni <- 250
# nt <- 1
# nb <- 20

# ni <- 5000
# nt <- 7
# nb <- 2000

ni <- 50000
nt <- 60
nb <- 2000

nc <- 3

# Tamanho previsto da amostra posterior total
((ni - nb) * nc) / nt

system.time(
  res <- jagsUI::jags(
    data               = jags_data,
    inits              = inits,
    parameters.to.save = params,
    model.file         = "scripts-rev1/model-20261201.txt",
    n.chains           = nc,
    n.thin             = nt,
    n.iter             = ni,
    n.burnin           = nb,
    parallel           = TRUE
  )
)


# salvar
saveRDS(res, "results-rev1/res2.rds")

# elapsed/3600
59837.66/3600
# model fitting took 29.6 hours
# using fedora linux in asus vivobook intel core i5


#----- GOF Chandler et al version-----

# Compute Unit-Level Winsorized Freeman–Tukey & Plot

# 1. Cap observation-level values at ft_cap (99.9th percentile = 9)
cap   <- jags_data$ft_cap
u_idx <- jags_data$unit_obs
n_u   <- jags_data$n_units

y_obs_cap <- pmin(jags_data$y, cap)            # length nobs
y_rep_cap <- pmin(res$sims.list$y.rep, cap)   # [n_iter, nobs]
exp_cap   <- pmin(res$sims.list$exp_obs, cap) # [n_iter, nobs]

# 2. Aggregate by sampling unit u = 1:n_units in exact numeric order
u_factor <- factor(u_idx, levels = seq_len(n_u))

y_u_obs <- as.numeric(tapply(y_obs_cap, u_factor, sum, default = 0))
y_u_obs[is.na(y_u_obs)] <- 0

# rowsum() on transposed matrices gives [n_units, n_iter] -> transpose to [n_iter, n_units]
y_u_rep <- t(rowsum(t(y_rep_cap), group = u_factor, reorder = FALSE))
exp_u   <- t(rowsum(t(exp_cap),   group = u_factor, reorder = FALSE))

# 3. Unit-level Freeman–Tukey discrepancy per MCMC draw
sqrt_y_obs <- matrix(sqrt(y_u_obs), nrow = nrow(exp_u), ncol = ncol(exp_u), byrow = TRUE)
sqrt_y_rep <- sqrt(y_u_rep)
sqrt_exp_u <- sqrt(exp_u)

ft_u_obs <- rowSums((sqrt_y_obs - sqrt_exp_u)^2)
ft_u_rep <- rowSums((sqrt_y_rep - sqrt_exp_u)^2)

p_ft_unit_cap <- mean(ft_u_rep >= ft_u_obs)

# 4. Summary table
ft_u_cap_summary <- data.frame(
  Metric = c("Winsorized Unit FT (observed)", "Winsorized Unit FT (replicated)", "Bayesian p-value"),
  Mean   = c(mean(ft_u_obs), mean(ft_u_rep), p_ft_unit_cap),
  SD     = c(sd(ft_u_obs), sd(ft_u_rep), sd(as.numeric(ft_u_rep >= ft_u_obs))),
  L95    = c(quantile(ft_u_obs, 0.025), quantile(ft_u_rep, 0.025), NA),
  U95    = c(quantile(ft_u_obs, 0.975), quantile(ft_u_rep, 0.975), NA)
)
print(ft_u_cap_summary, row.names = FALSE, digits = 4)

# 5. PPC scatter plot
lims <- range(c(ft_u_obs, ft_u_rep), na.rm = TRUE)
pad  <- diff(lims) * 0.03
lims <- c(lims[1] - pad, lims[2] + pad)

plot(
  ft_u_obs, ft_u_rep,
  pch  = 16,
  col  = rgb(0, 0, 0, 0.25),
  xlim = lims,
  ylim = lims,
  xlab = "Winsorized unit-level Freeman–Tukey (observed data)",
  ylab = "Winsorized unit-level Freeman–Tukey (replicated data)",
  main = sprintf("Winsorized Unit-Level FT PPC (Bayesian p = %.3f)", p_ft_unit_cap)
)
abline(0, 1, col = "red", lty = 2, lwd = 2)





#---- GOF -----

# compute Unit-Level Winsorized Freeman–Tukey & Plot

# 1. Cap observation-level values at ft_cap (99.9th percentile = 9)
cap <- jags_data$ft_cap
u_idx <- jags_data$unit_obs

y_obs_cap <- pmin(jags_data$y, cap)          # length nobs
y_rep_cap <- pmin(res$sims.list$y.rep, cap) # [n_iter, nobs]
exp_cap   <- pmin(res$sims.list$exp_obs, cap) # [n_iter, nobs]

# 2. Sum by sampling unit u (returns [n_iter, n_units] matrices)
# rowsum() groups rows, so transpose to sum across the nobs axis
y_u_obs <- as.numeric(tapply(y_obs_cap, u_idx, sum))
y_u_obs <- y_u_obs[seq_len(jags_data$n_units)]
y_u_obs[is.na(y_u_obs)] <- 0

y_u_rep <- t(rowsum(t(y_rep_cap), group = u_idx, reorder = TRUE))
exp_u   <- t(rowsum(t(exp_cap),   group = u_idx, reorder = TRUE))

# Match unit order if rowsum() sorted group labels alphabetically/numerically
unit_levels <- sort(unique(u_idx))
y_u_obs_aligned <- numeric(length(unit_levels))
y_u_obs_aligned[match(names(tapply(y_obs_cap, u_idx, sum)), unit_levels)] <-
  as.numeric(tapply(y_obs_cap, u_idx, sum))

# 3. Unit-level Freeman-Tukey discrepancy per MCMC draw
ft_u_obs <- rowSums(sweep((sqrt(exp_u)), 2, sqrt(y_u_obs_aligned), function(e, o) (o - e)^2))
ft_u_rep <- rowSums((sqrt(y_u_rep) - sqrt(exp_u))^2)

p_ft_unit_cap <- mean(ft_u_rep >= ft_u_obs)

# 4. Summary table
ft_u_cap_summary <- data.frame(
  Metric = c("Winsorized Unit FT (observed)", "Winsorized Unit FT (replicated)", "Bayesian p-value"),
  Mean   = c(mean(ft_u_obs), mean(ft_u_rep), p_ft_unit_cap),
  SD     = c(sd(ft_u_obs), sd(ft_u_rep), sd(as.numeric(ft_u_rep >= ft_u_obs))),
  L95    = c(quantile(ft_u_obs, 0.025), quantile(ft_u_rep, 0.025), NA),
  U95    = c(quantile(ft_u_obs, 0.975), quantile(ft_u_rep, 0.975), NA)
)
print(ft_u_cap_summary, row.names = FALSE, digits = 4)

# 5. PPC scatter plot
lims <- range(c(ft_u_obs, ft_u_rep), na.rm = TRUE)
pad  <- diff(lims) * 0.03
lims <- c(lims[1] - pad, lims[2] + pad)

plot(
  ft_u_obs, ft_u_rep,
  pch  = 16,
  col  = rgb(0, 0, 0, 0.25),
  xlim = lims,
  ylim = lims,
  xlab = "Winsorized unit-level Freeman–Tukey (observed data)",
  ylab = "Winsorized unit-level Freeman–Tukey (replicated data)",
  main = sprintf("Winsorized Unit-Level FT PPC (Bayesian p = %.3f)", p_ft_unit_cap)
)
abline(0, 1, col = "red", lty = 2, lwd = 2)



hist(res$Rhat$n)
abline(v = 1.1, lty = "dashed", lwd = 2, col = "red")

# Check which parameter blocks have Rhat > 1.1
sapply(res$Rhat, 
       function(x) c(max = max(x, na.rm = TRUE), 
                     prop_gt_1.1 = mean(x > 1.1, na.rm = TRUE))) |>
  round(2) |>
  t() |>
  as_tibble(rownames = "parameter") |>
  arrange(desc(prop_gt_1.1)) |>
  print(n=Inf)

# Compute Zero-Proportion PPC & Plot

y_obs <- jags_data$y          # length nobs
y_rep <- res$sims.list$y.rep  # [n_iter, nobs]

# 1. Observed and replicated proportion of zeros per MCMC draw
prop_zero_obs <- mean(y_obs == 0)
prop_zero_rep <- rowMeans(y_rep == 0)

# Two-sided Bayesian p-value (and directional checks)
p_zero_two_sided <- 2 * min(mean(prop_zero_rep >= prop_zero_obs),
                            mean(prop_zero_rep <= prop_zero_obs))
p_zero_two_sided <- min(1, p_zero_two_sided)

# 2. Summary table
zero_ppc_summary <- data.frame(
  Metric = c("Proportion of zeros (observed)",
             "Proportion of zeros (replicated)",
             "Two-sided Bayesian p-value"),
  Mean   = c(prop_zero_obs,
             mean(prop_zero_rep),
             p_zero_two_sided),
  SD     = c(NA_real_,
             sd(prop_zero_rep),
             NA_real_),
  L95    = c(NA_real_,
             quantile(prop_zero_rep, 0.025),
             NA_real_),
  U95    = c(NA_real_,
             quantile(prop_zero_rep, 0.975),
             NA_real_)
)
print(zero_ppc_summary, row.names = FALSE, digits = 4)

# 3. Histogram / density plot of replicated vs. observed zero proportion
xlims <- range(c(prop_zero_rep, prop_zero_obs), na.rm = TRUE)
pad   <- diff(xlims) * 0.05
xlims <- c(xlims[1] - pad, xlims[2] + pad)

hist(
  prop_zero_rep,
  breaks = 30,
  col    = rgb(0.3, 0.5, 0.8, 0.45),
  border = "grey30",
  xlim   = xlims,
  xlab   = "Proportion of zero counts",
  main   = sprintf("Zero-Proportion PPC (Two-sided Bayesian p = %.3f)", p_zero_two_sided)
)
abline(v = prop_zero_obs, col = "red", lwd = 2, lty = 2)
legend(
  "topleft",
  legend = c("Replicated draws", "Observed proportion"),
  fill   = c(rgb(0.3, 0.5, 0.8, 0.45), NA),
  border = c("grey30", NA),
  lty    = c(NA, 2),
  lwd    = c(NA, 2),
  col    = c(NA, "red"),
  bty    = "n"
)

#traceplot(res, parameter = "n")
#traceplot(res, parameter = "r")
#traceplot(res, parameter = "p")

# check n
str(res$sims.list$n)
hist(res$sims.list$n)
hist(res$n.eff$n)
#hist(res$sims.list$n, xlim = c(0,100))

test <- units_df |>
  left_join(pop_attr[,c(1,2,4)], by = c("pa", "pop")) |>
  left_join(data_long$pa_indexes[,c(3,2)] |> distinct(), by = "pa") |>
  mutate(n = apply(res$sims.list$n, 2, mean),
         n_median = apply(res$sims.list$n, 2, median),
         n_max = apply(res$sims.list$n, 2, max)) |>
  select(#pa,pop,
    pa_name,species, n, n_median, n_max) |>
  print()

test |> arrange(desc(n))
test |> arrange(desc(n_median))
test |> arrange(desc(n_max))

test |>
  group_by(pa_name, species) |>
  summarise(n = mean(n)) |>
  arrange(desc(n))
test |>
  group_by(pa_name, species) |>
  summarise(n_max_mean = mean(n_max)) |>
  arrange(desc(n_max_mean))

par(mfrow = c(1,2))
hist(test$n, main = "mean n for pa-pop combo")
hist(test$n_max, main = "max n for pa-pop combo")
dev.off()


#-----  check p
str(res$sims.list$p)
hist(res$sims.list$p)
#hist(res$sims.list$p, xlim = c(0,0.1), breaks = 100)
hist(res$n.eff$p)
hist(res$Rhat$p)

# check r
str(res$sims.list$r)
hist(res$sims.list$r)
hist(res$Rhat$r)

# check phi_avail
# str(res$sims.list$phi_avail)
# hist(res$sims.list$phi_avail)
# hist(res$Rhat$phi_avail)


# # Helper to aggregate a [n_iter, nobs] matrix by group using sum, mean, or median
# agg_mat <- function(mat, grp, fun = c("sum", "mean", "median")) {
#   fun <- match.arg(fun)
#   if (fun == "sum") {
#     return(t(rowsum(t(mat), group = grp, reorder = TRUE)))
#   }
#   lvls <- levels(grp)
#   out  <- matrix(NA_real_, nrow = nrow(mat), ncol = length(lvls))
#   for (j in seq_along(lvls)) {
#     idx <- which(grp == lvls[j])
#     sub <- mat[, idx, drop = FALSE]
#     out[, j] <- if (fun == "mean") rowMeans(sub) else apply(sub, 1, median)
#   }
#   out
# }
# 
# agg_vec <- function(vec, grp, fun = c("sum", "mean", "median")) {
#   fun <- match.arg(fun)
#   as.numeric(tapply(vec, grp, FUN = get(fun)))
# }
# 
# grp <- as.factor(u_idx) # or ppy_group
# 
# for (f in c("sum", "mean", "median")) {
#   yo_g <- agg_vec(y_obs_cap, grp, f)
#   yr_g <- agg_mat(y_rep_cap, grp, f)
#   eo_g <- agg_mat(exp_cap,   grp, f)
#   
#   yo_mat <- matrix(yo_g, nrow = nrow(yr_g), ncol = ncol(yr_g), byrow = TRUE)
#   ft_o   <- rowSums((sqrt(yo_mat) - sqrt(eo_g))^2)
#   ft_r   <- rowSums((sqrt(yr_g) - sqrt(eo_g))^2)
#   
#   cat(sprintf("%-6s -> obs FT: %.2f | rep FT: %.2f | Bayesian p: %.3f\n",
#               f, mean(ft_o), mean(ft_r), mean(ft_r >= ft_o)))
# }
