# ==============================================================================
# Programa Monitora | hierarchical multi-species N-mixture model
# 02 - Compute LPI from MCMC draws
# author: Elildo Carvalho Jr @ICMBio/CENAP
#
# NB! this code assumes model results and input data from part 01 are already loaded
# AI assistance: Initial code draft and commenting by Gemini
# (Google) per author instructions; scientific design, validation, and final
# responsibility remain with the author.
# ==============================================================================


#----- load libraries

library(dplyr)
library(tidyr)
library(zoo)
library(patchwork)

# quick data check
units_df |> 
  distinct(pa, pop, pa_pop_id, sp_idx) |> 
  count(pa, sp_idx) |> filter(n > 1)

# another data check
units_df |>
  distinct(pa, pop, sp_idx) |>
  count(pa, pop) |> 
  filter(n > 1)


#----- compute LPI

# extract posterior abundance draws: rows = MCMC iterations, cols = monitoring units/transects
n_draws <- res$sims.list$n # matrix: [n_iter, n_units]
n_iter  <- nrow(n_draws)

# I. map each unit row to (pa, sp_idx, year)
# adds a 1-based column index (u) matching n_draws 
# and converts relative year to calendar year
units_meta <- units_df |>
  mutate(
    u    = row_number(),
    year = year + 2013
  )

# define unique population series (pa, sp_idx) observed in each year
series_keys <- units_meta |>
  distinct(pa, sp_idx, year) |>
  arrange(pa, sp_idx, year)

# II. Aggregate abundance across transect units 
# within each (pa, sp_idx, year) per MCMC draw
# returns matrix [n_iter, n_series_year] aligned with series_keys
# shape: matrix [n_iter, n_series_year]
pop_year_draws <- vapply(
  seq_len(nrow(series_keys)),
  function(k) {
    # find all unit columns belonging to this series-year combination
    cols <- units_meta |>
      filter(
        pa     == series_keys$pa[k],
        sp_idx == series_keys$sp_idx[k],
        year   == series_keys$year[k]
      ) |>
      pull(u)
    
    # mean density/abundance across units per draw
    rowMeans(n_draws[, cols, drop = FALSE]) # for total abundance, use rowSums()
  },
  FUN.VALUE = numeric(n_iter)
)

# III. compute LPI per MCMC draw
# with interior-only linear interpolation of log10(N + offset)
compute_lpi_draws <- function(keys_df, pop_year_draws, offset = 1) {
  all_years <- sort(unique(keys_df$year))
  n_iter    <- nrow(pop_year_draws)
  series_id <- paste(keys_df$pa, keys_df$sp_idx, sep = "_")
  uniq_ser  <- unique(series_id)
  
  col_meta <- keys_df |>
    mutate(col_idx = row_number(), ser = series_id)
  
  # output matrix: [n_iter, n_years]
  lpi_mat <- matrix(NA_real_, nrow = n_iter, ncol = length(all_years))
  colnames(lpi_mat) <- as.character(all_years)
  
  for (m in seq_len(n_iter)) {
    # populate a wide series-by-year matrix for draw m
    logN_mat <- matrix(
      NA_real_,
      nrow = length(uniq_ser),
      ncol = length(all_years),
      dimnames = list(uniq_ser, as.character(all_years))
    )
    
    # offset prevents log10(0), fill only observed series-year cells
    vals_m <- log10(pop_year_draws[m, ] + offset)
    for (r_i in seq_len(nrow(col_meta))) {
      logN_mat[col_meta$ser[r_i], as.character(col_meta$year[r_i])] <- vals_m[r_i]
    }
    
    # interpolate interior missing years only (na.rm = FALSE avoids extrapolation)
    logN_interp <- t(apply(logN_mat, 1, function(v) {
      zoo::na.approx(v, x = all_years, na.rm = FALSE)
    }))
    colnames(logN_interp) <- as.character(all_years)
    
    # compute mean log10 change (d_t) across active series for each consecutive year step
    mean_d_vec <- rep(NA_real_, length(all_years) - 1)
    for (t_idx in 2:length(all_years)) {
      d_t <- logN_interp[, t_idx] - logN_interp[, t_idx - 1]
      if (any(!is.na(d_t))) {
        mean_d_vec[t_idx - 1] <- mean(d_t, na.rm = TRUE)
      }
    }
    
    # reconstruct index anchored at 1 in the first year (chain-based geometric mean index)
    lpi_vec <- numeric(length(all_years))
    lpi_vec[1] <- 1
    cum_d <- 0
    for (t_idx in 2:length(all_years)) {
      if (!is.na(mean_d_vec[t_idx - 1])) {
        cum_d <- cum_d + mean_d_vec[t_idx - 1]
      }
      lpi_vec[t_idx] <- 1 * (10^cum_d)
    }
    lpi_mat[m, ] <- lpi_vec
  }
  
  lpi_mat
}

# IV. full LPI and early-cohort sensitivity check (using pa + sp_idx)
# baseline index using all observed (pa, sp_idx) series
lpi_full <- compute_lpi_draws(series_keys, pop_year_draws, offset = 1)

# restrict to populations present in the baseline year to test turnover/entry effects
first_yr <- min(series_keys$year)
early_pops <- series_keys |>
  filter(year == first_yr) |>
  distinct(pa, sp_idx)

keep_cols <- which(
  paste(series_keys$pa, series_keys$sp_idx) %in%
    paste(early_pops$pa, early_pops$sp_idx)
)

# check early pops (how many)
early_pops

# recompute LPI for the early-cohort subset
lpi_early_cohort <- compute_lpi_draws(
  series_keys[keep_cols, , drop = FALSE],
  pop_year_draws[, keep_cols, drop = FALSE],
  offset = 1
)

# summarize posterior mean and 95% credible intervals for side-by-side comparison
lpi_comparison <- tibble(
  year           = as.integer(colnames(lpi_full)),
  full_mean      = colMeans(lpi_full),
  full_l95       = apply(lpi_full, 2, quantile, 0.025),
  full_u95       = apply(lpi_full, 2, quantile, 0.975),
  early_coh_mean = colMeans(lpi_early_cohort),
  early_coh_l95  = apply(lpi_early_cohort, 2, quantile, 0.025),
  early_coh_u95  = apply(lpi_early_cohort, 2, quantile, 0.975)
)

lpi_comparison

lpi_comparison |>
  filter(year == max(year)) |>
  print() |>
  mutate(across(where(is.numeric) & !year, \(x) 1 - x)) |>
  round(2)

# plot LPI
lpi_all <- lpi_comparison |>
  ggplot(aes(x = year, y = full_mean)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4, alpha = 0.8) +
  geom_line(aes(x = year, y = full_mean), linewidth = 0.5) +
  geom_point(aes(x = year, y = full_mean),  shape = 21,
             fill = "black", size = 2,
             stroke = 3, color = "white") +#alpha("#2b6cb0", 0.2)) +
  # geom_ribbon(aes(ymin = lower80, ymax = upper80),
  #             fill = "#2b6cb0", alpha = 0.4) +
  geom_ribbon(aes(ymin = full_l95, ymax = full_u95),
              fill = "#2b6cb0", alpha = 0.2) +
  scale_x_continuous(breaks = scales::breaks_pretty(n=5)) +
  #ylim(0,NA) +
  ylim(0.7,1.2) +
  xlab("") +
  ylab("LPI (2014 = 1)") +
  #theme_classic() +
  theme_bw() +
  theme(axis.text = element_text(size = 12)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
lpi_all

ggsave(plot = last_plot(),
       scale = 4,
       units = "cm",
       width = 8,
       height = 6,
       dpi = 300,
       "results/lpi.jpeg")
# common recommendation: widths 6-8 cm (single column) or 16-18 cm (double column)
#maximum height of around 27 cm


# plot LPI for early cohort only
lpi_early <- lpi_comparison |>
  ggplot(aes(x = year, y = early_coh_mean)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4, alpha = 0.8) +
  geom_line(aes(x = year, y = early_coh_mean), linewidth = 0.5) +
  geom_point(aes(x = year, y = early_coh_mean),  shape = 21,
             fill = "black", size = 2,
             stroke = 3, color = "white") +#alpha("#2b6cb0", 0.2)) +
  # geom_ribbon(aes(ymin = lower80, ymax = upper80),
  #             fill = "#2b6cb0", alpha = 0.4) +
  geom_ribbon(aes(ymin = early_coh_l95, ymax = early_coh_u95),
              fill = "#2b6cb0", alpha = 0.2) +
  scale_x_continuous(breaks = scales::breaks_pretty(n=5)) +
  #ylim(0,NA) +
  ylim(0.7,1.2) +
  xlab("") +
  #ylab("LPI (2014 = 1)") +
  ylab("") +
  #theme_classic() +
  theme_bw() +
  theme(axis.text = element_text(size = 12)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

lpi_early

ggsave(plot = last_plot(),
       scale = 4,
       units = "cm",
       width = 8,
       height = 6,
       dpi = 300,
       "results/lpi_early_coh.jpeg")


# plot LPI multipanel
tag_theme <- theme(
  plot.tag.location = "panel",
  plot.tag.position = c(0.98, 0.96), # x near 1 = right, y near 1 = top
  plot.tag          = element_text(hjust = 1, vjust = 1, face = "bold", size = 12)
)

((lpi_all + labs(tag = "A") + tag_theme) |
    (lpi_early + labs(tag = "B") + tag_theme)) +
  plot_layout(widths = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom")

ggsave(plot = last_plot(),
       scale = 4,
       units = "cm",
       width = 6,
       height = 3,
       dpi = 300,
       "results/lpi_multipanel.jpeg")

#----- some additional checks

# A. check distribution of r (and r_pa / r_sp) posterior means
r_sum <- res$summary[grep("^r\\[", rownames(res$summary)), , drop = FALSE]
cat("Proportion of r posterior means < 0:", mean(r_sum[, "mean"] < 0), "\n")
print(summary(r_sum[, "mean"]))

# B. check if number of transect units per (pa, sp_idx, year) grows over time
units_df %>%
  mutate(year = year + 2013) %>%
  count(year, name = "n_unit_rows") %>%
  arrange(year)
