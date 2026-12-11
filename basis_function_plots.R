# FPCA with face.sparse()
# Run from the project root (open fpca_star_brightness.Rproj).
# Needs the files made by full_code.R.

# ---- Load packages ----
library(tidyverse) #ggplot2, dplyr, purrr
library(face)
library(ggpubr)

set.seed(1)
dir.create("images", showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)

# ---- Data ----
mcquillan <- read.csv("data/Table_1_Periodic.txt")

# Combine all files into one data frame
files <- list.files("data/lightcurves_fold",
                    pattern = "\\.csv$", full.names = TRUE)

# Calculate and add phase
df_fold <- map_dfr(files, read.csv) |>
  mutate(KID = as.integer(sub("KIC ", "", target))) |>
  left_join(mcquillan |>
              select(KID, Prot, Prot_err), by = "KID") |>
  mutate(phase = (t0 %% Prot) / Prot)

ydata <- df_fold |>
  select(c(KID, phase, flux)) |>
  rename(subj=KID, argvals=phase, y=flux)

# ---- Graph 1: observations are not evenly spaced ----
irregular_observations <- ggplot(filter(df_fold, KID %in% unique(KID)[1:4]),
       aes(t0, factor(KID))) +
  geom_point(shape = "|", size = 3) +
  scale_y_discrete(expand = expansion(add = 0.4)) +
  labs(x = "Observation Time (days)",
       y = "Star (KIC)",
       title = "Observation times are not evenly spaced",
       subtitle = "Tick marks indicate observations; blank stretches are gaps") +
  theme_pubr() +
  theme(aspect.ratio = 0.25)
irregular_observations

ggsave("images/irregular_observations.png", irregular_observations, width = 11, height = 6, dpi = 300)

# ---- Fit various levels of lambda ----
fit_smoothed_0 <- face.sparse(ydata, lambda = 0, pve = 0.95)
fit_smoothed_001 <- face.sparse(ydata, lambda = 0.01, pve = 0.95)
fit_smoothed_100 <- face.sparse(ydata, lambda = 100, pve = 0.95)
fit_smoothed_8103 <- face.sparse(ydata, lambda = 8103, pve = 0.95) # the value face.sparse chooses on its own
fit_smoothed_15000 <- face.sparse(ydata, lambda = 15000, pve = 0.95)

fits <- list(
  "lambda = 0"    = fit_smoothed_0,
  "lambda = 0.01" = fit_smoothed_001,
  "lambda = 100"  = fit_smoothed_100,
  "lambda = 8103" = fit_smoothed_8103,
  "lambda = 15000" = fit_smoothed_15000
)

# Component count by one consistent rule: smallest K with >= 95% of the eigenvalue total of the smoothed covariance (Chat.new).
npc95 <- function(f) {
  ev <- pmax(eigen(f$Chat.new, symmetric = TRUE)$values, 0)
  which(cumsum(ev) / sum(ev) >= 0.95)[1]
}

# Quick summary of each fit
fit_tbl <- tibble(
  fit       = names(fits),
  npc_face  = sapply(fits, `[[`, "npc"), # what face.sparse returned (used in the paper)
  npc_95    = sapply(fits, npc95) # our own rule, as a check
)
fit_tbl

# ---- Basis functions in long format ----
get_s <- function(f) if (!is.null(f$argvals.new)) f$argvals.new else f$argvals

K <- max(sapply(fits, function(f) ncol(f$eigenfunctions)))
ref <- fits[[which.max(sapply(fits, function(f) ncol(f$eigenfunctions)))]]

# long data frame for one method, sign-aligned to reference
make_df <- function(label, s, phi) {
  do.call(rbind, lapply(seq_len(min(K, ncol(phi))), function(k) {
    ref_k <- approx(get_s(ref), ref$eigenfunctions[, k], xout = s)$y
    data.frame(s = s,
               value = phi[, k] * sign(sum(phi[, k] * ref_k, na.rm = TRUE)),
               method = label,
               k = k)
  }))
}

df_phi <- do.call(rbind, lapply(names(fits), function(nm)
  make_df(nm, get_s(fits[[nm]]), fits[[nm]]$eigenfunctions)))

df_phi$method <- factor(df_phi$method, levels = unique(df_phi$method))
df_phi$panel <- factor(df_phi$k, levels = 1:K, labels = paste0("Component ", 1:K))

# ---- Graph 2: basis functions at each smoothing level ----
lev <- levels(df_phi$method)

# order = lambda order. Overlapping pairs: thick solid underneath, thin dashed on top
cols <- c("#CC79A7", "#000000", "#4DAF4A", "#377EB8", "#FF7F00")
lw   <- c(2.6, 0.8, 1.4, 2.6, 0.8)
lt   <- c("solid", "dashed", "solid", "solid", "dashed")

cols <- setNames(cols, lev)
lw <- setNames(lw, lev)
lt <- setNames(lt, lev)

p_basis <- ggplot(df_phi, aes(s, value, color = method, linetype = method,
                              linewidth = method, group = method)) +
  geom_line() +
  facet_wrap(~ panel, ncol = 2) +
  scale_color_manual(values = cols, name = "Smoothing penalty") +
  scale_linetype_manual(values = lt, name = "Smoothing penalty") +
  scale_linewidth_manual(values = lw, name = "Smoothing penalty") +
  labs(title    = "Estimated FPCA basis functions at different smoothing levels",
       subtitle = "Larger lambda = smoother basis functions",
       x        = "Rotational phase (fraction of one period)",
       y        = "Basis function value (unitless)") +
  theme_pubr() +
  theme(plot.title    = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10),
        strip.background = element_blank(),
        strip.text    = element_text(size = 12, face = "bold"),
        legend.key.width = unit(1.8, "cm"),
        legend.position = "inside",
        legend.position.inside = c(0.75, 0.13))
p_basis

ggsave("images/plot_basis_functions.png", p_basis, width = 11, height = 6, dpi = 300)

# ---- MSE table (components = what face.sparse returned) ----
recon_mse <- function(fit, data, k) {
  s <- fit$argvals.new
  phi <- fit$eigenfunctions[, 1:k, drop = FALSE]
  sse <- 0; n <- 0
  for (d in split(data, data$subj)) {
    mu_i <- approx(s, fit$mu.new, xout = d$argvals, rule = 2)$y
    B <- sapply(1:k, function(j) approx(s, phi[, j], xout = d$argvals, rule = 2)$y)
    r <- d$y - mu_i
    res <- r - B %*% qr.solve(B, r)
    sse <- sse + sum(res^2)
    n <- n + length(r)
  }
  sse/n
}

mse_tbl <- data.frame(
  fit = names(fits),
  K   = sapply(fits, function(f) f$npc)
)
mse_tbl$mse <- round(mapply(function(f, k) recon_mse(f, ydata, k), fits, mse_tbl$K), 8)
names(mse_tbl) <- c("Fit", "Components", "MSE")

# Save the lambda = 8103 fit for pca_comparison.R
saveRDS(fit_smoothed_8103, "output/fit_8103.rds")
#saveRDS(fits, "output/fits.rds")


# Save table values
write.csv(mse_tbl, "output/fpca_mse_table.csv", row.names = FALSE)
write.csv(fit_tbl, "output/fpca_npc_table.csv", row.names = FALSE)

saveRDS(list(p_basis = p_basis, irregular_observations = irregular_observations),
        "output/fpca_plots.rds")

keep <- c("npc", "argvals.new", "Chat.new", "mu.new", "eigenfunctions", "eigenvalues")
fits_slim <- lapply(fits, function(f) f[intersect(names(f), keep)])
saveRDS(fits_slim, "output/fits_slim.rds")