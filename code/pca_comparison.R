# PCA vs FPCA for three example stars
# Run from the project root, after basis_function_plots.R.

source("pca_analysis.R") # Change the path for pca.R if needed

# FPCA fit from basis_function_plots.R (lambda = 8103)
fit_use <- readRDS("output/fit_8103.rds")
K_fpca  <- fit_use$npc

# Fitted FPCA curve for one star, evaluated on PCA phase grid
fpca_curve <- function(fit, d, grid, k = fit$npc) {
  s   <- fit$argvals.new
  phi <- fit$eigenfunctions[, 1:k, drop = FALSE]
  mu_i <- approx(s, fit$mu.new, xout = d$phase, rule = 2)$y
  B    <- sapply(1:k, function(j) approx(s, phi[, j], xout = d$phase, rule = 2)$y)
  xi   <- qr.solve(B, d$flux - mu_i)
  mu_g <- approx(s, fit$mu.new, xout = grid, rule = 2)$y
  Phi_g <- sapply(1:k, function(j) approx(s, phi[, j], xout = grid, rule = 2)$y)
  as.numeric(mu_g + Phi_g %*% xi)
}

# ---- Graph 4 ----
plot_reconstruction_fpca <- function() {
  par(mfrow = c(3, 1), mar = c(4.8, 4.8, 3.8, 1.5))

  for (j in seq_along(selected_idx)) {
    i <- selected_idx[j]
    d <- observed[star_rows[[i]], ]

    pca_curve  <- Y_hat[i, ]
    fpca_line  <- fpca_curve(fit_use, d, phase_grid)

    plot(d$phase, d$flux,
         pch = 16, cex = 0.55,
         col = adjustcolor("gray35", alpha.f = 0.45),
         xlim = c(0, 1),
         ylim = range(c(d$flux, pca_curve, fpca_line)),
         xlab = "Rotation Phase", ylab = "Flux",
         main = paste0(star_labels[j], "\nKIC ", ids[i]))

    lines(phase_grid, pca_curve, col = "firebrick", lwd = 1.5)  # PCA first
    lines(phase_grid, fpca_line, col = "#377EB8",  lwd = 3)     # FPCA on top

    if (j == 1L) {
      legend("topleft",
             legend = c("Observed Flux",
                        paste0("PCA (", k95, " PCs)"),
                        paste0("FPCA (", K_fpca, " components)")),
             col = c("gray35", "firebrick", "#377EB8"),
             pch = c(16, NA, NA), lty = c(NA, 1, 1), lwd = c(NA, 1.5, 3),
             bty = "n", cex = 0.8)
    }
  }
}

# save_plot() comes from PCA script
save_plot("fpca_vs_pca_reconstruction_plot.png",
          plot_reconstruction_fpca, width = 10, height = 12)

