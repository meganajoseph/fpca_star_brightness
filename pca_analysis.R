
# =====================================================
# Math 257 Project 2
# PCA
# =====================================================

# 1. File paths
project_dir <- "."

output_dir <- file.path(
  project_dir, "images"
)

# 2. Read data
wide <- read.csv(
  file.path(
    project_dir,
    "data",
    "data_ordinary_pca",
    "row_mean_imputed_matrix.csv"
  ),
  check.names = FALSE
)

observed <- read.csv(
  file.path(
    project_dir,
    "data",
    "data_ordinary_pca",
    "original_observed_phase_flux.csv"
  )
)

ids <- wide$KID

# Extract phase values from the matrix column names
phase_grid <- as.numeric(
  sub("^phase_", "", names(wide)[-1])
)

# Rows represent stars and columns represent phase points
Y <- as.matrix(wide[, -1, drop = FALSE])

rownames(Y) <- paste0("KIC_", ids)

# 3. Validate input data
stopifnot(
  names(wide)[1] == "KID",
  all(c("KID", "time", "phase", "flux") %in% names(observed)),
  all(dim(Y) == c(100L, 100L)),
  !anyNA(ids),
  !anyDuplicated(ids),
  !anyNA(observed$KID),
  all(is.finite(Y)),
  length(phase_grid) == 100L,
  all(is.finite(phase_grid)),
  all(diff(phase_grid) > 0),
  all(phase_grid >= 0 & phase_grid < 1),
  abs(phase_grid[1]) < 1e-12,
  abs(tail(phase_grid, 1) - 0.999984972432241) < 1e-12,
  setequal(ids, unique(observed$KID)),
  nrow(observed) == 36673L,
  all(is.finite(observed$time)),
  all(is.finite(observed$phase)),
  all(is.finite(observed$flux)),
  all(observed$phase >= 0 & observed$phase < 1)
)

# Identify observations for each star
star_rows <- lapply(ids, function(kid) {
  which(observed$KID == kid)
})

# =====================================================
# 4. PCA
# =====================================================

pca_model <- prcomp(
  Y,
  center = TRUE,
  scale. = FALSE
)

# Calculate eigenvalues and explained variance
eigenvalues <- pca_model$sdev^2

stopifnot(sum(eigenvalues) > 0)

pve <- eigenvalues / sum(eigenvalues)

cumulative_pve <- cumsum(pve)

# Select PCs for at least 95% explained variance
k95 <- which(cumulative_pve >= 0.95)[1]

variance_table <- data.frame(
  PC = seq_along(pve),
  Eigenvalue = eigenvalues,
  PVE = pve,
  Cumulative_PVE = cumulative_pve
)

cat("\n=== Ordinary PCA Results ===\n")

cat("Number of stars:", nrow(Y), "\n")
cat("Phase grid points:", ncol(Y), "\n")
cat("PCs for 95% variance:", k95, "\n")

cat(
  "Cumulative PVE:",
  sprintf("%.4f%%", 100 * cumulative_pve[k95]),
  "\n"
)

print(
  head(variance_table, k95),
  row.names = FALSE
)

# =====================================================
# 5. Light Curve Reconstruction
# =====================================================

# Reconstruct the flux matrix using the selected PCs
Y_hat <- pca_model$x[, seq_len(k95), drop = FALSE] %*%
  t(pca_model$rotation[, seq_len(k95), drop = FALSE])

# Add the PCA column means back
Y_hat <- sweep(
  Y_hat,
  2,
  pca_model$center,
  "+"
)

# Extend the phase grid across the periodic boundary
extended_phase <- c(
  tail(phase_grid, 1) - 1,
  phase_grid,
  phase_grid[1] + 1
)

pca_predictions <- rep(
  NA_real_,
  nrow(observed)
)

for (i in seq_along(ids)) {
  
  rows <- star_rows[[i]]
  
  curve <- Y_hat[i, ]
  
  extended_flux <- c(
    tail(curve, 1),
    curve,
    curve[1]
  )
  
  # Evaluate reconstructed flux at the observed phases
  pca_predictions[rows] <- approx(
    x = extended_phase,
    y = extended_flux,
    xout = observed$phase[rows],
    rule = 2
  )$y
}

stopifnot(
  all(is.finite(pca_predictions))
)

# Calculate in-sample reconstruction errors
reconstruction_mse <- mean(
  (observed$flux - pca_predictions)^2
)

reconstruction_rmse <- sqrt(
  reconstruction_mse
)

cat("\n=== Reconstruction Results ===\n")

cat(
  "Observations evaluated:",
  nrow(observed),
  "\n"
)

cat(
  "Reconstruction MSE:",
  sprintf("%.12f", reconstruction_mse),
  "\n"
)

cat(
  "Reconstruction RMSE:",
  sprintf("%.12f", reconstruction_rmse),
  "\n"
)

# =====================================================
# 6. Visualization
# =====================================================

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Save high-resolution PNG figures
save_plot <- function(filename, draw_plot, width, height) {
  
  png(
    filename = file.path(output_dir, filename),
    width = width,
    height = height,
    units = "in",
    res = 300,
    pointsize = 16,
    bg = "white"
  )
  
  device_id <- dev.cur()
  
  on.exit(dev.off(which = device_id))
  
  draw_plot()
}

# -----------------------------------------------------
# Plot 1: Explained Variance
# -----------------------------------------------------

plot_explained_variance <- function() {
  
  par(
    mfrow = c(1, 2),
    mar = c(4.8, 4.8, 3.5, 1.5)
  )
  
  n_show <- min(
    max(25L, k95),
    length(pve)
  )
  
  pcs <- seq_len(n_show)
  
  # Scree plot
  barplot(
    100 * pve[pcs],
    names.arg = pcs,
    col = "#4477AA",
    border = NA,
    xlab = "Principal Component",
    ylab = "Explained Variance (%)",
    main = "Scree Plot"
  )
  
  # Cumulative explained variance
  plot(
    pcs,
    100 * cumulative_pve[pcs],
    type = "o",
    pch = 16,
    cex = 0.7,
    lwd = 2,
    col = "#4477AA",
    ylim = c(0, 100),
    xlab = "Number of Principal Components",
    ylab = "Cumulative Explained Variance (%)",
    main = "Cumulative Explained Variance"
  )
  
  abline(
    h = 95,
    lty = 2,
    col = "gray40"
  )
  
  abline(
    v = k95,
    lty = 3,
    col = "firebrick"
  )
  
  points(
    k95,
    100 * cumulative_pve[k95],
    pch = 19,
    col = "firebrick"
  )
  
  legend(
    "bottomright",
    legend = paste("95% reached at", k95, "PCs"),
    bty = "n",
    cex = 0.9
  )
}

save_plot(
  "pca_explained_variance_plot.png",
  plot_explained_variance,
  width = 12,
  height = 6
)

# -----------------------------------------------------
# Plot 2: PCA Loading Curves
# -----------------------------------------------------

plot_loadings <- function() {
  
  par(
    mar = c(4.8, 4.8, 3.5, 1.5)
  )
  
  pc_colors <- c(
    "#4477AA",
    "#CC6677",
    "#228833"
  )
  
  matplot(
    phase_grid,
    pca_model$rotation[, 1:3, drop = FALSE],
    type = "l",
    col = pc_colors,
    lty = 1:3,
    lwd = 2.5,
    xlim = c(0, 1),
    xlab = "Rotation Phase",
    ylab = "PCA Loading",
    main = "Ordinary PCA Loading Curves"
  )
  
  abline(
    h = 0,
    lty = 3,
    col = "gray60"
  )
  
  legend(
    "topright",
    legend = sprintf(
      "PC%d (%.1f%%)",
      1:3,
      100 * pve[1:3]
    ),
    col = pc_colors,
    lty = 1:3,
    lwd = 2.5,
    bty = "n",
    cex = 0.9
  )
}

save_plot(
  "pca_loadings_plot.png",
  plot_loadings,
  width = 12,
  height = 7
)

# -----------------------------------------------------
# Plot 3: Light Curve Reconstruction
# -----------------------------------------------------

# Calculate the flux standard deviation for each star
star_sd <- vapply(
  star_rows,
  function(rows) sd(observed$flux[rows]),
  numeric(1)
)

# Select a star with typical variability
typical_idx <- which.min(
  abs(star_sd - median(star_sd))
)

# Select the star with the highest variability
high_idx <- which.max(star_sd)

# Select a star with lower variability
remaining <- setdiff(
  seq_along(ids),
  c(typical_idx, high_idx)
)

low_idx <- remaining[
  which.min(
    abs(
      star_sd[remaining] -
        quantile(star_sd, 0.25)
    )
  )
]

selected_idx <- c(
  typical_idx,
  high_idx,
  low_idx
)

star_labels <- c(
  "Typical Variability",
  "High Variability",
  "Lower Variability"
)

selected_stars <- data.frame(
  Category = star_labels,
  KID = ids[selected_idx],
  Flux_SD = star_sd[selected_idx]
)

cat("\n=== Selected Stars ===\n")

print(
  selected_stars,
  row.names = FALSE
)

# Plot the original and reconstructed light curves
plot_reconstruction <- function() {
  
  par(
    mfrow = c(1, 3),
    mar = c(4.8, 4.8, 3.8, 1.5)
  )
  
  for (j in seq_along(selected_idx)) {
    
    i <- selected_idx[j]
    
    d <- observed[star_rows[[i]], ]
    
    curve <- Y_hat[i, ]
    
    # Plot the original observations
    plot(
      d$phase,
      d$flux,
      pch = 16,
      cex = 0.55,
      col = adjustcolor(
        "gray35",
        alpha.f = 0.45
      ),
      xlim = c(0, 1),
      ylim = range(c(d$flux, curve)),
      xlab = "Rotation Phase",
      ylab = "Flux",
      main = paste0(
        star_labels[j],
        "\nKIC ",
        ids[i]
      )
    )
    
    # Add the reconstructed light curve
    lines(
      phase_grid,
      curve,
      col = "firebrick",
      lwd = 2.5
    )
    
    if (j == 1L) {
      
      legend(
        "topleft",
        legend = c(
          "Observed Flux",
          "PCA Reconstruction"
        ),
        col = c(
          "gray35",
          "firebrick"
        ),
        pch = c(16, NA),
        lty = c(NA, 1),
        lwd = c(NA, 2.5),
        bty = "n",
        cex = 0.8
      )
    }
  }
}

save_plot(
  "pca_reconstruction_plot.png",
  plot_reconstruction,
  width = 18,
  height = 6
)

# =====================================================
# 7. Final Summary
# =====================================================

pca_summary <- data.frame(
  Stars = nrow(Y),
  Observations = nrow(observed),
  Phase_Points = ncol(Y),
  PCs_for_95 = k95,
  Cumulative_PVE = cumulative_pve[k95],
  Reconstruction_MSE = reconstruction_mse,
  Reconstruction_RMSE = reconstruction_rmse
)

cat("\n=== Final PCA Summary ===\n")

print(
  pca_summary,
  row.names = FALSE,
  digits = 10
)

cat("\nOrdinary PCA completed successfully.\n")
cat("All figures saved as 300 DPI PNG.\n")
cat("Output folder:", output_dir, "\n")
