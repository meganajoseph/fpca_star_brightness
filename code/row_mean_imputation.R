
# =====================================================
# Math 257 Project 2
# Data Preprocessing: Phase Binning and Row Mean Imputation
# =====================================================

# 1. File paths
project_dir <- "."

shared_dir <- file.path(
  project_dir, "data", "data_ordinary_pca"
)

output_dir <- file.path(
  project_dir, "data", "data_ordinary_pca"
)

# 2. Read shared data
observed <- read.csv(
  file.path(shared_dir, "original_observed_phase_flux.csv")
)

grid_data <- read.csv(
  file.path(shared_dir, "face_phase_grid.csv")
)

stopifnot(
  all(c("KID", "time", "phase", "flux") %in% names(observed)),
  "value" %in% names(grid_data)
)

ids <- sort(unique(observed$KID))
phase_grid <- sort(grid_data$value, na.last = TRUE)

n_stars <- length(ids)
n_grid <- length(phase_grid)

# 3. Validate input data
stopifnot(
  !anyNA(observed$KID),
  n_stars == 100L,
  n_grid == 100L,
  nrow(observed) == 36673L,
  all(is.finite(observed$time)),
  all(is.finite(observed$phase)),
  all(is.finite(observed$flux)),
  all(is.finite(phase_grid)),
  all(observed$phase >= 0 & observed$phase < 1),
  all(phase_grid >= 0 & phase_grid < 1),
  all(diff(phase_grid) > 0),
  abs(phase_grid[1]) < 1e-12,
  abs(tail(phase_grid, 1) - 0.999984972432241) < 1e-12
)

# 4. Create the common flux matrix
Y <- matrix(
  NA_real_,
  nrow = n_stars,
  ncol = n_grid,
  dimnames = list(
    paste0("KIC_", ids),
    sprintf("phase_%.17g", phase_grid)
  )
)

star_means <- numeric(n_stars)

# 5. Circular phase binning
for (i in seq_along(ids)) {
  
  d <- observed[observed$KID == ids[i], ]
  
  # Calculate circular phase distances
  D <- abs(outer(d$phase, phase_grid, "-"))
  D <- pmin(D, 1 - D)
  
  # Assign observations to the nearest grid point
  bin <- max.col(-D, ties.method = "first")
  
  # Calculate the mean flux within each occupied bin
  bin_means <- tapply(d$flux, bin, mean)
  
  Y[i, as.integer(names(bin_means))] <- bin_means
  
  # Calculate the mean brightness of each star
  star_means[i] <- mean(d$flux)
}

# 6. Count missing cells before imputation
missing_cells <- sum(is.na(Y))

missing_by_star <- rowSums(is.na(Y))

stars_imputed <- sum(missing_by_star > 0)

imputation_rate <- missing_cells / length(Y)

# 7. Row mean imputation
for (i in seq_along(ids)) {
  
  # Fill empty bins with the mean brightness of the star
  Y[i, is.na(Y[i, ])] <- star_means[i]
}

# Validate the complete flux matrix
stopifnot(
  all(dim(Y) == c(100L, 100L)),
  !anyNA(Y),
  all(is.finite(Y))
)

# 8. Save the imputed matrix
dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  data.frame(KID = ids, Y, check.names = FALSE),
  file.path(output_dir, "row_mean_imputed_matrix.csv"),
  row.names = FALSE
)

# 9. Print the preprocessing summary
cat("\n=== Data Preprocessing Summary ===\n")

cat("Number of stars:", n_stars, "\n")
cat("Original observations:", nrow(observed), "\n")
cat("Phase grid points:", n_grid, "\n")
cat("Matrix dimensions:", nrow(Y), "x", ncol(Y), "\n")
cat("Total cells:", length(Y), "\n")
cat("Non-empty bins:", length(Y) - missing_cells, "\n")
cat("Imputed cells:", missing_cells, "\n")
cat("Stars with imputation:", stars_imputed, "\n")

cat(
  "Imputation rate:",
  sprintf("%.2f%%", 100 * imputation_rate),
  "\n"
)

cat("Remaining missing values:", sum(is.na(Y)), "\n")

cat("\nData preprocessing completed successfully.\n")
cat("Output folder:", output_dir, "\n")
