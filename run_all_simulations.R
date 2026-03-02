# ==============================================================================
# I-ISOMAP: Run All Simulation Benchmarks
# Generates figures for Section 4 of the paper
# ==============================================================================

source("main.R")

# Create output directory
save_dir <- "LaTeX/pic"
if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)

set.seed(12345)

# ==============================================================================
# Parameters
# ==============================================================================
N <- 1000          # raw points per dataset
n_intervals <- 50  # number of intervals after aggregation
k_swiss <- 9       # neighborhood size for Swiss Roll
k_scurve <- 9      # neighborhood size for S-Curve
k_fish <- 9        # neighborhood size for Fish Bowl

# ==============================================================================
# 1. Swiss Roll
# ==============================================================================
cat("\n========================================\n")
cat("  SWISS ROLL BENCHMARK\n")
cat("========================================\n")
res_sr <- run_benchmark_study("Swiss Roll", N = N, n_intervals = n_intervals,
                              k = k_swiss, save_dir = save_dir)

# ==============================================================================
# 2. S-Curve
# ==============================================================================
cat("\n========================================\n")
cat("  S-CURVE BENCHMARK\n")
cat("========================================\n")
res_sc <- run_benchmark_study("S-Curve", N = N, n_intervals = n_intervals,
                              k = k_scurve, save_dir = save_dir)

# ==============================================================================
# 3. Fish Bowl
# ==============================================================================
cat("\n========================================\n")
cat("  FISH BOWL BENCHMARK\n")
cat("========================================\n")
res_fb <- run_benchmark_study("Fish Bowl", N = N, n_intervals = n_intervals,
                              k = k_fish, save_dir = save_dir)


# ==============================================================================
# 4. Combined RV/LCMC Figure
# ==============================================================================
cat("\n-> Generating combined validation figure...\n")

# Combine RV results
rv_all <- rbind(
  cbind(Dataset = "Swiss Roll", res_sr$val$rv),
  cbind(Dataset = "S-Curve",    res_sc$val$rv),
  cbind(Dataset = "Fish Bowl",  res_fb$val$rv)
)

# Combine LCMC results
lcmc_all <- rbind(
  cbind(Dataset = "Swiss Roll", res_sr$val$lcmc),
  cbind(Dataset = "S-Curve",    res_sc$val$lcmc),
  cbind(Dataset = "Fish Bowl",  res_fb$val$lcmc)
)

if (nrow(rv_all) > 0 && nrow(lcmc_all) > 0) {
  p_rv <- ggplot(rv_all, aes(x = Dim, y = RV, color = Method, linetype = Dataset)) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
    theme_bw() + ggtitle("Interval Residual Variance") +
    xlab("Dimensions") + ylab("IRV") +
    scale_color_brewer(palette = "Set1") +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
          legend.position = "bottom")

  p_lcmc <- ggplot(lcmc_all, aes(x = k, y = LCMC, color = Method, linetype = Dataset)) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
    theme_bw() + ggtitle("Interval LCMC") +
    xlab("Neighbors (k)") + ylab("LCMC") +
    scale_color_brewer(palette = "Set1") +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
          legend.position = "bottom")

  fig_combined <- grid.arrange(p_rv, p_lcmc, ncol = 2)
  ggsave(file.path(save_dir, "fig-rv-lcmc.pdf"), fig_combined,
         width = 12, height = 5)
}


# ==============================================================================
# 5. Summary Table (RV at d=2, LCMC at optimal k)
# ==============================================================================
cat("\n-> Summary Table: RV at d=2\n")
rv_d2 <- rv_all[rv_all$Dim == 2, ]
if (nrow(rv_d2) > 0) {
  rv_table <- reshape(rv_d2[, c("Dataset", "Method", "RV")],
                      idvar = "Dataset", timevar = "Method",
                      direction = "wide")
  print(rv_table)
}

cat("\n-> Summary Table: LCMC at k=10\n")
lcmc_k10 <- lcmc_all[lcmc_all$k == 10, ]
if (nrow(lcmc_k10) > 0) {
  lcmc_table <- reshape(lcmc_k10[, c("Dataset", "Method", "LCMC")],
                        idvar = "Dataset", timevar = "Method",
                        direction = "wide")
  print(lcmc_table)
}

cat("\n=== ALL SIMULATIONS COMPLETE ===\n")
cat("Figures saved to:", normalizePath(save_dir), "\n")
