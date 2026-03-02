# ==============================================================================
# I-ISOMAP: Batch simulation runner (non-interactive, headless)
# ==============================================================================
Sys.setenv(RGL_USE_NULL = "TRUE")
options(rgl.useNULL = TRUE)

# Flush output
flush_cat <- function(...) { cat(...); flush.console() }

flush_cat("Loading libraries...\n")
source("main.R")

save_dir <- "LaTeX/pic"
if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)

set.seed(12345)

# Parameters: use smaller N for faster execution
N <- 500
n_int <- 50
k <- 9
max_dim <- 5      # reduced from 10
max_k_lcmc <- 10  # reduced from 20

# ==============================================================================
# Helper: run one benchmark and generate ONLY the embedding comparison figure
# ==============================================================================
run_one <- function(data_type, N, n_int, k, save_dir) {
  flush_cat("\n=== BENCHMARK:", data_type, "===\n")

  if (data_type == "Swiss Roll")
    df <- gen_swiss_roll(N, sigma = 0.07)
  else if (data_type == "S-Curve")
    df <- gen_s_curve(N)
  else
    df <- gen_fish_bowl(N)

  X <- as.matrix(df[, 1:3])
  t <- df$t
  tag <- tolower(gsub("[^a-zA-Z]", "", data_type))

  flush_cat("  Aggregating...\n")
  agg_man <- aggregate_numerical(X, t, n_int, method = "manifold", k_iso = 7)

  C <- agg_man$C
  R <- agg_man$R
  G <- agg_man$groups

  flush_cat("  Computing interval distances...\n")
  di <- calc_interval_dist(C, R)

  flush_cat("  Running IPCA...\n")
  p_ipca <- plot_mcar(run_IPCA(C, R), G, "IPCA")

  flush_cat("  Running IMDS...\n")
  p_imds <- plot_mcar(run_IMDS(di$minus, di$plus), G, "IMDS")

  flush_cat("  Running I-ISOMAP...\n")
  p_iiso <- plot_mcar(run_I_ISOMAP(C, R, k = k), G, "I-ISOMAP")

  flush_cat("  Saving embedding figure...\n")
  fig_embed <- gridExtra::grid.arrange(p_ipca, p_imds, p_iiso, ncol = 3,
                                       top = paste(data_type, ": IPCA vs IMDS vs I-ISOMAP"))
  ggsave(file.path(save_dir, paste0("fig-embed-", tag, ".pdf")),
         fig_embed, width = 12, height = 4.5)

  flush_cat("  Saved:", file.path(save_dir, paste0("fig-embed-", tag, ".pdf")), "\n")

  list(C = C, R = R, G = G, di = di)
}

# ==============================================================================
# Run all three benchmarks
# ==============================================================================
res_sr <- run_one("Swiss Roll", N, n_int, k, save_dir)
res_sc <- run_one("S-Curve", N, n_int, k, save_dir)
res_fb <- run_one("Fish Bowl", N, n_int, k, save_dir)

# ==============================================================================
# Generate validation figures (RV and LCMC) for all three
# ==============================================================================
flush_cat("\n=== Computing Validation Metrics ===\n")

compute_val <- function(C, R, label, k_iso = 9) {
  flush_cat("  Validation for", label, "...\n")
  run_validation_comparison(C, R, max_dim = max_dim, k_iso_fixed = k_iso,
                            max_k_lcmc = max_k_lcmc)
}

val_sr <- compute_val(res_sr$C, res_sr$R, "Swiss Roll")
val_sc <- compute_val(res_sc$C, res_sc$R, "S-Curve")
val_fb <- compute_val(res_fb$C, res_fb$R, "Fish Bowl")

# Combine
rv_all <- rbind(
  cbind(Dataset = "Swiss Roll", val_sr$rv),
  cbind(Dataset = "S-Curve",    val_sc$rv),
  cbind(Dataset = "Fish Bowl",  val_fb$rv)
)

lcmc_all <- rbind(
  cbind(Dataset = "Swiss Roll", val_sr$lcmc),
  cbind(Dataset = "S-Curve",    val_sc$lcmc),
  cbind(Dataset = "Fish Bowl",  val_fb$lcmc)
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

  fig_combined <- gridExtra::grid.arrange(p_rv, p_lcmc, ncol = 2)
  ggsave(file.path(save_dir, "fig-rv-lcmc.pdf"), fig_combined, width = 12, height = 5)
  flush_cat("  Saved: fig-rv-lcmc.pdf\n")
}

# Print summary tables
flush_cat("\n=== RV at d=2 ===\n")
rv_d2 <- rv_all[rv_all$Dim == 2, ]
if (nrow(rv_d2) > 0) print(rv_d2)

flush_cat("\n=== LCMC at k=6 ===\n")
lcmc_k6 <- lcmc_all[lcmc_all$k == 6, ]
if (nrow(lcmc_k6) > 0) print(lcmc_k6)

flush_cat("\n=== ALL COMPLETE ===\n")
flush_cat("Generated PDF files:\n")
print(list.files(save_dir, pattern = "\\.pdf$"))
