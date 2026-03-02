# ==============================================================================
# I-ISOMAP: Final Code (Corrected run_IMDS for smds package)
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. SETUP
# ------------------------------------------------------------------------------
source("import_library.R")
require(rgl)
require(vegan)
require(cluster)
require(ggplot2)
require(gridExtra)
require(RColorBrewer)
require(symbolicDA)
has_smds <- requireNamespace("smds", quietly = TRUE)
if (has_smds) {
  require(smds)
} else {
  cat("Note: smds package not available, using fallback I-Stress optimizer\n")
}
set.seed(12345)

# ------------------------------------------------------------------------------
# 1. VISUALIZATION HELPERS (ggplot2)
# ------------------------------------------------------------------------------


# ---------------------------------------
#                                       #
# ---------------------------------------
plot_3d_rgl <- function(C, color_val, title, R = NULL) {
  if (is.null(C) ||
      nrow(C) == 0) {
    warning(paste("Skipping 3D plot:", title))
    return()
  }
  open3d()
  bg3d("white")
  view3d(theta = 35, phi = 25)
  
  if (!is.null(R)) {
    xlim <- range(C[, 1] - R[, 1], C[, 1] + R[, 1])
    ylim <- range(C[, 2] - R[, 2], C[, 2] + R[, 2])
    zlim <- range(C[, 3] - R[, 3], C[, 3] + R[, 3])
  } else {
    xlim <- range(C[, 1])
    ylim <- range(C[, 2])
    zlim <- range(C[, 3])
  }
  
  plot3d(
    C,
    type = "n",
    xlab = "x",
    ylab = "y",
    zlab = "z",
    xlim = xlim,
    ylim = ylim,
    zlim = zlim,
    main = title,
    aspect = "iso"
  )
  pal <- colorRampPalette(brewer.pal(11, "Spectral"))
  cols <- if (is.numeric(color_val))
    pal(length(color_val))[rank(color_val)]
  else
    as.numeric(as.factor(color_val))
  
  if (!is.null(R)) {
    for (i in 1:nrow(C)) {
      b <- translate3d(scale3d(cube3d(col = cols[i]), 
                               R[i, 1], R[i, 2], R[i, 3]), 
                       C[i, 1], C[i, 2], C[i, 3])
      wire3d(b, col = cols[i], lit = FALSE)
      shade3d(b,
              col = cols[i],
              alpha = 0.1,
              lit = FALSE)
    }
  } else
    points3d(C, col = cols, size = 5)
  axes3d(edges = "bbox")
  title3d(main = title,
          col = "black",
          cex = 1.5)
}


# ---------------------------------------
#                                       #
# ---------------------------------------
plot_2d_points <- function(coords, color_val, title) {
  if (is.null(coords))
    return(ggplot() + theme_void() + ggtitle(paste(title, "(Fail)")))
  df <- data.frame(x = coords[, 1], y = coords[, 2], c = color_val)
  g <- ggplot(df, aes(x, y, color = c)) + geom_point(alpha = 0.7, size =
                                                       1.5) +
    theme_minimal() + ggtitle(title) + theme(legend.position = "none", axis.title =
                                               element_blank())
  if (is.numeric(color_val))
    g + scale_color_distiller(palette = "Spectral")
  else
    g + scale_color_brewer(palette = "Set1")
}


# ---------------------------------------
#                                       #
# ---------------------------------------
plot_mcar <- function(res, color_val, title) {
  if (is.null(res) ||
      is.null(res$Y))
    return(ggplot() + theme_void() + ggtitle(paste(title, "(Fail)")))
  R <- as.matrix(if (is.null(res$R))
    res$h
    else
      res$R)
  Y <- as.matrix(if (is.null(res$Y))
    res$conf
    else
      res$Y)
  df <- data.frame(
    x = Y[, 1],
    y = Y[, 2],
    w = R[, 1],
    h = R[, 2],
    c = color_val
  )
  g <- ggplot(df, aes(x, y)) + geom_rect(
    aes(
      xmin = x - w,
      xmax = x + w,
      ymin = y - h,
      ymax = y + h,
      fill = c
    ),
    color = "black",
    linewidth = 0.1,
    alpha = 0.7
  ) +
    theme_minimal() + ggtitle(title) + coord_fixed() + theme(legend.position =
                                                               "none", axis.title = element_blank())
  if (is.numeric(color_val))
    g + scale_fill_distiller(palette = "Spectral")
  else
    g + scale_fill_brewer(palette = "Set1")
}


# ---------------------------------------
#                                       #
# ---------------------------------------
plot_comp_metric <- function(df, x_col, y_col, title, x_lab) {
  ggplot(df, aes(
    x = .data[[x_col]],
    y = .data[[y_col]],
    color = Method,
    group = Method
  )) +
    geom_line(linewidth = 1) + geom_point(size = 2) +
    theme_bw() + ggtitle(title) + xlab(x_lab) + ylab("Score") +
    scale_color_brewer(palette = "Set1") +
    theme(
      plot.title = element_text(
        size = 10,
        face = "bold",
        hjust = 0.5
      ),
      legend.position = "bottom"
    )
}



# ------------------------------------------------------------------------------
# 2. CORE ALGORITHMS
# ------------------------------------------------------------------------------


# ---------------------------------------
# Interval PCA (IPCA)
# PCA on centers, project radii onto PCs
# ---------------------------------------
run_IPCA <- function(C, R, ndim = 2) {
  if (is.null(C) || nrow(C) == 0) return(NULL)
  pca <- prcomp(C, center = TRUE, scale. = FALSE)
  Y <- pca$x[, 1:min(ndim, ncol(pca$x)), drop = FALSE]
  R_proj <- abs(R %*% pca$rotation[, 1:min(ndim, ncol(pca$rotation)), drop = FALSE])
  list(Y = Y, R = R_proj)
}


# ---------------------------------------
#                                       #
# ---------------------------------------
calc_interval_dist <- function(C, R) {
  if (is.null(C))
    return(NULL)
  n <- nrow(C)
  Dp <- matrix(0, n, n)
  Dm <- matrix(0, n, n)
  for (i in 1:(n - 1))
    for (j in (i + 1):n) {
      dc <- abs(C[i, ] - C[j, ])
      sr <- R[i, ] + R[j, ]
      Dp[i, j] <- Dp[j, i] <- sqrt(sum((dc + sr)^2))
      Dm[i, j] <- Dm[j, i] <- sqrt(sum(pmax(0, dc - sr)^2))
    }
  return(list(minus = Dm, plus = Dp))
}


# ---------------------------------------
#                                       #
# ---------------------------------------
run_IMDS <- function(dm, dp, k = 2) {
  
  
  # dm <- di$minus; dp <- di$plus; k <- 2
  
  if (is.null(dm))
    return(NULL)
  
  # Ensure clean data (replace NAs/Infs)
  valid_max_m <- max(dm[is.finite(dm)], na.rm = TRUE)
  valid_max_p <- max(dp[is.finite(dp)], na.rm = TRUE)
  dm[is.na(dm) | is.infinite(dm)] <- valid_max_m * 1.5
  dp[is.na(dp) | is.infinite(dp)] <- valid_max_p * 1.5
  
  if (has_smds) {
    # 1. Reformat to IDM Array [2 x N x N]
    # IDM[1,,] is Lower (dm), IDM[2,,] is Upper (dp)
    n <- nrow(dm)
    IDM <- array(0, dim = c(2, n, n))
    IDM[1, , ] <- dm
    IDM[2, , ] <- dp
    
    tryCatch({
      # 2. Call smds::IMDS with the array
      if (exists("IMDS", where = asNamespace("smds"), mode = "function")) {
        res <- smds::IMDS(IDM,
                          p = k,
                          model = "box",
                          opt.method = "MM")
      } else {
        res <- smds::imds(IDM,
                          p = k,
                          model = "box",
                          opt.method = "MM")
      }
      
      
      my.plot.imds(res)
      
      return(list(Y = res$X, R = res$R))
    }, error = function(e) {
      message("smds::IMDS failed: ",
              e$message,
              ". Switching to fallback.")
    })
  }
  
  # Fallback to internal I-Stress optimization
  cat("# Fallback to internal I-Stress optimization\n")
  
  dm_mid <- (dm + dp) / 2
  start_Y <- cmdscale(dm_mid, k = k)
  if (ncol(start_Y) < k)
    start_Y <- cbind(start_Y, matrix(0, nrow(dm), k - ncol(start_Y)))
  start_Y[is.na(start_Y)] <- 0
  start_R <- matrix(mean(dm_mid, na.rm = TRUE) * 0.05, nrow(dm), k)
  
  stress <- function(p) {
    n <- nrow(dm)
    Y <- matrix(p[1:(n * k)], n, k)
    R <- matrix(abs(p[(n * k + 1):length(p)]), n, k)
    d <- calc_interval_dist(Y, R)
    mask <- upper.tri(dm)
    sum((dm[mask] - d$minus[mask])^2) + sum((dp[mask] - d$plus[mask])^2)
  }
  opt <- optim(c(start_Y, start_R),
               stress,
               method = "BFGS",
               control = list(maxit = 50))
  
  list(Y = matrix(opt$par[1:(nrow(dm) * k)], nrow(dm)), 
       R = matrix(abs(opt$par[(nrow(dm) * k + 1):length(opt$par)]), nrow(dm)))
  
  
}


# ---------------------------------------
#                                       #
# ---------------------------------------
run_I_ISOMAP <- function(C, R, k = 6, ndim = 2) {
  if (is.null(C))
    return(NULL)
  n <- nrow(C)
  d <- calc_interval_dist(C, R)
  Dm <- d$minus
  Dp <- d$plus
  
  Adj <- matrix(Inf, n, n)
  for (i in 1:n) {
    ord <- order(Dm[i, ])
    nn <- ord[2:(k + 1)]
    Adj[i, nn] <- 1
    Adj[nn, i] <- 1
  }
  
  Gm <- Dm
  Gp <- Dp
  Gm[is.infinite(Adj)] <- Inf
  Gp[is.infinite(Adj)] <- Inf
  diag(Gm) <- 0
  diag(Gp) <- 0
  
  # Vectorized Floyd-Warshall
  for (k_ in 1:n) {
    if (all(is.infinite(Gm[, k_])) && all(is.infinite(Gm[k_, ])))
      next
    Sm <- outer(Gm[, k_], Gm[k_, ], "+")
    Sp <- outer(Gp[, k_], Gp[k_, ], "+")
    Mid_curr <- (Gm + Gp) / 2
    Mid_new  <- (Sm + Sp) / 2
    idx <- which(!is.na(Mid_new) &
                   !is.na(Mid_curr) & Mid_new < Mid_curr)
    if (length(idx) > 0) {
      Gm[idx] <- Sm[idx]
      Gp[idx] <- Sp[idx]
    }
  }
  
  if (any(is.infinite(Gp))) {
    max_val <- max(Gp[is.finite(Gp)])
    Gm[is.infinite(Gm)] <- max_val * 1.5
    Gp[is.infinite(Gp)] <- max_val * 1.5
  }
  
  res <- run_IMDS(Gm, Gp, k = ndim)
  if (!is.null(res))
    res$G_mid <- (Gm + Gp) / 2
  return(res)
}




# ------------------------------------------------------------------------------
# 3. COMPARISON LOGIC
# ------------------------------------------------------------------------------


# ---------------------------------------
#                                       #
# ---------------------------------------
run_validation_comparison <- function(C,
                                      R,
                                      max_dim = 10,
                                      k_iso_fixed = 6,
                                      max_k_lcmc = 20) {
  if (is.null(C))
    return(list(rv = data.frame(), lcmc = data.frame()))

  iso_base <- run_I_ISOMAP(C, R, k = k_iso_fixed, ndim = 2)
  if (is.null(iso_base))
    return(list(rv = data.frame(), lcmc = data.frame()))
  D_geo <- iso_base$G_mid
  mask <- upper.tri(D_geo)

  # RV vs Dim
  rv_res <- data.frame()
  cat("   Calculating RV (d=1...", max_dim, ")... \n", sep = "")

  din <- calc_interval_dist(C, R)

  for (d in 1:max_dim) {
    # IPCA
    ipca <- run_IPCA(C, R, ndim = d)
    if (!is.null(ipca)) {
      dm <- (
        calc_interval_dist(ipca$Y, ipca$R)$minus + calc_interval_dist(ipca$Y, ipca$R)$plus
      ) / 2
      rv_res <- rbind(rv_res, data.frame(
        Method = "IPCA", Dim = d,
        RV = 1 - cor(D_geo[mask], dm[mask])^2
      ))
    }
    # IMDS
    imds <- run_IMDS(din$minus, din$plus, k = d)
    if (!is.null(imds)) {
      dm <- (
        calc_interval_dist(imds$Y, imds$R)$minus + calc_interval_dist(imds$Y, imds$R)$plus
      ) / 2
      rv_res <- rbind(rv_res, data.frame(
        Method = "IMDS", Dim = d,
        RV = 1 - cor(D_geo[mask], dm[mask])^2
      ))
    }
    # I-ISOMAP
    iiso <- run_I_ISOMAP(C, R, k = k_iso_fixed, ndim = d)
    if (!is.null(iiso)) {
      dm <- (
        calc_interval_dist(iiso$Y, iiso$R)$minus + calc_interval_dist(iiso$Y, iiso$R)$plus
      ) / 2
      rv_res <- rbind(rv_res, data.frame(
        Method = "I-ISOMAP", Dim = d,
        RV = 1 - cor(D_geo[mask], dm[mask])^2
      ))
    }
  }

  # LCMC vs Neighbor k
  emb_ipca <- run_IPCA(C, R, ndim = 2)
  emb_imds <- run_IMDS(din$minus, din$plus, k = 2)
  emb_iiso <- run_I_ISOMAP(C, R, k = k_iso_fixed, ndim = 2)
  D_high <- din$minus

  ks <- seq(2, max_k_lcmc, by = 2)
  lcmc_res <- data.frame()
  n <- nrow(C)
  get_lcmc <- function(D_lo, k_) {
    s <- 0
    for (i in 1:n) {
      nh <- order(D_high[i, ])[2:(k_ + 1)]
      nl <- order(D_lo[i, ])[2:(k_ + 1)]
      s <- s + length(intersect(nh, nl)) / k_
    }
    mean(s) - k_ / (n - 1)
  }

  cat("   Calculating LCMC (k=2...", max_k_lcmc, ")... \n", sep = "")
  if (!is.null(emb_ipca)) {
    D_l_ip <- calc_interval_dist(emb_ipca$Y, emb_ipca$R)$minus
    for (k_ in ks) {
      lcmc_res <- rbind(lcmc_res,
                        data.frame(Method = "IPCA", k = k_,
                                   LCMC = get_lcmc(D_l_ip, k_)))
    }
  }
  if (!is.null(emb_imds) && !is.null(emb_iiso)) {
    D_l_im <- calc_interval_dist(emb_imds$Y, emb_imds$R)$minus
    D_l_ii <- calc_interval_dist(emb_iiso$Y, emb_iiso$R)$minus
    for (k_ in ks) {
      lcmc_res <- rbind(lcmc_res,
                        data.frame(Method = "IMDS", k = k_,
                                   LCMC = get_lcmc(D_l_im, k_)))
      lcmc_res <- rbind(lcmc_res,
                        data.frame(Method = "I-ISOMAP", k = k_,
                                   LCMC = get_lcmc(D_l_ii, k_)))
    }
  }
  return(list(rv = rv_res, lcmc = lcmc_res))
}



# ------------------------------------------------------------------------------
# 4. MASTER FUNCTIONS
# ------------------------------------------------------------------------------


# ---------------------------------------
#                                       #
# ---------------------------------------
aggregate_numerical <- function(X,
                                groups = NULL,
                                n_intervals = 30,
                                k_iso = 5,
                                method = "manifold") {
  X <- as.matrix(X)
  if (method == "euclidean") {
    km <- kmeans(X, centers = n_intervals, nstart = 10)
  } else {
    iso <- vegan::isomap(dist(X), k = k_iso, ndim = 3)
    km <- kmeans(iso$points, centers = n_intervals, nstart = 10)
  }
  
  C <- matrix(0, n_intervals, ncol(X))
  R <- matrix(0, n_intervals, ncol(X))
  new_groups <- numeric(n_intervals)
  
  for (i in 1:n_intervals) {
    idx <- which(km$cluster == i)
    sub <- X[idx, , drop = FALSE]
    if (nrow(sub) < 2) {
      C[i, ] <- sub
      R[i, ] <- 0
    } else {
      mins <- apply(sub, 2, min)
      maxs <- apply(sub, 2, max)
      C[i, ] <- (mins + maxs) / 2
      R[i, ] <- (maxs - mins) / 2
    }
    if (!is.null(groups)) {
      if (is.numeric(groups))
        new_groups[i] <- mean(groups[idx])
      else
        new_groups[i] <- as.numeric(as.factor(groups[idx]))[1]
    }
  }
  return(list(C = C, R = R, groups = new_groups))
}




# ------------------------------------------------------------------------------
# 5. Data Generators
# ------------------------------------------------------------------------------

# ---------------------------------------
#                                       #
# ---------------------------------------
gen_swiss_roll <- function(N = 1000, sigma = 0.05) {
  t <- 1.5 * pi * (1 + 2 * runif(N))
  #h <- 21 * runif(N)
  h <- runif(N)
  X <- scale(cbind(t * cos(t), h, t * sin(t))) + matrix(rnorm(N * 3, 0, sigma), N, 3)
  data.frame(x = X[, 1],
             y = X[, 2],
             z = X[, 3],
             t = t)
}



# ---------------------------------------
#                                       #
# ---------------------------------------
gen_s_curve <- function(N = 1000, sigma = 0.05) {
  t <- 3 * pi * (runif(N) - 0.5)
  y <- 2 * runif(N)
  X <- scale(cbind(sin(t), y, sign(t) * (cos(t) - 1))) + 
    matrix(rnorm(N * 3, 0, sigma), N, 3)
  data.frame(x = X[, 1],
             y = X[, 2],
             z = X[, 3],
             t = t)
}


# ---------------------------------------
#                                       #
# ---------------------------------------
gen_fish_bowl <- function(N = 1000, sigma = 0.05) {
  u <- runif(N, 0, 2 * pi)
  v <- runif(N, 0, 1.5)
  X <- cbind(sin(v) * cos(u), sin(v) * sin(u), cos(v)) + 
    matrix(rnorm(N *3, 0, sigma), N, 3)
  data.frame(x = X[, 1],
             y = X[, 2],
             z = X[, 3],
             t = v)
}



# ------------------------------------------------------------------------------
# 5 STUDY RUNNERS
# ------------------------------------------------------------------------------


# ---------------------------------------
#                                       #
# ---------------------------------------
run_benchmark_study <- function(data_type = "Swiss Roll",
                                N = 1000,
                                n_intervals = 200,
                                k = 6,
                                save_dir = NULL) {

  cat(paste0("\n=== BENCHMARK: ", data_type, " ===\n"))
  if (data_type == "Swiss Roll")
    df <- gen_swiss_roll(N, sigma = 0.07)
  else if (data_type == "S-Curve")
    df <- gen_s_curve(N)
  else
    df <- gen_fish_bowl(N)

  X <- as.matrix(df[, 1:3])
  t <- df$t

  # Short tag for filenames
  tag <- tolower(gsub("[^a-zA-Z]", "", data_type))

  agg_euc <- aggregate_numerical(X, t, n_intervals, method = "euclidean")
  agg_man <- aggregate_numerical(X, t, n_intervals, method = "manifold",
                                 k_iso = 7)

  cat("-> 3D Plots...\n")
  plot_3d_rgl(X, t, paste("Raw", data_type))
  if (!is.null(save_dir)) {
    rgl::snapshot3d(file.path(save_dir, paste0("fig-3d-raw-", tag, ".png")))
  }
  plot_3d_rgl(agg_euc$C, agg_euc$groups, "Euclidean Aggregation", R = agg_euc$R)
  if (!is.null(save_dir)) {
    rgl::snapshot3d(file.path(save_dir, paste0("fig-3d-euc-", tag, ".png")))
  }
  plot_3d_rgl(agg_man$C, agg_man$groups, "Manifold Aggregation", R = agg_man$R)
  if (!is.null(save_dir)) {
    rgl::snapshot3d(file.path(save_dir, paste0("fig-3d-man-", tag, ".png")))
  }

  cat("-> Embeddings (IPCA, IMDS, I-ISOMAP)...\n")
  C <- agg_man$C
  R <- agg_man$R
  G <- agg_man$groups
  di <- calc_interval_dist(C, R)

  p_ipca <- plot_mcar(run_IPCA(C, R), G, "IPCA")
  p_imds <- plot_mcar(run_IMDS(di$minus, di$plus), G, "IMDS")
  p_iiso <- plot_mcar(run_I_ISOMAP(C, R, k = k), G, "I-ISOMAP")

  fig_embed <- grid.arrange(p_ipca, p_imds, p_iiso, ncol = 3,
                            top = paste(data_type, ": IPCA vs IMDS vs I-ISOMAP"))

  if (!is.null(save_dir)) {
    ggsave(file.path(save_dir, paste0("fig-embed-", tag, ".pdf")),
           fig_embed, width = 12, height = 4.5)
  }

  cat("-> Validation...\n")
  res_val <- run_validation_comparison(C, R, k_iso_fixed = k)
  v1 <- plot_comp_metric(res_val$rv, "Dim", "RV", "Residual Var vs Dim", "Dimensions")
  v2 <- plot_comp_metric(res_val$lcmc, "k", "LCMC", "LCMC vs k", "Neighbors (k)")
  fig_val <- grid.arrange(v1, v2, ncol = 2,
                          top = paste(data_type, ": Validation Indices"))

  if (!is.null(save_dir)) {
    ggsave(file.path(save_dir, paste0("fig-val-", tag, ".pdf")),
           fig_val, width = 10, height = 4.5)
  }

  invisible(list(val = res_val, C = C, R = R, G = G))
}



# ---------------------------------------
#                                       #
# ---------------------------------------
run_real_numerical_study <- function(X,
                                     labels,
                                     n_intervals = 30,
                                     k_iso = 6) {
  cat("\n=== REAL NUMERICAL STUDY ===\n")
  X <- as.matrix(X)
  agg_euc <- aggregate_numerical(X, labels, n_intervals, method = "euclidean")
  agg_man <- aggregate_numerical(X, labels, n_intervals, method = "manifold", k_iso =
                                   k_iso)
  
  p2 <- plot_2d_points(cmdscale(dist(X), k = 2), labels, "MDS")
  p3 <- plot_2d_points(vegan::isomap(dist(X), k = k_iso)$points, labels, "ISOMAP")
  grid.arrange(p2, p3, ncol = 2, top = "Fig-2.1: Raw Data (No PCA)")
  
  C <- agg_euc$C
  R <- agg_euc$R
  G <- agg_euc$groups
  di <- calc_interval_dist(C, R)
  p5 <- plot_mcar(run_IMDS(di$minus, di$plus), G, "IMDS")
  p6 <- plot_mcar(run_I_ISOMAP(C, R, k = k_iso), G, "I-ISOMAP")
  grid.arrange(p5, p6, ncol = 2, top = "Fig-2.2: Raw K-means")
  
  C <- agg_man$C
  R <- agg_man$R
  G <- agg_man$groups
  di <- calc_interval_dist(C, R)
  p8 <- plot_mcar(run_IMDS(di$minus, di$plus), G, "IMDS")
  p9 <- plot_mcar(run_I_ISOMAP(C, R, k = k_iso), G, "I-ISOMAP")
  grid.arrange(p8, p9, ncol = 2, top = "Fig-2.3: Geo K-means")
  
  res_val <- run_validation_comparison(C, R, k_iso_fixed = k_iso)
  v1 <- plot_comp_metric(res_val$rv, "Dim", "RV", "Residual Var vs Dim", "Dimensions")
  v2 <- plot_comp_metric(res_val$lcmc, "k", "LCMC", "LCMC vs k", "Neighbors (k)")
  grid.arrange(v1, v2, ncol = 2, top = "Fig-4: Comparative Validation Indices")
}



# ---------------------------------------
#                                       #
# ---------------------------------------
run_native_interval_study <- function(min_data,
                                      max_data,
                                      labels = NULL,
                                      k = 6) {
  cat("\n=== NATIVE INTERVAL STUDY ===\n")
  C <- (min_data + max_data) / 2
  R <- (max_data - min_data) / 2
  if (is.null(labels))
    labels <- rep(1, nrow(C))
  
  di <- calc_interval_dist(C, R)
  p2 <- plot_mcar(run_IMDS(di$minus, di$plus), labels, "IMDS")
  p3 <- plot_mcar(run_I_ISOMAP(C, R, k = k), labels, "I-ISOMAP")
  grid.arrange(p2, p3, ncol = 2, top = "Fig-3.1: Native Interval Embeddings")
  
  res_val <- run_validation_comparison(C, R, k_iso_fixed = k)
  v1 <- plot_comp_metric(res_val$rv, "Dim", "RV", "Residual Var vs Dim", "Dimensions")
  v2 <- plot_comp_metric(res_val$lcmc, "k", "LCMC", "LCMC vs k", "Neighbors (k)")
  grid.arrange(v1, v2, ncol = 2, top = "Fig-4: Comparative Validation Indices")
}




