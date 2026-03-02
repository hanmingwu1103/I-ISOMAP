# ==============================================================================
# I-ISOMAP: Final Code (Base R Graphics Version)
# 1. IPCA Removed
# 2. IMDS uses 'symbolicDA::iscal.SDA' (with fallback)
# 3. Visualization uses standard R 'plot', 'rect', 'par' (No ggplot2)
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. SETUP
# ------------------------------------------------------------------------------
install_if_missing <- function(p) {
  if (!require(p, character.only = TRUE)) { 
    install.packages(p)
    library(p, character.only = TRUE)
  }
}
install_if_missing("rgl")
install_if_missing("vegan")
install_if_missing("cluster")
install_if_missing("RColorBrewer")
install_if_missing("symbolicDA")


library(rgl)
library(vegan)
library(symbolicDA)
library(smds)
library(RColorBrewer)
library(cluster)


set.seed(12345)

# ------------------------------------------------------------------------------
# 1. VISUALIZATION HELPERS (BASE R)
# ------------------------------------------------------------------------------

# Helper to get colors
get_colors <- function(vals) {
  pal <- colorRampPalette(brewer.pal(11, "Spectral"))(100)
  if(is.numeric(vals)) {
    # Map numeric to 1-100 index
    rk <- rank(vals)
    idx <- floor((rk - 1) / (length(vals) - 1) * 99) + 1
    return(pal[idx])
  } else {
    # Map factor to palette
    f <- as.factor(vals)
    return(brewer.pal(max(3, nlevels(f)), "Set1")[f])
  }
}

# 3D Plot (RGL) - Opens a new window for each call
plot_3d_rgl <- function(C, color_val, title, R=NULL) {
  if(is.null(C) || nrow(C)==0) { warning(paste("Skipping:", title)); return() }
  
  open3d()
  bg3d("white")
  view3d(theta=35, phi=25)
  
  # Set limits
  if(!is.null(R)) { 
    xlim<-range(C[,1]-R[,1], C[,1]+R[,1])
    ylim<-range(C[,2]-R[,2], C[,2]+R[,2])
    zlim<-range(C[,3]-R[,3], C[,3]+R[,3]) 
  } else { 
    xlim<-range(C[,1]); ylim<-range(C[,2]); zlim<-range(C[,3]) 
  }
  
  plot3d(C, type="n", xlab="x", ylab="y", zlab="z", xlim=xlim, ylim=ylim, zlim=zlim, main=title, aspect="iso")
  cols <- get_colors(color_val)
  
  if(!is.null(R)) {
    for(i in 1:nrow(C)) {
      b <- translate3d(scale3d(cube3d(col=cols[i]), R[i,1], R[i,2], R[i,3]), C[i,1], C[i,2], C[i,3])
      wire3d(b, col=cols[i], lit=FALSE)
      shade3d(b, col=cols[i], alpha=0.1, lit=FALSE)
    }
  } else {
    points3d(C, col=cols, size=6)
  }
  axes3d(edges="bbox", col="black")
  title3d(main=title, col="black", cex=1.5)
}

# 2D Scatter Plot (Base R)
plot_2d_points <- function(coords, color_val, title) {
  if(is.null(coords)) {
    plot(1, type="n", axes=FALSE, xlab="", ylab="", main=paste(title, "(Fail)"))
    return()
  }
  cols <- get_colors(color_val)
  plot(coords, col=cols, pch=19, main=title, xlab="", ylab="", asp=1, cex=1.2)
  grid()
}

# MCAR (Rectangles) Plot (Base R)
plot_mcar <- function(res, color_val, title) {
  if(is.null(res) || is.null(res$Y)) {
    plot(1, type="n", axes=FALSE, xlab="", ylab="", main=paste(title, "(Fail)"))
    return()
  }
  
  Y <- res$Y
  R <- if(is.null(res$R)) res$h else res$R
  cols <- get_colors(color_val)
  
  # Calculate limits
  xmin <- min(Y[,1] - R[,1]); xmax <- max(Y[,1] + R[,1])
  ymin <- min(Y[,2] - R[,2]); ymax <- max(Y[,2] + R[,2])
  
  plot(NA, xlim=c(xmin, xmax), ylim=c(ymin, ymax), main=title, xlab="", ylab="", asp=1)
  grid()
  
  for(i in 1:nrow(Y)) {
    rect(
      xleft   = Y[i,1] - R[i,1],
      ybottom = Y[i,2] - R[i,2],
      xright  = Y[i,1] + R[i,1],
      ytop    = Y[i,2] + R[i,2],
      col     = adjustcolor(cols[i], alpha.f=0.7),
      border  = "black",
      lwd     = 0.5
    )
  }
}

# Validation Metric Plot (Base R)
plot_comp_metric <- function(rv_df, lcmc_df) {
  # Setup 1x2 Layout
  par(mfrow=c(1, 2))
  
  # 1. Residual Variance
  methods <- unique(rv_df$Method)
  cols <- c("red", "blue") # IMDS=Red, I-ISOMAP=Blue
  
  # Setup blank plot
  plot(range(rv_df$Dim), range(rv_df$RV), type="n", 
       main="Residual Variance vs Dim", xlab="Dimension", ylab="1 - R^2")
  grid()
  
  for(i in 1:length(methods)) {
    sub <- subset(rv_df, Method == methods[i])
    lines(sub$Dim, sub$RV, col=cols[i], lwd=2, type="b", pch=19)
  }
  legend("topright", legend=methods, col=cols, lwd=2, pch=19, bty="n")
  
  # 2. LCMC
  plot(range(lcmc_df$k), range(lcmc_df$LCMC), type="n", 
       main="LCMC vs Neighbors (k)", xlab="k", ylab="LCMC")
  grid()
  
  for(i in 1:length(methods)) {
    sub <- subset(lcmc_df, Method == methods[i])
    lines(sub$k, sub$LCMC, col=cols[i], lwd=2, type="b", pch=19)
  }
  legend("topright", legend=methods, col=cols, lwd=2, pch=19, bty="n")
  
  # Reset layout
  par(mfrow=c(1,1))
}

# ------------------------------------------------------------------------------
# 2. CORE ALGORITHMS
# ------------------------------------------------------------------------------
calc_interval_dist <- function(C, R) {
  if(is.null(C)) return(NULL)
  n<-nrow(C); Dp<-matrix(0,n,n); Dm<-matrix(0,n,n)
  for(i in 1:(n-1)) for(j in (i+1):n) {
    dc<-abs(C[i,]-C[j,]); sr<-R[i,]+R[j,]
    Dp[i,j]<-Dp[j,i]<-sqrt(sum((dc+sr)^2)); Dm[i,j]<-Dm[j,i]<-sqrt(sum(pmax(0,dc-sr)^2))
  }
  return(list(minus=Dm, plus=Dp))
}

run_IMDS <- function(dm, dp, k=2) {
  if (is.null(dm)) return(NULL)
  
  # Ensure clean data
  dm[is.na(dm) | is.infinite(dm)] <- max(dm[is.finite(dm)]) * 1.5
  dp[is.na(dp) | is.infinite(dp)] <- max(dp[is.finite(dp)]) * 1.5
  
  n <- nrow(dm)
  D_array <- array(0, dim=c(n, n, 2))
  D_array[,,1] <- dm; D_array[,,2] <- dp
  
  # Try symbolicDA::iscal.SDA first
  tryCatch({
    res <- symbolicDA::iscal.SDA(D_array, d=k, calculateDist=FALSE)
    xprim <- res$xprim
    if(is.null(xprim) || length(dim(xprim)) != 3) stop("Invalid output")
    
    Y <- matrix(0, n, k); R <- matrix(0, n, k)
    for(j in 1:k) {
      Y[,j] <- (xprim[,j,1] + xprim[,j,2])/2
      R[,j] <- (xprim[,j,2] - xprim[,j,1])/2
    }
    return(list(Y = Y, R = R))
  }, error = function(e) {
    # Fallback to internal optimization
    dm_mid <- (dm + dp) / 2
    start_Y <- cmdscale(dm_mid, k = k)
    start_R <- matrix(mean(dm_mid, na.rm = TRUE) * 0.05, n, k)
    stress <- function(p) {
      Y <- matrix(p[1:(n * k)], n); R <- matrix(abs(p[(n * k + 1):length(p)]), n)
      d <- calc_interval_dist(Y, R)
      mask <- upper.tri(dm)
      sum((dm[mask] - d$minus[mask])^2) + sum((dp[mask] - d$plus[mask])^2)
    }
    opt <- optim(c(start_Y, start_R), stress, method = "BFGS", control = list(maxit = 50))
    list(Y = matrix(opt$par[1:(n * k)], n), R = matrix(abs(opt$par[(n * k + 1):length(opt$par)]), n))
  })
}

run_I_ISOMAP <- function(C, R, k=6, ndim=2) {
  if(is.null(C)) return(NULL)
  n <- nrow(C)
  d <- calc_interval_dist(C, R)
  Dm <- d$minus; Dp <- d$plus
  
  Adj <- matrix(Inf, n, n)
  for(i in 1:n) { ord <- order(Dm[i,]); nn <- ord[2:(k+1)]; Adj[i, nn] <- 1; Adj[nn, i] <- 1 }
  
  Gm <- Dm; Gp <- Dp
  Gm[is.infinite(Adj)] <- Inf; Gp[is.infinite(Adj)] <- Inf
  diag(Gm) <- 0; diag(Gp) <- 0
  
  for(k_ in 1:n) {
    if(all(is.infinite(Gm[,k_])) && all(is.infinite(Gm[k_,]))) next
    Sm <- outer(Gm[,k_], Gm[k_,], "+"); Sp <- outer(Gp[,k_], Gp[k_,], "+")
    Mid_curr <- (Gm + Gp) / 2; Mid_new  <- (Sm + Sp) / 2
    idx <- which(!is.na(Mid_new) & !is.na(Mid_curr) & Mid_new < Mid_curr)
    if(length(idx) > 0) { Gm[idx] <- Sm[idx]; Gp[idx] <- Sp[idx] }
  }
  
  if(any(is.infinite(Gp))) {
    max_val <- max(Gp[is.finite(Gp)])
    Gm[is.infinite(Gm)] <- max_val * 1.5; Gp[is.infinite(Gp)] <- max_val * 1.5
  }
  
  res <- run_IMDS(Gm, Gp, k=ndim)
  if(!is.null(res)) res$G_mid <- (Gm + Gp)/2 
  return(res)
}

# ------------------------------------------------------------------------------
# 3. COMPARISON LOGIC
# ------------------------------------------------------------------------------
run_validation_comparison <- function(C, R, max_dim=10, k_iso_fixed=6, max_k_lcmc=20) {
  if(is.null(C)) return(list(rv=data.frame(), lcmc=data.frame()))
  
  iso_base <- run_I_ISOMAP(C, R, k=k_iso_fixed, ndim=2)
  if(is.null(iso_base)) return(list(rv=data.frame(), lcmc=data.frame()))
  D_geo <- iso_base$G_mid; mask <- upper.tri(D_geo)
  
  # RV vs Dim
  rv_res <- data.frame()
  cat("   Calculating RV (d=1...", max_dim, ")... \n", sep="")
  for(d in 1:max_dim) {
    # IMDS
    din <- calc_interval_dist(C, R)
    imds <- run_IMDS(din$minus, din$plus, k=d)
    if(!is.null(imds)) {
      dm<-(calc_interval_dist(imds$Y,imds$R)$minus+calc_interval_dist(imds$Y,imds$R)$plus)/2
      rv_res <- rbind(rv_res, data.frame(Method="IMDS", Dim=d, RV=1-cor(D_geo[mask], dm[mask])^2))
    }
    # I-ISOMAP
    iiso <- run_I_ISOMAP(C, R, k=k_iso_fixed, ndim=d)
    if(!is.null(iiso)) {
      dm<-(calc_interval_dist(iiso$Y,iiso$R)$minus+calc_interval_dist(iiso$Y,iiso$R)$plus)/2
      rv_res <- rbind(rv_res, data.frame(Method="I-ISOMAP", Dim=d, RV=1-cor(D_geo[mask], dm[mask])^2))
    }
  }
  
  # LCMC vs K
  din <- calc_interval_dist(C, R)
  emb_imds <- run_IMDS(din$minus, din$plus, k=2)
  emb_iiso <- run_I_ISOMAP(C, R, k=k_iso_fixed, ndim=2)
  D_high <- din$minus
  
  ks <- seq(2, max_k_lcmc, by=2); lcmc_res <- data.frame(); n <- nrow(C)
  get_lcmc <- function(D_lo, k_) {
    s<-0; for(i in 1:n) {
      nh<-order(D_high[i,])[2:(k_+1)]; nl<-order(D_lo[i,])[2:(k_+1)]
      s<-s+length(intersect(nh,nl))/k_
    }
    mean(s)-k_/(n-1)
  }
  
  cat("   Calculating LCMC (k=2...", max_k_lcmc, ")... \n", sep="")
  if(!is.null(emb_imds) && !is.null(emb_iiso)) {
    D_l_im <- calc_interval_dist(emb_imds$Y, emb_imds$R)$minus
    D_l_ii <- calc_interval_dist(emb_iiso$Y, emb_iiso$R)$minus
    for(k_ in ks) {
      lcmc_res <- rbind(lcmc_res, data.frame(Method="IMDS", k=k_, LCMC=get_lcmc(D_l_im, k_)))
      lcmc_res <- rbind(lcmc_res, data.frame(Method="I-ISOMAP", k=k_, LCMC=get_lcmc(D_l_ii, k_)))
    }
  }
  return(list(rv=rv_res, lcmc=lcmc_res))
}

# ------------------------------------------------------------------------------
# 4. MASTER FUNCTIONS
# ------------------------------------------------------------------------------
aggregate_numerical <- function(X, groups=NULL, n_intervals=30, k_iso=5, method="manifold") {
  X <- as.matrix(X)
  if(method == "euclidean") { km <- kmeans(X, centers=n_intervals, nstart=10)
  } else { iso <- vegan::isomap(dist(X), k=k_iso, ndim=3); km <- kmeans(iso$points, centers=n_intervals, nstart=10) }
  C <- matrix(0, n_intervals, ncol(X)); R <- matrix(0, n_intervals, ncol(X)); new_groups <- numeric(n_intervals)
  for(i in 1:n_intervals) {
    idx <- which(km$cluster == i); sub <- X[idx,,drop=FALSE]
    if(nrow(sub) < 2) { C[i,] <- sub; R[i,] <- 0 } else {
      mins <- apply(sub, 2, min); maxs <- apply(sub, 2, max); C[i,] <- (mins + maxs)/2; R[i,] <- (maxs - mins)/2
    }
    if(!is.null(groups)) { if(is.numeric(groups)) new_groups[i] <- mean(groups[idx]) else new_groups[i] <- as.numeric(as.factor(groups[idx]))[1] }
  }
  return(list(C=C, R=R, groups=new_groups))
}

# Data Generators (With Noise)
gen_swiss_roll <- function(N=1000) {
  t <- 1.5 * pi * (1 + 2 * runif(N)); h <- 21 * runif(N)
  X <- cbind(t*cos(t), h, t*sin(t)) + matrix(rnorm(N*3, 0, 0.05), N, 3)
  data.frame(x=X[,1], y=X[,2], z=X[,3], t=t) 
}
gen_s_curve <- function(N=1000) {
  t <- 3 * pi * (runif(N) - 0.5); y <- 2 * runif(N)
  X <- cbind(sin(t), y, sign(t)*(cos(t)-1)) + matrix(rnorm(N*3, 0, 0.05), N, 3)
  data.frame(x=X[,1], y=X[,2], z=X[,3], t=t)
}
gen_fish_bowl <- function(N=1000) {
  u<-runif(N,0,2*pi); v<-runif(N,0,1.5)
  X <- cbind(sin(v)*cos(u), sin(v)*sin(u), cos(v)) + matrix(rnorm(N*3, 0, 0.05), N, 3)
  data.frame(x=X[,1], y=X[,2], z=X[,3], t=v)
}

# --- MASTER RUNNERS ---

run_benchmark_study <- function(data_type="Swiss Roll", N=1000, n_intervals=200, k=6) {
  cat(paste0("\n=== BENCHMARK: ", data_type, " ===\n"))
  if(data_type=="Swiss Roll") df <- gen_swiss_roll(N) else if(data_type=="S-Curve") df <- gen_s_curve(N) else df <- gen_fish_bowl(N)
  X <- as.matrix(df[,1:3]); t <- df$t
  
  agg_euc <- aggregate_numerical(X, t, n_intervals, method="euclidean")
  agg_man <- aggregate_numerical(X, t, n_intervals, method="manifold", k_iso=10)
  
  # Fig 1.1: 3D Plots
  cat("-> Fig-1.1: 3D Plots (Check Windows)...\n")
  plot_3d_rgl(X, t, paste("Fig-1.1(a): Raw", data_type))
  plot_3d_rgl(agg_euc$C, agg_euc$groups, paste("Fig-1.1(b): Euc Agg"), R=agg_euc$R)
  plot_3d_rgl(agg_man$C, agg_man$groups, paste("Fig-1.1(c): Man Agg"), R=agg_man$R)
  
  # Fig 1.2: Raw (MDS, ISOMAP) - 1x2
  cat("-> Fig-1.2: Raw Embeddings...\n")
  par(mfrow=c(1, 2))
  plot_2d_points(cmdscale(dist(X), k=2), t, "MDS")
  plot_2d_points(vegan::isomap(dist(X),k=10)$points, t, "ISOMAP")
  par(mfrow=c(1,1))
  
  # Fig 1.3: Euc Agg (IMDS, I-ISOMAP) - 1x2
  cat("-> Fig-1.3: Raw K-means Embeddings...\n")
  par(mfrow=c(1, 2))
  C<-agg_euc$C; R<-agg_euc$R; G<-agg_euc$groups; di<-calc_interval_dist(C,R)
  plot_mcar(run_IMDS(di$minus,di$plus), G, "IMDS")
  plot_mcar(run_I_ISOMAP(C,R,k=k), G, "I-ISOMAP")
  par(mfrow=c(1,1))
  
  # Fig 1.4: Manifold Agg (IMDS, I-ISOMAP) - 1x2
  cat("-> Fig-1.4: Geo K-means Embeddings...\n")
  par(mfrow=c(1, 2))
  C<-agg_man$C; R<-agg_man$R; G<-agg_man$groups; di<-calc_interval_dist(C,R)
  plot_mcar(run_IMDS(di$minus,di$plus), G, "IMDS")
  plot_mcar(run_I_ISOMAP(C,R,k=k), G, "I-ISOMAP")
  par(mfrow=c(1,1))
  
  # Fig 4: Validation - 1x2
  cat("-> Fig-4: Validation...\n")
  res_val <- run_validation_comparison(C, R, k_iso_fixed=k)
  plot_comp_metric(res_val$rv, res_val$lcmc)
}

run_real_numerical_study <- function(X, labels, n_intervals=30, k_iso=6) {
  cat("\n=== REAL NUMERICAL STUDY ===\n")
  X <- as.matrix(X)
  agg_euc <- aggregate_numerical(X, labels, n_intervals, method="euclidean")
  agg_man <- aggregate_numerical(X, labels, n_intervals, method="manifold", k_iso=k_iso)
  
  # Fig 2.1
  par(mfrow=c(1, 2))
  plot_2d_points(cmdscale(dist(X), k=2), labels, "MDS")
  plot_2d_points(vegan::isomap(dist(X),k=k_iso)$points, labels, "ISOMAP")
  par(mfrow=c(1,1))
  
  # Fig 2.2
  par(mfrow=c(1, 2))
  C<-agg_euc$C; R<-agg_euc$R; G<-agg_euc$groups; di<-calc_interval_dist(C,R)
  plot_mcar(run_IMDS(di$minus,di$plus), G, "IMDS")
  plot_mcar(run_I_ISOMAP(C,R,k=k_iso), G, "I-ISOMAP")
  par(mfrow=c(1,1))
  
  # Fig 2.3
  par(mfrow=c(1, 2))
  C<-agg_man$C; R<-agg_man$R; G<-agg_man$groups; di<-calc_interval_dist(C,R)
  plot_mcar(run_IMDS(di$minus,di$plus), G, "IMDS")
  plot_mcar(run_I_ISOMAP(C,R,k=k_iso), G, "I-ISOMAP")
  par(mfrow=c(1,1))
  
  # Fig 4
  res_val <- run_validation_comparison(C, R, k_iso_fixed=k_iso)
  plot_comp_metric(res_val$rv, res_val$lcmc)
}

run_native_interval_study <- function(min_data, max_data, labels=NULL, k=6) {
  cat("\n=== NATIVE INTERVAL STUDY ===\n")
  C<-(min_data+max_data)/2; R<-(max_data-min_data)/2; if(is.null(labels)) labels<-rep(1,nrow(C))
  
  # Fig 3.1
  par(mfrow=c(1, 2))
  di<-calc_interval_dist(C,R)
  plot_mcar(run_IMDS(di$minus,di$plus), labels, "IMDS")
  plot_mcar(run_I_ISOMAP(C,R,k=k), labels, "I-ISOMAP")
  par(mfrow=c(1,1))
  
  # Fig 4
  res_val <- run_validation_comparison(C, R, k_iso_fixed=k)
  plot_comp_metric(res_val$rv, res_val$lcmc)
}

# ------------------------------------------------------------------------------
# 5. EXECUTION
# ------------------------------------------------------------------------------
close_all_3d <- function() { while (rgl.cur() > 0) rgl.close() }; close_all_3d()

run_benchmark_study("Swiss Roll", N=500, n_intervals=50, k=6)

#data(iris)
#run_real_numerical_study(iris[,1:4], as.numeric(iris$Species), n_intervals=30, k_iso=8)

#C_sim <- matrix(rnorm(100), 20, 5); R_sim <- matrix(runif(100, 0.1, 0.5), 20, 5)
#run_native_interval_study(C_sim - R_sim, C_sim + R_sim, labels=rep(1:4, each=5), k=4)