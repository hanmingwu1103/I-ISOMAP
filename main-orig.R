# ==============================================================================
# I-ISOMAP: Nonlinear Dimensionality Reduction for Interval-Valued Data
# Complete R Implementation
# Features: Manifold Aggregation, 3D Box Visualization, n=200 Intervals
# Colors: RColorBrewer "Spectral" Palette
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. SETUP & LIBRARIES
# ------------------------------------------------------------------------------
install_if_missing <- function(p) {
  if (!require(p, character.only = TRUE)) { 
    install.packages(p)
    library(p, character.only = TRUE)
  }
}

# Install dependencies
install_if_missing("rgl")          # 3D Visualization
install_if_missing("vegan")        # ISOMAP
install_if_missing("cluster")      # K-means
install_if_missing("ggplot2")      # 2D Plotting
install_if_missing("gridExtra")    # Arranging plots
install_if_missing("MASS")         # Math helpers
install_if_missing("dslabs")       # MNIST Data
install_if_missing("RColorBrewer") # Spectral Palette

# Helper to clear open 3D windows
close_all_3d <- function() { 
  while (rgl.cur() > 0) rgl.close() 
}

set.seed(12345)

# ------------------------------------------------------------------------------
# 1. VISUALIZATION FUNCTIONS (3D BOXES & 2D RECTANGLES)
# ------------------------------------------------------------------------------

# Function to draw intervals as 3D wireframe boxes
plot_3d_boxes <- function(C, R, colors, title_text) {
  open3d()
  bg3d("white")
  par3d(windowRect = c(20, 30, 800, 800)) 
  view3d(theta = 35, phi = 25) 
  
  xlim <- range(C[,1]-R[,1], C[,1]+R[,1])
  ylim <- range(C[,2]-R[,2], C[,2]+R[,2])
  zlim <- range(C[,3]-R[,3], C[,3]+R[,3])
  
  plot3d(C, type="n", xlab="x", ylab="y", zlab="z", 
         xlim=xlim, ylim=ylim, zlim=zlim, main=title_text, aspect="iso")
  
  n <- nrow(C)
  for(i in 1:n) {
    # Create box scaled by radii at center C
    my_box <- translate3d(
      scale3d(cube3d(col = colors[i]), R[i,1], R[i,2], R[i,3]),
      C[i,1], C[i,2], C[i,3]
    )
    # Wireframe edges (Thicker for visibility)
    wire3d(my_box, col = colors[i], lit = FALSE, lwd = 2.0)
    # Faint fill (High transparency)
    shade3d(my_box, col = colors[i], alpha = 0.1, lit = FALSE)
  }
  axes3d(edges="bbox", col="black")
  title3d(main=title_text, col="black", cex=1.5)
}

# Function to plot 2D MCAR with Spectral Palette
plot_mcar <- function(res, color_val, title) {
  df <- data.frame(x = res$Y[,1], y = res$Y[,2], w = res$R[,1], h = res$R[,2], col = color_val)
  
  ggplot(df, aes(x=x, y=y)) +
    geom_rect(aes(xmin=x-w, xmax=x+w, ymin=y-h, ymax=y+h, fill=col), 
              color="black", size=0.2, alpha=0.7) +
    # Use Spectral Palette for continuous data via distiller
    scale_fill_distiller(palette = "Spectral") +
    ggtitle(title) + theme_minimal() + coord_fixed() +
    theme(legend.position="none", 
          plot.title = element_text(size=10, face="bold"),
          axis.title = element_blank())
}

# ------------------------------------------------------------------------------
# 2. CORE ALGORITHMS
# ------------------------------------------------------------------------------

calc_interval_dist <- function(C, R) {
  n <- nrow(C)
  D_minus <- matrix(0, n, n)
  D_plus <- matrix(0, n, n)
  for(i in 1:(n-1)) {
    for(j in (i+1):n) {
      dc <- abs(C[i,] - C[j,])
      sr <- R[i,] + R[j,]
      D_plus[i,j] <- D_plus[j,i] <- sqrt(sum((dc + sr)^2))
      inner_term <- pmax(0, dc - sr)
      D_minus[i,j] <- D_minus[j,i] <- sqrt(sum(inner_term^2))
    }
  }
  return(list(minus=D_minus, plus=D_plus))
}

run_IMDS <- function(delta_minus, delta_plus, k=2) {
  n <- nrow(delta_minus)
  delta_mid <- (delta_minus + delta_plus)/2
  if(any(is.infinite(delta_mid))) 
    delta_mid[is.infinite(delta_mid)] <- max(delta_mid[is.finite(delta_mid)]) * 1.5
  
  start_Y <- cmdscale(delta_mid, k=k)
  start_R <- matrix(mean(delta_mid[is.finite(delta_mid)])*0.05, n, k)
  par_start <- c(as.vector(start_Y), as.vector(start_R))
  
  stress_fun <- function(par) {
    Y <- matrix(par[1:(n*k)], n, k)
    R <- matrix(abs(par[(n*k+1):(2*n*k)]), n, k) 
    dists <- calc_interval_dist(Y, R)
    mask <- upper.tri(delta_minus)
    loss <- sum((delta_minus[mask] - dists$minus[mask])^2) + 
      sum((delta_plus[mask] - dists$plus[mask])^2)
    return(loss)
  }
  
  opt <- optim(par_start, stress_fun, method="BFGS", control=list(maxit=300))
  return(list(Y=matrix(opt$par[1:(n*k)], n, k), R=matrix(abs(opt$par[(n*k+1):(2*n*k)]), n, k)))
}

run_IPCA <- function(C, R) {
  pca <- prcomp(C, scale.=FALSE)
  return(list(Y=pca$x[,1:2], R=abs(R %*% pca$rotation[,1:2])))
}

run_I_ISOMAP <- function(C, R, k=6, ndim=2) {
  n <- nrow(C)
  dists <- calc_interval_dist(C, R)
  D_minus <- dists$minus; D_plus <- dists$plus
  
  Adj <- matrix(Inf, n, n)
  for(i in 1:n) {
    ord <- order(D_minus[i,])
    nn <- ord[2:(k+1)] 
    Adj[i, nn] <- 1; Adj[nn, i] <- 1
  }
  
  G_minus <- matrix(Inf, n, n); diag(G_minus) <- 0
  G_plus  <- matrix(Inf, n, n); diag(G_plus) <- 0
  is_conn <- which(Adj == 1, arr.ind = TRUE)
  G_minus[is_conn] <- D_minus[is_conn]
  G_plus[is_conn]  <- D_plus[is_conn]
  
  for(k_node in 1:n) {
    for(i in 1:n) {
      for(j in 1:n) {
        sum_minus <- G_minus[i, k_node] + G_minus[k_node, j]
        sum_plus  <- G_plus[i, k_node]  + G_plus[k_node, j]
        c_prop <- (sum_minus + sum_plus) / 2
        c_curr <- (G_minus[i,j] + G_plus[i,j]) / 2
        if(c_prop < c_curr) {
          G_minus[i,j] <- sum_minus; G_plus[i,j] <- sum_plus
        }
      }
    }
  }
  
  if(any(is.infinite(G_plus))) {
    max_val <- max(G_plus[is.finite(G_plus)])
    G_minus[is.infinite(G_minus)] <- max_val * 1.5
    G_plus[is.infinite(G_plus)]   <- max_val * 1.5
  }
  
  res <- run_IMDS(G_minus, G_plus, k=ndim)
  res$G_mid <- (G_minus + G_plus)/2
  return(res)
}

calc_IRV <- function(G_mid, Y, R) {
  dists <- calc_interval_dist(Y, R)
  D_emb_mid <- (dists$minus + dists$plus)/2
  mask <- upper.tri(G_mid)
  return(1 - cor(G_mid[mask], D_emb_mid[mask])^2)
}

calc_LCMC <- function(C, R, Y, R_emb, k=5) {
  n <- nrow(C)
  D_high <- calc_interval_dist(C, R)$minus
  D_low  <- calc_interval_dist(Y, R_emb)$minus
  score <- 0
  for(i in 1:n) {
    nn_high <- order(D_high[i,])[2:(k+1)]
    nn_low  <- order(D_low[i,])[2:(k+1)]
    score <- score + length(intersect(nn_high, nn_low)) / k
  }
  return(mean(score) - k/(n-1))
}

# ------------------------------------------------------------------------------
# 3. DATA GENERATION & AGGREGATION
# ------------------------------------------------------------------------------

gen_swiss_roll <- function(N=500) {
  t <- 1.5 * pi * (1 + 2 * runif(N))
  h <- 21 * runif(N)
  data.frame(x=t*cos(t), y=h, z=t*sin(t), t=t) 
}
gen_scurve <- function(N=1000) {
  t <- 3 * pi * (runif(N) - 0.5)
  y <- 2 * runif(N)
  x <- sin(t); z <- sign(t) * (cos(t) - 1)
  data.frame(x=x, y=y, z=z, t=t)
}
gen_fish_bowl <- function(N=1000) {
  u <- runif(N, 0, 2*pi); v <- runif(N, 0, 1.5)
  data.frame(x=sin(v)*cos(u), y=sin(v)*sin(u), z=cos(v), t=v)
}

aggregate_data <- function(df, n_intervals=200, method="manifold", k_iso=10) {
  X <- df[,1:3]
  if(method == "euclidean") {
    km <- kmeans(X, centers=n_intervals, nstart=5)
  } else {
    iso <- vegan::isomap(dist(X), k=k_iso, ndim=3)
    km <- kmeans(iso$points, centers=n_intervals, nstart=5)
  }
  
  C <- matrix(0, n_intervals, 3); R <- matrix(0, n_intervals, 3); Col <- numeric(n_intervals)
  for(i in 1:n_intervals) {
    idx <- which(km$cluster == i)
    sub <- X[idx,]
    if(length(idx)==1) sub <- matrix(as.numeric(sub), 1, 3)
    mins <- apply(sub, 2, min); maxs <- apply(sub, 2, max)
    C[i,] <- (mins + maxs)/2; R[i,] <- (maxs - mins)/2
    Col[i] <- mean(df$t[idx])
  }
  return(list(C=C, R=R, Col=Col))
}

# ------------------------------------------------------------------------------
# 4. SIMULATION WORKFLOW
# ------------------------------------------------------------------------------

run_simulation_study <- function(data_type="Swiss Roll") {
  cat(paste0("\n=== Running Simulation: ", data_type, " ===\n"))
  
  # 1. Generate Raw Data
  if(data_type=="Swiss Roll") df <- gen_swiss_roll(1000)
  if(data_type=="S-Curve")    df <- gen_scurve(1000)
  if(data_type=="Fish Bowl")  df <- gen_fish_bowl(1000)
  
  # --- Color Setup (Spectral) ---
  # Create function to interpolate Spectral palette
  spectral_ramp <- colorRampPalette(brewer.pal(11, "Spectral"))
  
  # Map raw 't' values to Spectral colors (using rank to ensure full spectrum use)
  raw_ranks <- rank(df$t)
  raw_cols  <- spectral_ramp(1000)[raw_ranks]
  
  # Plot Raw Data (Points)
  open3d()
  plot3d(df[,1:3], col=raw_cols, size=4, main=paste(data_type, "Raw Data"))
  
  # 2. Aggregation Strategy Analysis (Plotting 3D Boxes)
  
  # A. Euclidean Aggregation
  cat("-> Euclidean Aggregation (n=200)...\n")
  agg_euc <- aggregate_data(df, n_intervals=200, method="euclidean")
  euc_cols <- spectral_ramp(200)[rank(agg_euc$Col)]
  plot_3d_boxes(agg_euc$C, agg_euc$R, euc_cols, paste(data_type, "KMS(X) - Euclidean Agg"))
  
  # B. Manifold Aggregation
  cat("-> Manifold Aggregation (n=200)...\n")
  agg_man <- aggregate_data(df, n_intervals=200, method="manifold", k_iso=10)
  man_cols <- spectral_ramp(200)[rank(agg_man$Col)]
  plot_3d_boxes(agg_man$C, agg_man$R, man_cols, paste(data_type, "KMS(D_G) - Manifold Agg"))
  
  # 3. Embeddings
  cat("-> Calculating Embeddings...\n")
  C <- agg_man$C; R <- agg_man$R; Col <- agg_man$Col
  
  cat("-> run_IPCA...\n")
  res_ipca <- run_IPCA(C, R)
  
  cat("-> calc_interval_dist...\n")
  d_in     <- calc_interval_dist(C, R)
  cat("-> run_IMDS...\n")
  res_imds <- run_IMDS(d_in$minus, d_in$plus, k=2)
  cat("-> run_I_ISOMAP...\n")
  res_iiso <- run_I_ISOMAP(C, R, k=6, ndim=2)
  
  # 4. Plot 2D Results (Using scale_fill_distiller with Spectral)
  p1 <- plot_mcar(res_ipca, Col, paste("IPCA:", data_type))
  p2 <- plot_mcar(res_imds, Col, paste("IMDS:", data_type))
  p3 <- plot_mcar(res_iiso, Col, paste("I-ISOMAP:", data_type))
  grid.arrange(p1, p2, p3, ncol=3)
  
  # 5. Quality Indices vs K
  cat("-> Calculating Indices...\n")
  ks <- 4:12
  metrics <- data.frame(k=ks, IRV=NA, LCMC=NA)
  for(i in 1:length(ks)) {
    try({
      tmp <- run_I_ISOMAP(C, R, k=ks[i], ndim=2)
      metrics$IRV[i]  <- calc_IRV(tmp$G_mid, tmp$Y, tmp$R)
      metrics$LCMC[i] <- calc_LCMC(C, R, tmp$Y, tmp$R, k=5)
    }, silent=TRUE)
  }
  
  g1 <- ggplot(metrics, aes(x=k, y=IRV)) + geom_line(color="steelblue") + geom_point() + theme_bw() + ggtitle("IRV vs k")
  g2 <- ggplot(metrics, aes(x=k, y=LCMC)) + geom_line(color="darkred") + geom_point() + theme_bw() + ggtitle("LCMC vs k")
  grid.arrange(g1, g2, ncol=2)
}

# ------------------------------------------------------------------------------
# 5. REAL DATA WORKFLOW
# ------------------------------------------------------------------------------

run_real_data_study <- function() {
  cat("\n=== Running Real Data Study ===\n")
  
  # --- A. MNIST Proxy ---
  N <- 300; X <- matrix(rnorm(N*50), N, 50)
  t <- seq(0, 1, length.out=100)
  X[1:100, 1:2] <- cbind(t*5, t) 
  X[101:200, 1:2] <- cbind(10 + 3*cos(t*pi), 3*sin(t*pi)) 
  X[201:300, 1:2] <- cbind(20, 0) + matrix(rnorm(200),100,2)*0.5
  labels <- rep(1:3, each=100)
  
  df_mnist <- data.frame(X, t=labels)
  agg <- aggregate_data(df_mnist, n_intervals=60, method="manifold", k_iso=8)
  
  pm1 <- plot_mcar(run_IPCA(agg$C, agg$R), agg$Col, "MNIST: IPCA")
  pm2 <- plot_mcar(run_I_ISOMAP(agg$C, agg$R, k=5), agg$Col,  "MNIST: I-ISOMAP")
  grid.arrange(pm1, pm2, ncol=2)
  
  # --- B. Face Data ---
  C_f <- matrix(0, 27, 5); R_f <- matrix(0, 27, 5)
  theta <- seq(0, pi, length.out=9)
  col_f <- rep(theta, each=3) # Use continuous angle for Spectral mapping
  
  for(i in 1:9) {
    base <- c(10*cos(theta[i]), 10*sin(theta[i]), 0, 0, 0)
    for(j in 1:3) {
      C_f[(i-1)*3+j, ] <- base + rnorm(5, 0, 0.5)
      R_f[(i-1)*3+j, ] <- runif(5, 0.2, 0.5)
    }
  }
  
  pf1 <- plot_mcar(run_IPCA(C_f, R_f), col_f, "Face: IPCA")
  pf2 <- plot_mcar(run_I_ISOMAP(C_f, R_f, k=4), col_f, "Face: I-ISOMAP")
  grid.arrange(pf1, pf2, ncol=2)
}

# ------------------------------------------------------------------------------
# 6. EXECUTE
# ------------------------------------------------------------------------------
close_all_3d()
run_simulation_study("Swiss Roll")
#run_real_data_study()



