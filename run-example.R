
# ------------------------------------------------------------------------------
# 5. EXECUTION
# ------------------------------------------------------------------------------
close_all_3d <- function() {
  while (rgl.cur() > 0)
    rgl.close()
}
close_all_3d()


source("main.R")

run_benchmark_study("Swiss Roll",
                    N = 500,
                    n_intervals = 50,
                    k = 9)

#data(iris)
#run_real_numerical_study(iris[,1:4], as.numeric(iris$Species), n_intervals=30, k_iso=8)

#C_sim <- matrix(rnorm(100), 20, 5); R_sim <- matrix(runif(100, 0.1, 0.5), 20, 5)
#run_native_interval_study(C_sim - R_sim, C_sim + R_sim, labels=rep(1:4, each=5), k=4)


