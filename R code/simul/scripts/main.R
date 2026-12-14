library(doParallel)
source("../../src/func_lib.R")
source("../../src/mdl.R")

# ---- settings ---------------------------------------------------------------
method    <- "BFMAN"   # "BFMAN", "MGPS" or "CUSP"
scenarios <- 1:7       # paper scenarios, files written by data_gen.R
num_iter  <- 25000
num_burn  <- 10000
K         <- 10        # BFMAN upper bound (same starting value as MGPS)
c_thr     <- 0.05      # BFMAN retention threshold (95%-zeros rule)

collect <- function(output, name) unlist(lapply(output, function(o) o[[name]]))

for (s in scenarios){
  file <- list.files("../data", full.names = TRUE,
                     pattern = sprintf("^simul_data_S%d_.*\\.RData$", s))
  load(file)           # loads 'data' and 'setting'
  num_rep <- length(data)
  # Parallel computation over replications
  registerDoParallel(50)
  output <- foreach(rep = 1:num_rep,
                    .packages = c("LaplacesDemon",
                                  "tidyverse",
                                  "FactoMineR",
                                  "MASS")
                    ) %dopar%
    {Y <- data[[rep]]$Y
    Lambda0 <- data[[rep]]$Lambda
    eta0 <- data[[rep]]$eta
    Sigma0 <- data[[rep]]$Sigma
    if (method == "BFMAN") {
      fit <- BFMAN_2chains(Y, num_iter = num_iter, num_burn = num_burn,
                           eta0 = eta0, Lambda0 = Lambda0, Sigma0 = Sigma0,
                           K = K, c_thr = c_thr, verbose = FALSE)
      fit[c("RV_Lambda", "RV_eta", "RV_Lambda_all", "RV_eta_all", "theta_est",
            "k_est", "congruence", "auc", "chosen")]
    } else if (method == "MGPS") {
      MGPS(Y, num_iter, num_burn,
           eta0=eta0,
           Lambda0=Lambda0,
           Sigma0=Sigma0)
    } else {
      # NOTE: CUSP() must return the number of ACTIVE factors (mode of Hstar)
      CUSP(y = Y, thin = 5,
           N_sampl = num_iter, N_burn = num_burn,
           eta0=eta0,
           Lambda0=Lambda0)
    }}
  stopImplicitCluster()

  # Reorganize the results (one value per replication; theta_est has K values
  # per replication, as before)
  RV_Lambda     <- collect(output, "RV_Lambda")
  RV_eta        <- collect(output, "RV_eta")
  RV_Lambda_all <- collect(output, "RV_Lambda_all")
  RV_eta_all    <- collect(output, "RV_eta_all")
  theta_est     <- collect(output, "theta_est")
  k_est         <- collect(output, "k_est")
  congruence    <- collect(output, "congruence")
  auc           <- collect(output, "auc")
  chosen        <- collect(output, "chosen")
  output_name <- sprintf("../results/%s_%s_iter%d.Rdata", method,
                         gsub("^simul_data_|\\.RData$", "", basename(file)),
                         num_iter)
  save(RV_Lambda, RV_eta, RV_Lambda_all, RV_eta_all, theta_est, k_est,
       congruence, auc, chosen, setting, file = output_name)
}
