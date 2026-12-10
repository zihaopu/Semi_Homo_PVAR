# Simulation replication. Run this saved script with Rscript or Source.
# Options: simulation.reps (default 5000), simulation.mini (default FALSE),
# simulation.output_dir (default Output beside this script).
# Power scripts also accept simulation.design = "B2" or "B3".

if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
simulation_code_dir <- local({
  source_files <- unlist(lapply(sys.frames(), function(frame) frame$ofile),
                         use.names = FALSE)
  candidate_files <- rev(source_files)
  if (interactive()) {
    editor_path <- tryCatch({
      if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
        rstudioapi::getSourceEditorContext()$path
      } else {
        editor_context <- get0(".rs.api.getSourceEditorContext", mode = "function")
        if (is.null(editor_context)) "" else editor_context()$path
      }
    }, error = function(e) "")
    candidate_files <- c(candidate_files, editor_path)
  }
  script_flag <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  candidate_files <- c(candidate_files, sub("^--file=", "", script_flag))
  candidate_files <- candidate_files[!is.na(candidate_files) & nzchar(candidate_files)]
  candidate_dirs <- unique(c(dirname(candidate_files), getwd()))
  matching_dirs <- candidate_dirs[file.exists(file.path(candidate_dirs, "Pooling_power_PVAR_GARCH_bbarDbc.R"))]
  if (!length(matching_dirs)) {
    stop("Open this saved simulation script in RStudio, or run it with Rscript or source().")
  }
  normalizePath(matching_dirs[1L], winslash = "/", mustWork = TRUE)
})
simulation_mini <- isTRUE(getOption("simulation.mini", FALSE))
simulation_reps <- getOption("simulation.reps", 5000L)
stopifnot(length(simulation_reps) == 1L, is.finite(simulation_reps),
          simulation_reps >= 2L, simulation_reps == as.integer(simulation_reps))
output_dir <- getOption("simulation.output_dir", file.path(simulation_code_dir, "Output"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

simulation_design <- getOption("simulation.design", "B2")
stopifnot(length(simulation_design) == 1L, simulation_design %in% c("B2", "B3"))
heterogeneity_fraction <- c(B2 = 0.5, B3 = 0.25)[simulation_design]

library(MASS)
library(foreach)
if (!foreach::getDoParRegistered()) foreach::registerDoSEQ()
set.seed(2026)

##### 1. Generate data #####
### 1.1 true parameter####


# spectral radius
adjust_spectral_radius <- function(A_, target_radius) {
  # ??SVD??
  svd_result <- svd(A_)
  
  # ?????
  singular_values <- svd_result$d
  
  # ???????
  current_radius <- max(singular_values)
  
  # ??????
  scaling_factor <- target_radius / current_radius
  
  # ?????
  adjusted_singular_values <- singular_values * scaling_factor
  
  # ??????
  adjusted_A <- svd_result$u %*% diag(adjusted_singular_values) %*% t(svd_result$v)
  
  return(adjusted_A)
}


spectral_radius = function(mat){
  eigenvalues <- eigen(mat)$values
  return( max(abs(eigenvalues)))
}

vecterization = function(mat){
  vec_mat = matrix(0,nrow(mat) * ncol(mat),1)
  for (z in 1:ncol(mat)) {
    vec_mat[((z-1)*nrow(mat)+1):(z*nrow(mat))] = mat[,z]
  }
  return(vec_mat)
}

matrization = function(vec, nrow_, ncol_ ){
  vec_mat = matrix(0,nrow_, ncol_)
  for (i in 1:ncol_) {
    vec_mat[,i] = vec[(i*nrow_-nrow_+1):(i*nrow_)]
  }
  return(vec_mat)
}

# generate_random_covariance_matrix <- function(m_) {
#   # Generate a random matrix
#   AA <- matrix(rnorm(m_ * m_), nrow = m_)
#   
#   # Create a covariance matrix by multiplying A with its transpose
#   cov_matrix <- t(AA) %*% AA
#   
#   # To make it a proper covariance matrix, we can normalize it
#   cov_matrix <- cov_matrix / max(abs(cov_matrix))  # Normalize for stability
#   
#   # # Ensure diagonal elements are at least min_diag_value
#   # diag(cov_matrix) <- pmax(diag(cov_matrix), min_diag_value)
#   
#   return(cov_matrix)
# }

generate_cov_matrix <- function(m_) {
  # Step 1: Create a random matrix
  mat <- matrix(runif(m_ * m_, min = 0, max = 0.5), nrow = m_,ncol = m_)
  
  # Step 2: Set diagonal elements larger than off-diagonal
  diag(mat) <- rep(1,m_)  # Diagonal elements > 1
  mat[lower.tri(mat)] <- mat[upper.tri(mat)]  # Make it symmetric
  
  # Step 3: Normalize the matrix
  # mat <- mat / max(abs(mat))  # Normalize to make the sum of elements = 1'
  
  
  return(mat)
}

trace <- function(M) sum(diag(M))

test_var_fun <- function(Z_, t1_,t2_,t3_,t4_){
  return(Z_[t1_] * Z_[t2_] * Z_[t3_] * Z_[t4_] )
}


i_N = if (simulation_mini) 2L else 3L
i_T = if (simulation_mini) 2L else 3L
reps = simulation_reps
m = 2
d = 2



generate_bekk_params_robust <- function(m_) {
  # 1. ?????????CC
  generate_posdef <- function(m_) {
    FF <- matrix(rnorm(m_^2, mean=0.5, sd=0.15), m_, m_)
    crossprod(FF)  # ?????
  }
  
  CC <- chol(generate_posdef(m_))  # ???Cholesky??
  
  # 2. ????????AA?BB
  generate_stable_matrix <- function(m_, diag_range) {
    M <- matrix(0, m_, m_)
    diag(M) <- runif(m_, diag_range[1], diag_range[2])
    M[lower.tri(M)] <- M[upper.tri(M)] <- runif(sum(lower.tri(M)), -0.1, 0.1)
    M
  }
  
  # 3. ??????????
  for(attempt in 1:1000) {
    AA <- generate_stable_matrix(m_, c(0.1, 0.2))
    BB <- generate_stable_matrix(m_, c(0.2, 0.3))
    
    # ???????
    kronecker_sum <- kronecker(AA, AA) + kronecker(BB, BB)
    max_eigen <- max(Re(eigen(kronecker_sum, symmetric=TRUE, only.values=TRUE)$values))
    
    if(max_eigen < 0.99) break  # ????
    if(attempt == 100) stop("????????????????")
  }
  
  list(CC = CC, AA = AA, BB = BB)
}

garch_para = generate_bekk_params_robust(m)

l_11 <- runif(1L,0.5,0.7)
l_22 <- runif(1L,0.5,0.7)
l_off <- runif(1L, 0.1,0.3)

CC = chol(matrix(c(l_11,l_off,l_off,l_22), nrow= 2L,byrow = TRUE))

#CC= garch_para$CC
AA=garch_para$AA
BB= garch_para$BB

n_gap = 50


test_all = matrix(0,0,2)


A_table = matrix(0,1,4*(m+d)*m)
B_table = matrix(0,1,3*m^2)
C_table = matrix(0,1,3*m^2)
D_table = matrix(0,1,m^2)
E_table = matrix(0,1,2)

# A <- matrix(rnorm(m^2, sd = 2), m, m)
# # A[1, 1] <- 1  # Set the first element to 1
# A = matrix(c(1,0.45,-0.6,0.9),m,m)
# A = adjust_spectral_radius(A,0.8)
# A[1, 1] <- 1
# rA <- spectral_radius(A)
# 
# G <- matrix(c(2.1,1.2,0.7,-1.5),d,d)
# spectral_radius(G)
# 
# R <- cbind(A,G)

A <- matrix(c(1.00, -1.75, 1.50, -2), nrow = m, ncol = m, byrow = TRUE)
G <- matrix(c(1.00, -1.5, 0.5,  1), nrow = m, ncol = d, byrow = TRUE)

rA <- spectral_radius(A)
R <- cbind(A,G)

e_b = matrix(0,m+d+1,1)
e_b[2] = 1
e_l = matrix(0,m,1)
e_l[1] = 1

for (i_n in 1:i_N) {
    set.seed(2024)
    
    if(i_n==1){n = 25}
    else if(i_n==2){n=50}
    else if(i_n==3){n=100}
    
    
    # condition_met <- FALSE
    n_heter <- floor(n * heterogeneity_fraction)
    # n_heter <- floor(n/4)
    
    # while (!condition_met) {
    #   # Generate matrix A
      
      
      # Generate matrix B
      #B <- diag(runif(n, 0.4, 0.8))
      
      B <- diag(c(rep(0.5,n-n_heter),rnorm(n_heter,0.5,0.2)))
      # B <- diag(c(rep(0.5,n-1),0.9))
      
      # Calculate spectral radii
      
      # rB <- spectral_radius(B)
      
    #   # Check condition
    #   if (rA * rB < 0.8 && rA * rB >0.5) {
    #     condition_met <- TRUE
    #   }
    # }
    # 
    C = matrix(rnorm(m*n,sd=0.5),m,n)
    
    
    for (i_t in 1:(i_T)){
      if(i_t == 1){
        T = n 
      }else if(i_t == 2){
        T = 2*n
      }else if(i_t == 3){
        T = 3*n
      }

      sum_all = foreach(iter=1:reps, .packages = "MASS",.combine = cbind)%dopar%{
      #### 1.2 generate data #####
        set.seed(iter*1000 + 100)
        
        
        # burn-in
        # burn-in
        
        Y = array(0,dim = c(m,n,T+200))
        
        # true error
        Sigma_true = array(0,dim = c(m,m,n))
        E_all = array(0,dim = c(m,n,T+200))
        H_all <- array(0, dim = c(m, m, n, T+200))
        
        #bekk_params <- lapply(1:n, function(i) generate_bekk_params_robust(m))
        
        for (i in 1:n) {
          #CC <- bekk_params[[i]]$CC
          #AA <- bekk_params[[i]]$AA
          #BB <- bekk_params[[i]]$BB
          
          #params <- generate_bekk_params_safe(m,seed = 100)
          
          
          
          Sigma_true[,,i] = generate_cov_matrix(m)
          E_all[,i,] = t(mvrnorm(T+200, mu = c(0,0), Sigma = Sigma_true[,,i]))
          H_all[,,i,1] = Sigma_true[,,i]
          
          for (t in 2:(T+200)) {
            eps_prev <- E_all[, i, t-1]
            H_prev <- H_all[, , i, t-1]
            H_all[, , i, t] <- t(CC) %*% CC + 
              t(AA) %*% (eps_prev %*% t(eps_prev)) %*% AA + 
              t(BB) %*% H_prev %*% BB
            E_all[, i, t] <- mvrnorm(1, mu = rep(0, m), Sigma = H_all[, , i, t])
          }
        }
        
        
        
        # exo variable
        X = array(rnorm(d * n *(T+200)),dim = c(d,n,T+200))
        
        
        
        ## generate Y
        #Epsilon = array(0,dim = c(m,n,T+200))
        for (t in 2:(T+200)) {
          Et = E_all[,,t]
          for (i in 1:n) {
            Y[,i,t] = B[i,i] * A %*% Y[,i,t-1] + B[i,i] * G %*% X[,i,t] + C[,i] + Et[,i]
          }
          
          
          #Epsilon[,,t] = Et      
        }
        
        
        Y = Y[,,200:(T+200)]
        #Epsilon = Epsilon[,,201:(T+200)]
        X = X[,,200:(T+200)]
        
        W = array(0,dim = c(m+d,n,T))
        W[1:m,,] = Y[,,1:T]
        W[(m+1):(m+d),,] = X[,,2:(T+1)]
        
        
        ######## 2. Estimation #########
        #### 2.1 Step 1 #####
        I_m = diag(1,m,m)
        est_B = c()
        est_C = matrix(0,m,n)
        est_Epsilon_step1 = array(0,dim = c(m,n,T))

        for (i in 1:n) {
          Y_i = Y[,i,]
          W_i = W[,i,]
          Z_i = rbind(matrix(rep(1,T),1,T),W_i)
          Z_i2 = Z_i %*% t(Z_i)
          Z_i2inv = ginv(Z_i2)
          Z_i_form = kronecker(Z_i2inv %*% Z_i,I_m)
          est_beta = Z_i_form %*% vecterization(Y_i[,2:(T+1)])

          est_B[i] = est_beta[m+1]
          est_C[,i] = est_beta[1:m]

          est_epsilon = vecterization(Y_i[,2:(T+1)]) - kronecker(t(Z_i),I_m) %*% est_beta
          est_Epsilon_step1[,i,] = matrization(est_epsilon,m,T)
        }

        #### 2.2 Step 2 ####
        upper = 0
        lower = 0
        for (i in 1:n) {
          Y_i = Y[,i,2:(T+1)] - est_C[,i]
          W_i = W[,i,] * est_B[i]
          upper = upper + W_i %*% t(Y_i)
          lower = lower + W_i %*% t(W_i)
        }

        # Restricted pooled LSE with the identifying restriction R[1,1] = 1.
        # The parameter vector is vec(R'), whose first entry is R[1,1].
        # Write vec(R') = restriction_a + restriction_R %*% theta and estimate
        # only the remaining m*(m+d)-1 free parameters.
        npar_R = m * (m+d)
        restriction_a = matrix(c(1, rep(0, npar_R - 1)), npar_R, 1)
        restriction_R = rbind(matrix(0, 1, npar_R - 1), diag(npar_R - 1))

        H_full_step2 = kronecker(I_m, lower / n / T)
        rhs_full_step2 = vecterization(upper) / n / T
        H_free_step2 = t(restriction_R) %*% H_full_step2 %*% restriction_R

        est_theta_R = ginv(H_free_step2) %*%
          t(restriction_R) %*%
          (rhs_full_step2 - H_full_step2 %*% restriction_a)
        est_R_vec = restriction_a + restriction_R %*% est_theta_R
        est_R = t(matrization(est_R_vec, m+d, m))

        restricted_score_map = restriction_R %*% ginv(H_free_step2) %*% t(restriction_R)

        #### 2.3 Bias correction ####
        bias1 = 0
        bias2 = 0
        bias3 = 0
        bias4 = 0
        bias5 = 0
        bias6 = 0
        bias7 = 0

        K = floor(1.5*T^(1/3))
        HACweight = matrix(0,K+1,1)
        for (k in 0:K) {
          HACweight[k+1] = 1 - k/(K+1)
        }

        for (i in 1:n) {
          W_i = W[,i,]
          Z_i = rbind(matrix(rep(1,T),1,T),W_i)
          omega_i2 = matrix(rowMeans(W_i),m+d,1)
          omega_i = W_i %*% t(W_i) / T
          eta_i = Z_i %*% t(Z_i) / T
          eta_i_inv = ginv(eta_i)

          Z_i_eta = eta_i_inv %*% Z_i
          SHARE_BC1 = Z_i_eta[2,] * est_Epsilon_step1[1,i,]
          SHARE_BC2 = est_Epsilon_step1[,i,] *
            matrix(rep(Z_i_eta[1,],each = m),m,T)

          #HAC
          HAC1 = array(0,dim=c(K+1,m+d,m+d))
          HAC_1 = 0

          HAC2 = array(0,dim=c(K+1,1))
          HAC_2 = 0



          HAC5 = array(0,dim=c(K+1,m+d,m))
          HAC_5 = 0

          HAC6 = array(0,dim=c(K+1,m))
          HAC_6 = 0



          for (k in 0:K) {
            for (t in (k+1):(T-1)) {

              #HAC1
              HAC1[k+1,,] = HAC1[k+1,,] + (W_i[,(t+1)] %*% t(W_i[,(t+1)]) - omega_i)  * SHARE_BC1[t-k]

              HAC_share = (eta_i_inv %*% (eta_i - Z_i[,t+1]%*%t(Z_i[,t+1]) ) %*% eta_i_inv %*% Z_i[,(t-k)])
              #HAC2
              HAC2[k+1,] = HAC2[k+1,] + HAC_share[2] * est_Epsilon_step1[1,i,(t-k)]

              #HAC5
              HAC5[k+1,,] = HAC5[k+1,,] + (W_i[,(t+1)]  - omega_i2) %*% SHARE_BC2[,t-k]

              #HAC6
              HAC6[k+1,] = HAC6[k+1,] + HAC_share[1] * est_Epsilon_step1[,i,(t-k)]
            }

            #HAC1
            HAC_1 = HAC_1 + HAC1[k+1,,] / (T-1-k) * HACweight[k+1]

            #HAC2
            HAC_2 = HAC_2 + HAC2[k+1,1] / (T-1-k) * HACweight[k+1]

            #HAC5
            HAC_5 = HAC_5 + HAC5[k+1,,] / (T-1-k) * HACweight[k+1]

            #HAC6
            HAC_6 = HAC_6 + HAC6[k+1,] / (T-1-k) * HACweight[k+1]


          }

          bias1 = bias1 - est_B[i] * HAC_1 %*%t(est_R)

          bias2 = bias2 - est_B[i] * omega_i %*% t(est_R) * HAC_2

          bias5 = bias5 - est_B[i] * HAC_5

          bias6 = bias6 - est_B[i] * omega_i2 %*% HAC_6


          ## other bias
          bias3i = 0

          bias4i = 0

          bias7i = 0

          for (t in 1:T) {
            bias3i = bias3i + SHARE_BC1[t]^2

            bias4i = bias4i + SHARE_BC1[t] * SHARE_BC2[,t]

            bias7i = bias7i + SHARE_BC1[t] * W_i[,t] %*% t(est_Epsilon_step1[,i,t])
          }


          bias3 = bias3 - omega_i %*% t(est_R) * bias3i / T

          bias4 = bias4 - omega_i2 %*% bias4i / T

          bias7 = bias7 + bias7i / T
        }

        bias_all = (bias1 + bias2 + bias3 + bias4 + bias5 + bias6 + bias7) / n / T
        bias_all = restricted_score_map %*% vecterization(bias_all)
        bias_all = matrization(bias_all,m+d,m)
        est_R_unbias = est_R - t(bias_all)
        est_R_unbias[1,1] = 1

        #### 3. Test ####
        bar_B = mean(est_B)
        test_var = 0
        sigma_b_out2 = matrix(0,n,1)

        for (i in 1:n) {
          Y_i = Y[,i,2:(T+1)]
          W_i = W[,i,]
          Z_i = rbind(matrix(rep(1,T),1,T),W_i)

          est_epsilon = Y_i - est_C[,i] - bar_B * (est_R_unbias %*% W_i)

          eta_i = Z_i %*% t(Z_i) / T
          eta_i_inv = ginv(eta_i)
          Z_i_eta = eta_i_inv %*% Z_i
          Z_i_eta_epsilon = Z_i_eta[2,] * est_epsilon[1,]

          sigma_b = mean(Z_i_eta_epsilon^2)
          sigma_b_out2[i] = sigma_b
          test_var = test_var + 2*sigma_b^2
        }

        if (any(!is.finite(sigma_b_out2) | sigma_b_out2 <= 0)) {
          return(matrix(NA_real_,2,1))
        }

        pooling =  sum(T *(est_B-bar_B)^2-sigma_b_out2) / sqrt(test_var) 
        
        pooling_enhance = pooling
        abs_ = abs(est_B-bar_B) / sqrt(sigma_b_out2)
        abs_index = which(abs_ > 1.7* sqrt(log(n)/T))
        if(length(abs_index)>0){
         
            pooling_enhance = pooling_enhance + sum( abs_[abs_index]) 
          
        }
        
        return(matrix(c(pooling,pooling_enhance),2,1))
      
      }
      
      valid_reps = colSums(is.finite(sum_all)) == 2
      sum_all = sum_all[,valid_reps,drop = FALSE]
      reps_new = ncol(sum_all)
      if (reps_new == 0) {
        stop(sprintf("No finite pooling statistics for N = %d, T = %d.",n,T))
      }
      if (reps_new < reps) {
        warning(sprintf("N = %d, T = %d: omitted %d invalid replications.",n,T,reps-reps_new))
      }
      
      test_current = matrix(0,1,2)

      for (z in 1:reps_new) {
        if(sum_all[1,z] >qnorm(0.95)){
          test_current[,1] = test_current[,1] + 1
        }
        if(sum_all[2,z] >qnorm(0.95)){
          test_current[,2] = test_current[,2] + 1
        }
      }
      
      test_current = test_current / reps_new
      
      test_all = rbind(test_all, test_current)
      
      

      cat("i_n:",n, "i_t:",T,"\n")
    }
}

print(test_all)
write.csv(test_all*100, file = file.path(output_dir, if (simulation_design == "B3") "power_pooling_garch_bbarDbc_1.csv" else "power_pooling_garch_bbarDbc.csv"))
