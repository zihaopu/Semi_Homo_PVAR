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
  matching_dirs <- candidate_dirs[file.exists(file.path(candidate_dirs, "Independe_DPHM_restricted_C1_2.R"))]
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

library(MASS)
library(foreach)
if (!foreach::getDoParRegistered()) foreach::registerDoSEQ()
library(doRNG)
#set.seed(2030)

##### 1. Generate data #####
### 1.1 true parameter####


# spectral radius
spectral_radius = function(mat){
  eigenvalues <- eigen(mat)$values
  return( max(abs(eigenvalues)))
}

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

generate_random_covariance_matrix <- function(m_) {
  # Generate a random matrix
  AA <- matrix(rnorm(m_ * m_), nrow = m_)

  # Create a covariance matrix by multiplying A with its transpose
  cov_matrix <- t(AA) %*% AA

  # To make it a proper covariance matrix, we can normalize it
  cov_matrix <- cov_matrix / max(abs(cov_matrix))  # Normalize for stability

  # # Ensure diagonal elements are at least min_diag_value
  # diag(cov_matrix) <- pmax(diag(cov_matrix), min_diag_value)

  return(cov_matrix)
}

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



i_N = if (simulation_mini) 2L else 3L
i_T = if (simulation_mini) 2L else 3L
i_N_gap = 50


reps = simulation_reps

m = 2

d = 2

A_table = matrix(0,1,4*(m+d)*m)
B_table = matrix(0,1,3*m^2)
C_table = matrix(0,1,3*m^2)
D_table = matrix(0,1,m^2)
E_table = matrix(0,1,2)

BC_table = matrix(0,1,2)

# Three rows per design point for b_1 and both components of C_1.
BC1_table = vector("list", i_N * i_T)

d12_grid = data.frame(N = c(50L, 50L, 100L, 100L),
                      T = c(50L, 100L, 100L, 200L))
if (simulation_mini) {
  d12_grid = data.frame(N = c(25L, 25L, 50L, 50L),
                        T = c(25L, 50L, 50L, 100L))
}
d12_draws = vector("list", nrow(d12_grid))

# A <- matrix(rnorm(m^2, sd = 2), m, m)
# A[1, 1] <- 1  # Set the first element to 1

# A <- matrix(c(1.0, -1.0,
#               1.5, -0.5), nrow = 2, byrow = TRUE)
# 
# G <- matrix(c(2.0,  0.5,
#               1.0, -1.5), nrow = 2, byrow = TRUE)

# A <- matrix(c(1, 1.75, -0.5, -0.5), nrow = m, ncol = m, byrow = TRUE)
# G <- matrix(c(-0.25, 0.25, 0.25, -0.75), nrow = m, ncol = d, byrow = TRUE)

# A <- matrix(c(1, 1.25, 0.25, 1.5), nrow = 2, byrow = TRUE)
# G <- matrix(c(0.25, 1, 1, -1.25), nrow = 2, byrow = TRUE)

# A <- matrix(c(1, 2.25, -0.5, -1.5), nrow = m, ncol = m, byrow = TRUE)
# G <- matrix(c(0.75, -0.25, 0.25, 1), nrow = m, ncol = d, byrow = TRUE)

# A <- matrix(c(1.00, 2.75, -1.50, -2.00), nrow = m, ncol = m, byrow = TRUE)
# G <- matrix(c(0.25, 0.75,  0.50, -0.75), nrow = m, ncol = d, byrow = TRUE)

# ## bi U(0.4,0.6)
A <- matrix(c(1.00, -1.75, 1.50, -2.00), nrow = m, ncol = m, byrow = TRUE)
G <- matrix(c(1.00, -1.50, 0.50,  1.00), nrow = m, ncol = d, byrow = TRUE)

# ## bi U(0.3,0.6)
# A <- matrix(c(1, -1.5, 1.5, -1.25), nrow = m, ncol = m, byrow = TRUE)
# G <- matrix(c(1, -1, 0.5, 1.5), nrow = m, ncol = d, byrow = TRUE)

# A <- matrix(c(1.00, -0.5, 0.5, 0.25), nrow = m, ncol = m, byrow = TRUE)
# G <- matrix(c(2, 1, 1,  -1.5), nrow = m, ncol = d, byrow = TRUE)

rA <- spectral_radius(A)
R <- cbind(A, G)


for (i_n in 1:i_N) {
    
    if(i_n==1){n = 25}
    else if(i_n==2){n=50}
    else if(i_n==3){n=100}
  
    set.seed(2024)
    # n = i_n * i_N_gap
    
    
    #condition_met <- FALSE
    
    # while (!condition_met) {
    #   # Generate matrix A
      
      
      # Generate matrix B
    B <- diag(runif(n, 0.3, 0.7))
      
      # Calculate spectral radii
      
    #   rB <- spectral_radius(B)
    #   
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
        
      
      # T = i_t * 50
      #T=200

      sum_all = foreach(iter=1:reps, .packages = "MASS",.combine = cbind)%dopar%{
        #### 1.2 generate data #####
        set.seed(iter*100 + 120100L)
        
        # burn-in
        
        Y = array(0,dim = c(m,n,T+200))
        
        # true error
        Sigma_true = array(0,dim = c(m,m,n))
        E_all = array(0,dim = c(m,n,T+200))
        for (i in 1:n) {
          #Sigma_true[,,i] = matrix(c(1,0,0,1),2,2)
          #Sigma_true[,,i] = generate_random_covariance_matrix(m)
          Sigma_true[,,i] = generate_cov_matrix(m)
          E_all[,i,] = t(mvrnorm(T+200, mu = c(0,0), Sigma = Sigma_true[,,i]))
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
        
        
        E_all = E_all[,,201:(T+200)]
        
        ######## 2. Estimation #########
        #### 2.1 Step 1 #####
        
        
        
        I_m = diag(1,m,m)
        I_md = diag(1,m+d,m+d)
        
        I_m2 = diag(1,m^2,m^2)
        I_md2 = diag(1,(m+d)^2,(m+d)^2)
        
        # for estimation
        est_B = c()
        est_C = matrix(0,m,n)
        #est_A_Step1 = 0
        est_D = matrix(0,n,m^2 + d^2-1)
        
        est_R_Step1 = 0
        
        # for asymptotics
        
        
        
        
        bhat_b = matrix(0,n,1)
        Chat_C = matrix(0,n,m)
        
        est_Epsilon = array(0,dim = c(m,n,T))
        

        kron_A_I = kronecker(A,I_m)
        
        for (i in 1:n) {
          
          Y_i = Y[,i,]
          W_i = W[,i,]
          Z_i = rbind(matrix(rep(1,T),1,T),W_i)
          #Z_i = Z_i[,1:T] # 0 ~ T-1
          Z_i2 = Z_i %*% t(Z_i)
          Z_i2inv = ginv(Z_i %*% t(Z_i))
          Z_i_form = kronecker(Z_i2inv %*% Z_i, I_m)
          est_beta = Z_i_form %*% vecterization(Y_i[,2:(T+1)])
          est_B[i] = est_beta[m+1]
          est_C[,i] = est_beta[1:m]
          est_D[i,] = est_beta[(m+2):(m*(m+1+d))]
          
          #est_A_Step1 = est_A_Step1 + matrization(est_beta[(m+1):(m*(m+1))] / est_B[i],m,m)
          
          est_R_Step1 = est_R_Step1 + matrization(est_beta[(m+1):(m*(m+1+d))] / est_B[i],m, m+d )
 
          #if(i ==1){AAA = est_A_Step1}
          
          
          # est_Sigma_epsilon_i
          est_epsilon = vecterization(Y_i[,2:(T+1)]) - kronecker(t(Z_i), I_m) %*% est_beta
          
          est_epsilon = matrization(est_epsilon,m,T)
          est_Epsilon[,i,] = est_epsilon
          
          
          

        }
        
        
        
        #est_A_Step1 = est_A_Step1 / n
        
        est_R_Step1 = est_R_Step1 / n
        
        ### B, C
        
        res_B = (norm(B - diag(est_B), type = "F"))^2 / n
        
        res_C = (norm(C - est_C, type= "F"))^2 / n
      
        est_B_out = est_B - diag(B)
        
        est_C_out = vecterization(est_C - C)
        
        
        #### 2.2 Step 2 ####
        Y_step2 = array(0,dim = c(m,n,T))
        X_step2 = array(0,dim = c((m+d),n,T))
        
        
        for (i in 1:n) {
          Y_i = Y[,i,]
          Y_step2[,i,] = Y_i[,2:(T+1)] - est_C[,i]
          
          W_i = W[,i,]
          X_step2[,i,] = W_i * est_B[i]
        }
        
        
        
        ### 2.2.1 est_A #####
        upper = 0
        lower = 0
        for(i in 1:n){
          for (t in 1:T) {
            upper = upper + X_step2[,i,t] %*% t(Y_step2[,i,t])
            lower = lower + X_step2[,i,t] %*% t(X_step2[,i,t])
          }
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

        # Maps the unrestricted score into vec(R') under R[1,1] = 1.
        # This map is used below for both the first-order bias and variance.
        restricted_score_map = restriction_R %*% ginv(H_free_step2) %*% t(restriction_R)
        
        
        #####2.2.1.1 est Epsilon####
        
        # for (i in 1:n) {
        # 
        #   Y_i = Y[,i,]
        #   W_i = W[,i,]
        #   Z_i = rbind(matrix(rep(1,T),1,T),W_i)
        # 
        #   # step 2
        #   est_beta = rbind(matrix(est_C[,i],m,1), est_R * est_B[i])
        #   
        #   est_epsilon = vecterization(Y_i[,2:(T+1)]) - kronecker(t(Z_i), I_m) %*% est_beta
        #   
        #   est_epsilon = matrization(est_epsilon,m,T)
        #   est_Epsilon[,i,] = est_epsilon
        # 
        # }
        
        
        #### 2.2.2 bias & dist of A ######
        # omega 
        omega_1 = matrix(0,n,(m+d)^2)
        omega_2 = matrix(0,n,m+d)
        
        
        dist_b = 0
        dist_C = 0
        
        var1 = 0
        var2 = 0
        var3 = 0
        cov12 = 0
        cov13 = 0
        cov23 = 0
        
        dist_b_ave = 0
        dist_c_ave = 0
        dist_3_ave = 0
        
        true_dist_b = 0
        true_dist_c = 0
        true_dist_3 = 0
        
        varR_step1_ave = matrix(0, m * (m + d), 1)
        
        
        bias1=0
        bias2=0
        bias3=0
        bias4=0
        bias5=0
        bias6=0
        bias7=0
 
        
        
        for (i in 1:n) {
          # # est omega
          # omega_i2 = ginv(I_m -est_B[i] * est_A) %*% est_C[,i]
          # omega_2[i,] = omega_i2
          # 
          # omega_i_vec =  ginv(I_m2 - est_B[i]^2 * kronecker(est_A,est_A)) %*%  (vecterization(Sigma_epsilon[i,,]) + vecterization(est_C[,i]%*%t(est_C[,i]))+ est_B[i] * kronecker(est_C[,i],est_A) %*%  omega_2[i,] + est_B[i]* kronecker(est_A,est_C[,i])%*%omega_2[i,])
          # omega_1[i,] = omega_i_vec
          # 
          # omega_i = matrization(omega_i_vec,m,m)
          
          # #true
          # #true omega
          # omega_i2 = ginv(I_m -B[i,i] * A) %*% C[,i]
          # 
          # omega_i_vec = ginv(I_m2 - B[i,i]^2 * kronecker(A,A)) %*% (vecterization(Sigma_true[,,i]) + vecterization(C[,i]%*%t(C[,i])) + B[i,i] * kronecker(C[,i],A) %*% omega_i2 + B[i,i]* kronecker(A,C[,i])%*%omega_i2)
          # omega_i = matrization(omega_i_vec,m,m)
          
          
          # #sample
          omega_i2 = 0
          omega_i = matrix(0,m+d,m+d)
          for (t in 1:T) {
            omega_i2 = omega_i2 + W[,i,t]
            # omega_i[1:m,1:m] = omega_i[1:m,1:m] + W[1:m,i,t] %*% t(W[1:m,i,t])
            # omega_i[(m+1):(m+d),(m+1):(m+d)] =omega_i[(m+1):(m+d),(m+1):(m+d)]+ W[(m+1):(m+d),i,t] %*% t(W[(m+1):(m+d),i,t])
            omega_i = omega_i + W[,i,t] %*% t(W[,i,t])
          }

          omega_i2 = matrix(omega_i2 / T , m+d, 1)
          omega_i = omega_i / T
          omega_i_vec = vecterization(omega_i)

          
          # est eta
          eta_i_1 = cbind(1,t(omega_i2))
          eta_i_2 = cbind(omega_i2,omega_i)
          eta_i = rbind(eta_i_1,eta_i_2)
          eta_i_inv = ginv(eta_i) 
          
          
          
          Y_i = Y[,i,]
          W_i = W[,i,]
          Z_i = rbind(matrix(rep(1,T),1,T),W_i)
          #Z_i = Z_i[,1:T] # 0 ~ T-1
          Z_i2 = Z_i %*% t(Z_i)
          Z_i2inv = ginv(Z_i %*% t(Z_i))
          Z_i_form = kronecker(Z_i2inv %*% Z_i, I_m)
          
          # # b, C terms
          # dist_b_pre = -E_all[,i,]%*% t(eta_i_inv%*% Z_i / sqrt(T))
          # dist_b_i =  vecterization(B[i,i] * dist_b_pre[1,2] * omega_i %*% t(A))
          # 
          # dist_C_i =  vecterization(B[i,i] * omega_i2 %*% t(dist_b_pre[1:m,1]))
          # 
          # dist3 = 0
          # 
          # for (t in 1:T) {
          # 
          #   dist3 = dist3 +  Y[,i,t] %*% t(E_all[,i,t])
          # 
          # }
          # dist3 = vecterization(B[i,i] * dist3) / sqrt(T)
          
          # dist variance
          
          
         
          
          # #cov
          # cov12 = cov12 +  dist_b_i %*% t(dist_C_i)
          # 
          # cov13 = cov13 +  dist_b_i %*% t(dist3 )
          # 
          # cov23 = cov23 + dist_C_i %*% t(dist3 )
          # 
          # dist_b_ave = dist_b_ave + dist_b_i
          # dist_c_ave = dist_c_ave + dist_C_i
          # dist_3_ave = dist3 + dist_3_ave
          # 
          
          
          ###### 2.2.2.a bias#####
          eta_i_inv_I = kronecker(eta_i_inv, I_m)
          
          Z_i_I = kronecker(Z_i,I_m)
          
          K =floor(3*(T)^(1/5)) # bandwidth
          
          HACweight = matrix(0,K+1,1)
            
          for(k in 0:K){
            HACweight[k+1] = 1 - k / (K+1) 
          }
          
          # First-step OLS influence scores for the country slope ratios.
          beta_score = matrix(0, nrow(eta_i_inv_I), T)
          for (t in seq_len(T)) {
            share_bc = Z_i_I[, ((t - 1L) * m + 1L):(t * m)] %*% est_Epsilon[, i, t]
            beta_score[, t] = eta_i_inv_I %*% share_bc
          }

          # Delta-method score for the country slope ratios, with d_11 fixed.
          slope_score = beta_score[(m + 2L):nrow(beta_score), , drop = FALSE]
          ratio_score = (slope_score -
            tcrossprod(est_D[i, ] / est_B[i], beta_score[m + 1L, ])) / est_B[i]
          varR_step1_ave = varR_step1_ave + c(0, rowMeans(ratio_score^2))

          # Use the uncorrected D residuals for the D ASD.
          residual_D = sweep(
            Y_i[, 2:(T + 1L)] - est_B[i] * (est_R %*% W_i),
            1L, est_C[, i], "-"
          )
          Z_i_eta = eta_i_inv %*% Z_i
          # Use first-step OLS residuals for all bias terms.
          residual_bias = est_Epsilon[, i, ]
          bias_b_score = Z_i_eta[2L, ] * residual_bias[1L, ]
          bias_C_score = sweep(residual_bias, 2L, Z_i_eta[1L, ], "*")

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
              HAC1[k+1,,] = HAC1[k+1,,] + (W_i[,(t+1)] %*% t(W_i[,(t+1)]) - omega_i)  * bias_b_score[t-k]
              
              HAC_share = (eta_i_inv %*% (eta_i - Z_i[,t+1]%*%t(Z_i[,t+1]) ) %*% eta_i_inv %*% Z_i[,(t-k)])
              #HAC2
              HAC2[k+1,] = HAC2[k+1,] + HAC_share[2] * residual_bias[1L,t-k]
              
              #HAC5
              HAC5[k+1,,] = HAC5[k+1,,] + (W_i[,(t+1)]  - omega_i2) %*% bias_C_score[,t-k]
              
              #HAC6
              HAC6[k+1,] = HAC6[k+1,] + HAC_share[1] * residual_bias[,t-k]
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
            bias3i = bias3i + bias_b_score[t]^2
            
            bias4i = bias4i + bias_b_score[t] * bias_C_score[,t]
            
            bias7i = bias7i + bias_b_score[t] * W_i[,t] %*% t(residual_bias[,t])
          }
          
        
          bias3 = bias3 - omega_i %*% t(est_R) * bias3i / T 
          
          bias4 = bias4 - omega_i2 %*% bias4i / T
          
          bias7 = bias7 + bias7i / T
        
          
          
          ###### 2.2.2.b variance#########
          
          # covariance empirical
          
         
          
          
          
          dist_b_pre = omega_i %*% t(est_R) * est_B[i]
          dist_c_pre = omega_i2 * est_B[i]

          for (t in seq_len(T)) {
            u_t = residual_D[, t]
            dist_b_it = vecterization(-Z_i_eta[2L, t] * u_t[1L] * dist_b_pre)
            dist_c_it = vecterization(-dist_c_pre %*% t(Z_i_eta[1L, t] * u_t))
            dist3 = vecterization(W_i[, t] %*% t(u_t)) * est_B[i]

            cov12 = cov12 + dist_b_it %*% t(dist_c_it)
            cov13 = cov13 + dist_b_it %*% t(dist3)
            cov23 = cov23 + dist_c_it %*% t(dist3)
            
            #true_dist_3 = true_dist_3 +  Y[,i,t] %*% t(E_all[,i,t]) *  B[i,i]
            
            dist_b_ave = dist_b_ave + dist_b_it
            dist_c_ave = dist_c_ave + dist_c_it
            dist_3_ave = dist_3_ave + dist3
            
            var1 = var1 + dist_b_it %*% t(dist_b_it)
            var2 = var2 + dist_c_it %*% t(dist_c_it)
            var3 = var3 + dist3 %*% t(dist3)

          }
          #dist3 = vecterization(B[i] * dist3) / sqrt(T)
          
        }
        
     
        bias1 = bias1 / n / T
        bias2 = bias2 / n / T
        bias3 = bias3 / n / T
        bias4 = bias4 / n / T
        bias5 = bias5 / n / T
        bias6 = bias6 / n / T
        bias7 = bias7 / n / T
        
        

        
        var1 = var1 / n/ T 
        var2 = var2 / n/ T 
        var3 = var3 / n/ T 
        # 
        cov12_ave = (dist_b_ave / n/T) %*% t(dist_c_ave / n/ T)
        cov13_ave = (dist_b_ave / n/T) %*% t(dist_3_ave / n/ T)
        cov23_ave = (dist_c_ave / n/T) %*% t(dist_3_ave / n/ T)

        cov12 = cov12 / T / n
        cov13 = cov13 / T / n
        cov23 = cov23 / T / n

       
        
        var_est = (var1+var2+var3) + (cov12+cov13+cov23) + t(cov12+cov13+cov23)
        #+ ((cov12-cov13-cov23) + t(cov12-cov13-cov23)) / T ) / n
        
      
        
        varR_step1_ave = matrix( varR_step1_ave / n^2, m , m+d )
        
        varR_step1_ave = t(varR_step1_ave)
        
        varR_step1_ave = vecterization(varR_step1_ave)
        
        # varA_step1_ave_21 = varA_step1_ave[2]
        # 
        # varA_step1_ave_12 = varA_step1_ave[3]
        # 
        # varA_step1_ave[2] = varA_step1_ave_12
        # varA_step1_ave[3] = varA_step1_ave_21
        
        
        varR_step1_out = sqrt((varR_step1_ave/T))
        
        ##### common part of A_hat - A #####
        commonpart = 0
        for (i in 1:n) {
          W_i = W[,i,]
          for (t in 1:T) {
            commonpart = commonpart + est_B[i]^2 * W_i[,t] %*% t(W_i[,t])
          }
        }
        
        commonpart = ginv(commonpart / n / T)
        
        bias_all = bias1 + bias2 +bias3+bias4+bias5+bias6+bias7
        bias_all = restricted_score_map %*% vecterization(bias_all)
        bias_all = matrization(bias_all, m+d, m)
        
        commonpart = kronecker(I_m,commonpart)
        
        
        var_all = restricted_score_map %*% var_est %*% t(restricted_score_map)
        
        R_Rhat = vecterization(t(est_R - R)*sqrt(n*T))
        
        # true_dist_b = commonpart %*% true_dist_b
        # 
        # true_dist_c = commonpart %*% true_dist_c
        # 
        # true_dist_3 = commonpart %*% true_dist_3
        
        var1 = restricted_score_map %*% var1 %*% t(restricted_score_map)
        
        var2 = restricted_score_map %*% var2 %*% t(restricted_score_map)
        
        var3 = restricted_score_map %*% var3 %*% t(restricted_score_map)
        
        cov12 = restricted_score_map %*% cov12 %*% t(restricted_score_map)
        
        cov13 = restricted_score_map %*% cov13 %*% t(restricted_score_map)
        
        cov23 = restricted_score_map %*% cov23 %*% t(restricted_score_map)
          
        cov12_out = diag(cov12) / n/T
        cov13_out = diag(cov13) / n/T
        cov23_out = diag(cov23) / n/T
        
        # true_dist = true_dist_b + true_dist_c + true_dist_3
        
      
        
        ##### 3 debias ######
        
        bias_all_ = vecterization((bias_all)) * sqrt(n*T)
        
        est_R_unbias =  est_R - t(bias_all)
        
        est_R_unbias[1,1] = 1
        
        ##### 3 jackknife for 2 #######
       
        est_R_Step1_unbias = est_R_Step1 
        
        unbias_Step1_R_Rhat = vecterization(t(est_R_Step1_unbias - R))
        
       
        
        unbias_R_Rhat = vecterization(t(est_R_unbias - R)*sqrt(n*T))
        
        
        ####### 4 variance unbias #########
        
        # Fitted residuals for the bias-corrected D covariance.
        est_Epsilon_step2_unbias = array(0, dim = c(m, n, T))
        for (i in seq_len(n)) {
          est_Epsilon_step2_unbias[, i, ] = sweep(
            Y[, i, 2:(T + 1L)] - est_B[i] * (est_R_unbias %*% W[, i, ]),
            1L, est_C[, i], "-"
          )
        }

        ####### 4.2 variance ###########
        # omega 
        omega_1 = matrix(0,n,(m+d)^2)
        omega_2 = matrix(0,n,m+d)
        
        
        dist_b = 0
        dist_C = 0
        
        var1 = 0
        var2 = 0
        var3 = 0
        cov12 = 0
        cov13 = 0
        cov23 = 0
        
    
        
        
        for (i in 1:n) {
          
          # #sample
          omega_i2 = 0
          omega_i = matrix(0,m+d,m+d)
          for (t in 1:T) {
            omega_i2 = omega_i2 + W[,i,t]
            # omega_i[1:m,1:m] = omega_i[1:m,1:m] + W[1:m,i,t] %*% t(W[1:m,i,t])
            # omega_i[(m+1):(m+d),(m+1):(m+d)] =omega_i[(m+1):(m+d),(m+1):(m+d)]+ W[(m+1):(m+d),i,t] %*% t(W[(m+1):(m+d),i,t])
            omega_i = omega_i + W[,i,t] %*% t(W[,i,t])
          }
          
          omega_i2 = matrix(omega_i2 / T , m+d, 1)
          omega_i = omega_i / T
          omega_i_vec = vecterization(omega_i)
          
          
          # est eta
          eta_i_1 = cbind(1,t(omega_i2))
          eta_i_2 = cbind(omega_i2,omega_i)
          eta_i = rbind(eta_i_1,eta_i_2)
          eta_i_inv = ginv(eta_i) 
          
          
          
          ### step 2
          
          Y_i = Y[,i,]
          W_i = W[,i,]
          Z_i = rbind(matrix(rep(1,T),1,T),W_i)
          #Z_i = Z_i[,1:T] # 0 ~ T-1
          Z_i2 = Z_i %*% t(Z_i)
          Z_i2inv = ginv(Z_i %*% t(Z_i))
          Z_i_form = kronecker(Z_i2inv %*% Z_i, I_m)
  
          
     
       
       
          
          # covariance empirical
          
          eta_i_inv_I = kronecker(eta_i_inv, I_m)
          
          Z_i_I = kronecker(Z_i,I_m)
          
          dist_b_pre = omega_i %*% t(est_R_unbias) * est_B[i]
          dist_c_pre = omega_i2 * est_B[i]

          # ASD for b_1 and both components of C_1 uses the bias-corrected D residuals.
          if (i == 1L) {
            Z_i_eta = eta_i_inv %*% Z_i
            u_bc = est_Epsilon_step2_unbias[, i, ]
            bc_score = rbind(
              Z_i_eta[2L, ] * u_bc[1L, ],
              Z_i_eta[1L, ] * u_bc[1L, ],
              Z_i_eta[1L, ] * u_bc[2L, ]
            )
            first_unit_asd = sqrt(rowMeans(bc_score^2) / T)
          }
          
          
          
          
          for (t in 1:T) {
            share_bc = -Z_i_I[,((t-1)*m+1):(t*m)] %*% est_Epsilon_step2_unbias[,i,t]
            
            
            # dist b it
            dist_b_it =  (eta_i_inv_I[m+1,] %*% share_bc )[1] *  dist_b_pre
            dist_b_it = vecterization(dist_b_it)
            
            
            #
            dist_c_it =  dist_c_pre %*% t(eta_i_inv_I[1:m,] %*% share_bc)
            dist_c_it = vecterization(dist_c_it)
            
            #
            #
            dist3 = W[,i,t] %*% t(est_Epsilon_step2_unbias[,i,t]) # (t, t+1)
            dist3 = vecterization(dist3) * est_B[i]
            
            
            
            cov12 = cov12 + dist_b_it %*% t(dist_c_it)
            cov13 = cov13 + dist_b_it %*% t(dist3)
            cov23 = cov23 + dist_c_it %*% t(dist3)
  
            
            var1 = var1 + dist_b_it %*% t(dist_b_it)
            var2 = var2 + dist_c_it %*% t(dist_c_it)
            var3 = var3 + dist3 %*% t(dist3)
            
          }
          #dist3 = vecterization(B[i] * dist3) / sqrt(T)
          
        }
        
        # The original script uses the same averaged first-step ratio estimator twice.
        varR_step1_unbias_out = varR_step1_out

        # step 2
        var1 = var1 / n /T
        var2 = var2 / n /T
        var3 = var3 / n /T
       
        
        cov12 = cov12 / T / n
        cov13 = cov13 / T / n
        cov23 = cov23 / T / n
        
        
        var_est_unbias = (var1+var2+var3) + (cov12+cov13+cov23) + t(cov12+cov13+cov23)
        #+ ((cov12-cov13-cov23) + t(cov12-cov13-cov23)) / T ) / n
        
        
        var_all_unbias = restricted_score_map %*% var_est_unbias %*% t(restricted_score_map)
        

        
        ##### 5 for output#####
        R_Rhat_step1 = vecterization(t(est_R_Step1 - R))
        
        R_Rhat = R_Rhat / sqrt((n*T))
        unbias_R_Rhat = unbias_R_Rhat / sqrt(n*T)
        
        varR_step2 = sqrt(pmax(diag(var_all), 0)) / sqrt(n*T)
        
        varR_step2_unbias = sqrt(pmax(diag(var_all_unbias), 0)) / sqrt(n*T)
        
        
        #AAA_AAAhat  = vecterization(t(AAA - A))
        #varAAA = sqrt(varAAA)/T
        

        
        
        # return(matrix(c( A_Ahat_step1,unbias_Step1_A_Ahat ,varA_step1_out, A_Ahat , unbias_A_Ahat , varA_step2, AAA_AAAhat, varAAA, varA_step2_unbias, res_B, res_C, est_B_out,est_C_out,sigma_b_out,sigma_c_out),36+2+n*(m+1)+2,1))
        
        return(rbind(
          matrix(c(R_Rhat_step1, unbias_Step1_R_Rhat,
                   varR_step1_out, varR_step1_unbias_out,
                   R_Rhat, unbias_R_Rhat, varR_step2, varR_step2_unbias,
                   res_B, res_C), ncol = 1L),
          b1_error = est_B[1L] - B[1L, 1L],
          C1_1_error = est_C[1L, 1L] - C[1L, 1L],
          C1_2_error = est_C[2L, 1L] - C[2L, 1L],
          b1_asd = first_unit_asd[1L],
          C1_1_asd = first_unit_asd[2L],
          C1_2_asd = first_unit_asd[3L]
        ))
        
        #return(matrix(c(dist1,dist2,dist3),12,1))
      }
      
      sum_allmeanvar = array(0,dim = c(8*(m+d)*m+2,3))
      
      # for (ii in 1:(8*(m+d)*m+2)) {
      #   sum_allmeanvar[ii,1] = mean(sum_all[ii,])
      #   sum_allmeanvar[ii,2] =sd(sum_all[ii,])
      #   sum_allmeanvar[ii,3] = sqrt(mean(sum_all[ii,]^2))
      # }
      
      for (ii in 1:(8*(m + d)*m + 2)) {
        x <- sum_all[ii, ]
        
        # ?????? NA
        if (all(is.na(x))) {
          sum_allmeanvar[ii, 1] <- 0
          #sum_allmeanvar[ii, 2] <- 0
          #sum_allmeanvar[ii, 3] <- 0
        } else {
          sum_allmeanvar[ii, 1] <- mean(x, na.rm = TRUE)
          sum_allmeanvar[ii, 2] <- sd(x)
          sum_allmeanvar[ii, 3] <- sqrt(mean(x^2))
        }
      }
      
      sum_allmeanvar = t(sum_allmeanvar)
      
      A_table_current_esd = cbind(sum_allmeanvar[1:2,1:16],sum_allmeanvar[1:2,33:48])
      
      A_table_current_asd = matrix(c(sum_allmeanvar[1,17:32],sum_allmeanvar[1,49:64]),1,32)
      
      A_table_current_mse = matrix(c(sum_allmeanvar[3,1:16],sum_allmeanvar[3,33:48]),1,32)
      
      A_table_current = rbind(A_table_current_esd,A_table_current_asd)
      
      A_table_current = rbind(A_table_current, A_table_current_mse)
      
      A_table = rbind(A_table, A_table_current)
      
      BC_table_current = matrix(c(sum_allmeanvar[1,(8*(m + d)*m + 1)],sum_allmeanvar[1,(8*(m + d)*m + 2)]),1,2)
      
      BC_table = rbind(BC_table, BC_table_current)

      BC1_table[[(i_n - 1L) * i_T + i_t]] = data.frame(
        N = n, T = T, Statistic = c("Mean bias", "ESD", "ASD"),
        b1 = c(mean(sum_all["b1_error", ]), sd(sum_all["b1_error", ]),
               mean(sum_all["b1_asd", ])),
        C1_1 = c(mean(sum_all["C1_1_error", ]), sd(sum_all["C1_1_error", ]),
                 mean(sum_all["C1_1_asd", ])),
        C1_2 = c(mean(sum_all["C1_2_error", ]), sd(sum_all["C1_2_error", ]),
                 mean(sum_all["C1_2_asd", ]))
      )

      panel = which(d12_grid$N == n & d12_grid$T == T)
      if (length(panel)) {
        q = m * (m + d)
        # vec(D') starts at d_11, then d_12. The stored ASDs already include 1/sqrt(NT).
        d12_index = 2L
        d12_errors = sum_all[c(4L * q, 5L * q) + d12_index, , drop = FALSE]
        d12_asds = sum_all[c(6L * q, 7L * q) + d12_index, , drop = FALSE]
        d12_draws[[panel]] = lapply(seq_len(2L), function(j) {
          valid = is.finite(d12_errors[j, ]) &
            is.finite(d12_asds[j, ]) & d12_asds[j, ] > 0
          if (!all(valid)) {
            warning(sprintf("N=%d, T=%d, estimator %d: %d invalid d12 draws omitted.",
                            n, T, j, sum(!valid)), call. = FALSE)
          }
          d12_errors[j, valid] / d12_asds[j, valid]
        })
      }
    
      
      
      # compute asd esd for B,C
      
      # esd_B = (sum(sum_allmeanvar[2,39:(38+n)]) - sum_allmeanvar[1,38+n*(m+1)+1])^2 / n
      # 
      # esd_C = (sum(sum_allmeanvar[2,(39+n):(38+n*(m+1))]) - sum_allmeanvar[1,38+n*(m+1)+2])^2 / n
      # 
      # 
      # 
      # E_table_current_up = sum_allmeanvar[1,37:38]
      # 
      # E_table_current_down = matrix(c(esd_B,esd_C),1,2)
      # 
      # E_table_current = rbind(E_table_current_up,E_table_current_down)
      # 
      # E_table = rbind(E_table, E_table_current)
      
      cat("i_n:",n, "i_t:",T)
    }
    
    
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
BC1_table = do.call(rbind, BC1_table)
write.csv(BC1_table, file.path(output_dir, "BC1_table_independence_restricted_C1_2.csv"),
          row.names = FALSE)

dim(A_table)[1]

A_table_new = A_table[2:dim(A_table)[1],17:32]
p <- c(1,5,2,6,3,7,4,8)

idx <- c(p, p + 8)
A_table_new2 <- A_table_new[, idx, drop = FALSE]
A_table_new2

BC_table

write.csv(A_table_new2,file = file.path(output_dir, "A_table_withxit25_debias_restricted.csv"))

# write.csv(A_table,file = file.path(output_dir, "A_table_0202.csv"))
# write.csv(BC_table,file = file.path(output_dir, "BC_table_restricted.csv"))
# write.csv(D_table,file = file.path(output_dir, "D_table_0202.csv"))
# write.csv(C_table,file = file.path(output_dir, "C_table_0202.csv"))
# write.csv(E_table,file = file.path(output_dir, "E_table_0214.csv"))

# Plot the Monte Carlo densities of the two studentized d_12 errors.
local({
  if (any(lengths(d12_draws) != 2L) ||
      any(vapply(d12_draws, function(draws) any(lengths(draws) < 2L), logical(1)))) {
    stop("All four d12 panels need at least two valid draws per estimator.")
  }
  
  curve_lty <- c("dashed", "dotdash", "solid")
  curve_lwd <- 2.5
  
  kde <- lapply(d12_draws, function(draws) lapply(draws, stats::density))
  xlim <- range(c(-4, 4), unlist(lapply(kde, function(panel) {
    lapply(panel, function(curve) range(curve$x))
  })))
  normal_x <- seq(xlim[1L], xlim[2L], length.out = 512L)
  normal_y <- dnorm(normal_x)
  
  path <- file.path(output_dir, "d12_studentized_independence.pdf")
  grDevices::pdf(path, width = 14, height = 8, useDingbats = FALSE)
  
  tryCatch({
    layout(matrix(seq_len(4L), nrow = 2L, byrow = TRUE))
    par(mar = c(3.0, 3.6, 3.0, 1.0), mgp = c(2.35, 0.7, 0), cex = 1)
    
    for (k in seq_len(nrow(d12_grid))) {
      n_panel <- d12_grid$N[k]
      t_panel <- d12_grid$T[k]
      ratio_label <- if (t_panel == 2L * n_panel) {
        "1/2"
      } else {
        format(n_panel / t_panel, trim = TRUE)
      }
      
      panel_title <- sprintf("N = %d, N/T = %s", n_panel, ratio_label)
      ymax <- max(dnorm(0), kde[[k]][[1L]]$y, kde[[k]][[2L]]$y)
      
      plot(
        NA_real_, NA_real_, type = "n",
        xlim = xlim, ylim = c(0, 1.08 * ymax),
        xlab = "", ylab = "", main = panel_title,
        cex.main = 2, font.main = 1, cex.axis = 1.6, las = 1
      )
      
      abline(v = 0, col = "black", lty = "solid", lwd = 0.8)
      
      lines(normal_x, normal_y, col = "black",
            lty = curve_lty[3L], lwd = curve_lwd)
      for (j in seq_len(2L)) {
        lines(kde[[k]][[j]], col = "black",
              lty = curve_lty[j], lwd = curve_lwd)
      }
    }
  }, finally = grDevices::dev.off())
  
  message("Saved: ", path)
})

