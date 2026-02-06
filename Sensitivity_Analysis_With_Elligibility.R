########################################
## Libraries
########################################
library(ggplot2)
library(plot3D)   # for 3D surfaces

set.seed(123)

########################################
## Core Dynamics with Eligibility Traces
########################################

# Sigmoid activation function
sigmoid <- function(x) 1 / (1 + exp(-x))

# General dynamics step with eligibility traces
general_step_with_eligibility <- function(u, v, W, M, A, K, Ev, Ew,
                                          tau_v = 10, tau_w = 20, tau_z = 0.6,
                                          kappa = 0.1, lambda = 0.05, dt = 0.01,
                                          A_plus = 0.01, A_minus = 0.012,
                                          tau_p = 20, gamma = 0.7,
                                          stdp_type = NULL) {
  L   <- dim(W)[1]
  N_v <- dim(W)[2]
  N_u <- dim(M)[2]
  
  du <- matrix(0, L, N_v)
  dv <- matrix(0, L, N_u)
  Ev_new <- Ev
  Ew_new <- Ew
  
  for (l in 1:L) {
    # Update eligibility traces
    Ev_new[l, ]  <- Ev[l, ]  * exp(-dt / tau_z) + v[l, ]
    Ew_new[l,, ] <- Ew[l,, ] * exp(-dt / tau_v) + W[l,, ]
    
    # dv/dt equation
    Wu <- W[l,, ] %*% u[l, ]
    Mv <- M[l,, ] %*% v[l, ]
    dv[l, ] <- (-v[l, ] + sigmoid(Wu + Mv)) / tau_v
    
    # dW/dt equation
    vl <- v[l, ]
    ul <- u[l, ]
    Wl <- W[l,, ]
    Wv <- Wl %*% vl
    
    if (!is.null(stdp_type)) {
      # STDP rules (kept for completeness, not used in sensitivity map below)
      delta_t <- outer(vl, ul, "-")
      if (stdp_type == "pair") {
        dW <- A_plus * exp(-pmax(delta_t, 0) / tau_p) -
          A_minus * exp(pmin(delta_t, 0) / tau_p)
      } else if (stdp_type == "weight") {
        dW <- A_plus * (1 - Wl) * exp(-pmax(delta_t, 0) / tau_p) -
          A_minus * Wl * exp(pmin(delta_t, 0) / tau_p)
      } else if (stdp_type == "add_mult") {
        dW <- A_plus * (1 - Wl) * exp(-pmax(delta_t, 0) / tau_p) -
          A_minus * Wl * exp(pmin(delta_t, 0) / tau_p)
      } else if (stdp_type == "power") {
        dW <- A_plus * (1 - Wl)^gamma * exp(-pmax(delta_t, 0) / tau_p) -
          A_minus * (Wl)^gamma * exp(pmin(delta_t, 0) / tau_p)
      } else if (stdp_type == "continuous") {
        dW <- A_plus * delta_t / 400 * exp(-abs(delta_t) / tau_p)
      } else {
        dW <- matrix(0, nrow = N_v, ncol = N_v)
      }
      dW <- dW + Ew_new[l,, ] * lambda
    } else {
      # Hebbian/Oja/Allee rules with eligibility modulation via Ew_new
      diff <- if (is.infinite(K)) vl * ul else vl * (ul - Wv / K)
      gain_scalar <- if (A > 0) A / (sum(Wl^2) + 1e-3) else 0
      raw_update  <- matrix(outer(vl, diff),
                            nrow = length(vl),
                            ncol = length(diff))
      dW <- raw_update * (1 - gain_scalar) + kappa * Ew_new[l,, ]
    }
    
    W[l,, ] <- Wl + dt * dW / tau_w
  }
  
  # Note: du and dv swapped as in your original code
  list(du = dv, dv = du, Ev = Ev_new, Ew = Ew_new, W = W)
}

# Retrieval accuracy
retrieval_accuracy <- function(v_retrieved, v_true) {
  mean(sign(v_retrieved) == sign(v_true))
}

########################################
## Single-Model Experiment (Allee)
########################################

run_experiment_allee <- function(noise = 0.3,
                                 L = 5, N_u = 25, N_v = 25,
                                 dt = 0.1, steps = 200, trials = 5,
                                 # temporal parameters we want to vary
                                 kappa = 0.1, lambda = 0.05,
                                 tau_v = 10, tau_w = 20, tau_z = 0.6) {
  
  # Parameters for the Allee rule
  A <- 1
  K <- 5
  
  acc_sum <- 0
  
  for (trial in 1:trials) {
    # True patterns
    u_true <- matrix(sample(c(-1, 1), L * N_u, replace = TRUE), nrow = L)
    v_true <- matrix(sample(c(-1, 1), L * N_v, replace = TRUE), nrow = L)
    
    # Noisy input
    u_noisy <- u_true
    flip_idx <- sample(length(u_noisy), size = floor(noise * length(u_noisy)))
    u_noisy[flip_idx] <- -u_noisy[flip_idx]
    
    # Initialize weights and states
    W <- array(rnorm(L * N_v * N_v, 0, 0.5), dim = c(L, N_v, N_v))
    M <- array(rnorm(L * N_v * N_u, 0, 0.5), dim = c(L, N_v, N_u))
    u <- u_noisy
    v <- v_true
    Ev <- matrix(0, L, N_v)
    Ew <- array(0, dim = c(L, N_v, N_v))
    
    for (t in 1:steps) {
      step <- general_step_with_eligibility(
        u, v, W, M,
        A = A, K = K,
        Ev = Ev, Ew = Ew,
        tau_v = tau_v, tau_w = tau_w, tau_z = tau_z,
        kappa = kappa, lambda = lambda,
        dt = dt,
        stdp_type = NULL
      )
      v  <- v + dt * step$du
      u  <- u + dt * step$dv
      Ev <- step$Ev
      Ew <- step$Ew
      W  <- step$W
    }
    
    acc_sum <- acc_sum + retrieval_accuracy(v, v_true)
  }
  
  acc_sum / trials
}

########################################
## 3D Sensitivity Surface: kappa vs lambda
########################################

kappa_vals  <- seq(0, 0.2, length.out = 15)   # range for kappa
lambda_vals <- seq(0, 0.1, length.out = 15)   # range for lambda

grid_kl <- expand.grid(kappa = kappa_vals,
                       lambda = lambda_vals)

# Compute accuracy for each (kappa, lambda) pair (fix tau_v, tau_w, tau_z)
grid_kl$Accuracy <- mapply(function(k, l) {
  run_experiment_allee(
    noise  = 0.3,
    kappa  = k,
    lambda = l,
    tau_v  = 10,   # fixed tau1
    tau_w  = 20,   # fixed tau2
    tau_z  = 0.6
  )
}, grid_kl$kappa, grid_kl$lambda)

# Reshape to matrix for surface plotting
z_mat_kl <- matrix(grid_kl$Accuracy,
                   nrow = length(kappa_vals),
                   ncol = length(lambda_vals),
                   byrow = FALSE)

# 3D surface: Accuracy(kappa, lambda)
# persp3D(x = kappa_vals,
#         y = lambda_vals,
#         z = z_mat_kl,
#         xlab = "κ (kappa)",
#         ylab = "λ (lambda)",
#         zlab = "Retrieval Accuracy",
#         theta = 40, phi = 20,
#         col = "lightblue",
#         border = "grey20",
#         main = "Sensitivity of Allee Retrieval to κ and λ")
# persp3D(
#   x = kappa_vals,
#   y = lambda_vals,
#   z = z_mat_kl,
#   xlab = "κ (kappa)", ylab = "λ (lambda)", zlab = "Retrieval Accuracy",
#   theta = 40, phi = 20,
#   col = "lightblue",
#   border = "grey20",
#   ticktype = "detailed",
#   xtick = kappa_vals,              # show all κ values
#   ytick = lambda_vals,             # show all λ values
#   main = "Sensitivity of Allee Retrieval to κ and λ"
# )

x_ticks <- kappa_vals[seq(1, length(kappa_vals), by = 3)]
y_ticks <- lambda_vals[seq(1, length(lambda_vals), by = 3)]

persp3D(
  x = kappa_vals,
  y = lambda_vals,
  z = z_mat_kl,
  xlab = "kappa", ylab = "lambda", zlab = "Retrieval Accuracy",
  theta = 40, phi = 20,
  col.palette = rainbow(100), shade = 0.15,
  border = "grey20",
  ticktype = "detailed",
  facets = TRUE,
  xtick = x_ticks,
  ytick = y_ticks,
  cex.axis = 0.8,          # shrink axis labels
  bty = "b2"
  #main = "Sensitivity of Allee Retrieval to κ and λ"
)

########################################
## 3D Sensitivity Surface: tau_v vs tau_w (τ1, τ2)
########################################

tau_v_vals <- seq(5, 25, length.out = 15)   # temporal scale τ1
tau_w_vals <- seq(5, 40, length.out = 15)   # temporal scale τ2

grid_tautau <- expand.grid(tau_v = tau_v_vals,
                           tau_w = tau_w_vals)

grid_tautau$Accuracy <- mapply(function(tv, tw) {
  run_experiment_allee(
    noise  = 0.3,
    kappa  = 0.1,     # fix κ
    lambda = 0.05,    # fix λ
    tau_v  = tv,
    tau_w  = tw,
    tau_z  = 0.6
  )
}, grid_tautau$tau_v, grid_tautau$tau_w)

z_mat_tt <- matrix(grid_tautau$Accuracy,
                   nrow = length(tau_v_vals),
                   ncol = length(tau_w_vals),
                   byrow = FALSE)

# 3D surface: Accuracy(tau_v, tau_w)
# persp3D(x = tau_v_vals,
#         y = tau_w_vals,
#         z = z_mat_tt,
#         xlab = expression(tau[1]),
#         ylab = expression(tau[2]),
#         zlab = "Retrieval Accuracy",
#         theta = 40, phi = 20,
#         col = "lightgreen",
#         border = "grey20",
#         main = "Sensitivity of Allee Retrieval to τ1 and τ2")
# persp3D(
#   x = tau_v_vals,
#   y = tau_w_vals,
#   z = z_mat_tt,
#   xlab = expression(tau[1]), ylab = expression(tau[2]), zlab = "Retrieval Accuracy",
#   theta = 40, phi = 20,
#   col = "lightgreen",
#   border = "grey20",
#   ticktype = "detailed",
#   xtick = tau_v_vals,            # show all τ₁ grid values
#   ytick = tau_w_vals,            # show all τ₂ grid values
#   main = "Sensitivity of Allee Retrieval to τ1 and τ2"
# )
x_ticks <- tau_v_vals[seq(1, length(tau_v_vals), by = 3)]
y_ticks <- tau_w_vals[seq(1, length(tau_w_vals), by = 3)]

persp3D(
  x = tau_v_vals,
  y = tau_w_vals,
  z = z_mat_tt,
  xlab = expression(tau[1]), ylab = expression(tau[2]), zlab = "Retrieval Accuracy",
  theta = 40, phi = 20,
  col.palette = rainbow(100), shade = 0.15,
  border = "grey20",
  ticktype = "detailed",
  facets = TRUE,
  xtick = x_ticks,
  ytick = y_ticks,
  cex.axis = 0.8,          # shrink label text size
  bty = "b2"
 # main = "Sensitivity of Allee Retrieval to τ1 and τ2"
)
