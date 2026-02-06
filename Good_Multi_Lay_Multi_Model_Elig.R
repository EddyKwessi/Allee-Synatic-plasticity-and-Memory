library(ggplot2)

# Sigmoid activation function
sigmoid <- function(x) 1 / (1 + exp(-x))

# General dynamics step with eligibility traces
general_step_with_eligibility <- function(u, v, W, M, A, K, Ev, Ew,
                                          tau_v = 10, tau_w = 20, tau_z = 0.6,
                                          kappa = 0.1, lambda = 0.05, dt = 0.01,
                                          A_plus=0.01, A_minus=0.012,tau_p=20,gamma=0.7,
                                          stdp_type = NULL) {
  L <- dim(W)[1]; N_v <- dim(W)[2]; N_u <- dim(M)[2]
  du <- matrix(0, L, N_v); dv <- matrix(0, L, N_u)
  Ev_new <- Ev; Ew_new <- Ew
  
  for (l in 1:L) {
    # Update eligibility traces
    Ev_new[l, ] <- Ev[l, ] * exp(-dt / tau_z) + v[l, ]
    Ew_new[l,,] <- Ew[l,,] * exp(-dt / tau_v) + W[l,,]
    
    # dv/dt equation
    Wu <- W[l,,] %*% u[l,]; Mv <- M[l,,] %*% v[l,]
    #dv[l,] <- (-v[l,] + sigmoid(Wu + Mv) + kappa * Ev_new[l, ]) / tau_v
    dv[l,] <- (-v[l,] + sigmoid(Wu + Mv)) / tau_v
    # dW/dt equation
    vl <- v[l, ]; ul <- u[l, ]; Wl <- W[l,,]; Wv <- Wl %*% vl
    
    if (!is.null(stdp_type)) {
      # STDP rules
      delta_t <- outer(vl, ul, "-")
      if (stdp_type == "pair") {
        dW <- A_plus * exp(-pmax(delta_t, 0) / tau_p) - A_minus * exp(pmin(delta_t, 0) / tau_p)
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
      dW <- dW + Ew_new[l,,] * lambda
    } else {
      # Hebbian/Oja/Allee rules
      diff <- if (is.infinite(K)) vl * ul else vl * (ul - Wv / K)
      gain_scalar <- if (A > 0) A / (sum(Wl^2) + 1e-3) else 0
      raw_update <- matrix(outer(vl, diff), nrow = length(vl), ncol = length(diff))
      #dW <- raw_update * (1 - gain_scalar) + Ew_new[l,,] * lambda
      dW <- raw_update * (1 - gain_scalar) 
    }
    
    W[l,,] <- Wl + dt * dW / tau_w
  }
  
  list(du = dv, dv = du, Ev = Ev_new, Ew = Ew_new, W = W)
}

# Retrieval accuracy
retrieval_accuracy <- function(v_retrieved, v_true) {
  mean(sign(v_retrieved) == sign(v_true))
}

# Experiment runner
run_experiment <- function(noise_levels, model = c("Hebbian", "Oja", "Allee",
                                                   "STDP_pair", "STDP_weight", 
                                                   "STDP_add_mult", "STDP_power", "STDP_continuous"),
                           L = 5, N_u = 25, N_v = 25, dt = 0.1, steps = 200, trials = 10) {
  model <- match.arg(model)
  results <- data.frame()
  
  if (startsWith(model, "STDP_")) {
    params <- list(A = 0, K = Inf)
    stdp_type <- sub("STDP_", "", model)
  } else {
    stdp_type <- NULL
    params <- switch(model,
                     "Hebbian" = list(A = 0, K = Inf),
                     "Oja" = list(A = 0, K = 5),
                     "Allee" = list(A = 1, K = 5))
  }
  
  for (noise in noise_levels) {
    acc_sum <- 0
    for (trial in 1:trials) {
      u_true <- matrix(sample(c(-1, 1), L * N_u, replace = TRUE), nrow = L)
      v_true <- matrix(sample(c(-1, 1), L * N_v, replace = TRUE), nrow = L)
      u_noisy <- u_true
      flip_idx <- sample(length(u_noisy), size = floor(noise * length(u_noisy)))
      u_noisy[flip_idx] <- -u_noisy[flip_idx]
      
      W <- array(rnorm(L * N_v * N_v, 0, 0.5), dim = c(L, N_v, N_v))
      M <- array(rnorm(L * N_v * N_u, 0, 0.5), dim = c(L, N_v, N_u))
      u <- u_noisy; v <- v_true
      Ev <- matrix(0, L, N_v); Ew <- array(0, dim = c(L, N_v, N_v))
      
      for (t in 1:steps) {
        step <- general_step_with_eligibility(u, v, W, M,
                                              A = params$A, K = params$K,
                                              Ev = Ev, Ew = Ew,
                                              dt = dt, stdp_type = stdp_type)
        v <- v + dt * step$du
        u <- u + dt * step$dv
        Ev <- step$Ev; Ew <- step$Ew; W <- step$W
      }
      acc_sum <- acc_sum + retrieval_accuracy(v, v_true)
    }
    results <- rbind(results, data.frame(Noise = noise, Accuracy = acc_sum / trials, Model = model))
  }
  return(results)
}

# Run and visualize results
noise_levels <- seq(0, 1, by = 0.1)
models <- c("Hebbian", "Oja", "Allee", "STDP_pair", "STDP_weight",
            "STDP_add_mult", "STDP_power", "STDP_continuous")

results_all <- do.call(rbind, lapply(models, function(model) {
  run_experiment(noise_levels, model = model)
}))

# Clean labels
results_all$Model <- factor(results_all$Model, levels = models,
                            labels = c("Hebbian", "Oja", "Allee", 
                                       "Pair STDP", "Weight STDP", "Add/Mult STDP", "Power-law STDP", "Continuous STDP"))

# Plot
# ggplot(results_all, aes(x = Noise, y = Accuracy, color = Model)) +
#   geom_line(size = 1.2) +
#   geom_point(size = 2) +
#   labs(title = "", x = "Noise Level", y = "Accuracy") +
#   theme_minimal(base_size = 14)


red_models <- c("Hebbian", "Oja", "Allee")
green_models <- c("Pair STDP", "Weight STDP", "Add/Mult STDP", "Power-law STDP", "Continuous STDP")

# Assign color gradients manually
library(scales)
red_colors <- seq_gradient_pal("firebrick1", "darkred")(seq(0, 1, length.out = length(red_models)))
green_colors <- seq_gradient_pal("palegreen3", "darkgreen")(seq(0, 1, length.out = length(green_models)))

color_map <- c(setNames(red_colors, red_models), setNames(green_colors, green_models))

# Define shape: dots for red models, stars for green
shape_map <- c(setNames(rep(16, length(red_models)), red_models),   # solid circle
               setNames(rep(8, length(green_models)), green_models)) # star

# Plot
ggplot(results_all, aes(x = Noise, y = Accuracy, color = Model, shape = Model)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  scale_color_manual(values = color_map) +
  scale_shape_manual(values = shape_map) +
  labs(title = "", x = "Noise Level", y = "Accuracy") +
  theme_minimal(base_size = 14)