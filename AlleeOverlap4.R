# ============================================================
# Allee plasticity: four-plot panel (2x2) of overlap(t)
# Each panel uses a different (m,u,K,A) set
# Reference: x* = G(u^2 K / x* + m x*), y* = (u K / x*)^2
# Secondary point: x_A = G(u sqrt(A) + m x_A), y_A = A
# Overlaps: "logistic_ref", "gaussian_ref", "rational_ref", "capR_ref"
# ============================================================

options(warn = -1)

library(deSolve)
library(ggplot2)
suppressPackageStartupMessages({
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    install.packages("patchwork", quiet = TRUE)
  }
  library(patchwork)
})

# ---------- Choose overlap ----------
Type <- "logistic_ref"   # try: "gaussian_ref", "rational_ref", "capR_ref"
#Type<-"gaussian_ref"
#Type="rational_ref"
#Type<-"capR_ref"
# ---------- Master function that returns a ggplot ----------
Masterer_fun <- function(parameters, Type,
                         kappa = 1.0, sigma = 1.0, Rcap = 1.0,
                         t_max = 20, n_time = 20000,
                         nx = 6, ny = 6) {
  # parameters order: c(m, u, K, A)
  m <- parameters[1]
  u <- parameters[2]
  K <- parameters[3]
  A <- parameters[4]
  overlap_type <- Type
  overlap_params <- list(kappa = kappa, sigma = sigma, R = Rcap)
  
  # Solver tolerances
  ode_ctrl <- list(rtol = 1e-9, atol = 1e-12)
  
  # Nonlinearity
  G <- function(z) 1 / (1 + exp(-z))
  
  # ODEs
  allee_model <- function(t, state, pars) {
    x <- state[1]; y <- state[2]
    ry <- sqrt(max(y, 0))
    dxdt <- -x + G(u * ry + m * x)
    dydt <- x * (u * ry - x * y / K) * (1 - A / y)
    list(c(dxdt, dydt))
  }
  
  # Fixed points
  solve_x_star_other <- function(u, m, K) {
    h <- function(x) G(u^2 * K / x + m * x) - x
    tries <- list(c(1e-6, 1), c(1e-6, 2), c(1e-6, 5))
    for (iv in tries) {
      xr <- try(uniroot(h, interval = iv)$root, silent = TRUE)
      if (!inherits(xr, "try-error") && is.finite(xr) && xr > 0) return(xr)
    }
    # fallback: damped fixed-point
    x <- 0.5
    for (k in 1:20000) {
      x_new <- G(u^2 * K / x + m * x)
      x_new <- 0.6 * x + 0.4 * x_new
      if (!is.finite(x_new) || x_new <= 0) x_new <- 0.5
      if (abs(x_new - x) < 1e-12) return(x_new)
      x <- x_new
    }
    warning("solve_x_star_other: iteration hit max steps; returning last iterate")
    x
  }
  
  solve_xA <- function(u, m, A) {
    h <- function(x) G(u * sqrt(A) + m * x) - x
    xr <- try(uniroot(h, interval = c(0, 1))$root, silent = TRUE)
    if (!inherits(xr, "try-error")) return(xr)
    x <- 0.5
    for (k in 1:20000) {
      x_new <- G(u * sqrt(A) + m * x)
      if (abs(x_new - x) < 1e-12) return(x_new)
      x <- x_new
    }
    warning("solve_xA: iteration hit max steps; returning last iterate")
    x
  }
  
  x_star <- solve_x_star_other(u, m, K)
  if (x_star <= 0) stop("x_* <= 0; cannot define y_*.")
  y_star <- (u * K / x_star)^2
  ref2   <- x_star^2 + y_star^2
  x_A    <- solve_xA(u, m, A)
  y_A    <- A
  
  # Overlap factory
  get_overlap_fn <- function(type, pars, x_star, y_star, ref2) {
    if (type == "logistic_ref") {
      kappa <- if (!is.null(pars$kappa)) pars$kappa else 1.0
      if (kappa <= 0) stop("logistic_ref: kappa must be > 0")
      function(x, y) {
        d2 <- (x - x_star)^2 + (y - y_star)^2
        1 / (1 + kappa * d2)
      }
    } else if (type == "gaussian_ref") {
      sigma <- if (!is.null(pars$sigma)) pars$sigma else 1.0
      if (sigma <= 0) stop("gaussian_ref: sigma must be > 0")
      function(x, y) {
        d2 <- (x - x_star)^2 + (y - y_star)^2
        exp(-d2 / (2 * sigma^2))
      }
    } else if (type == "rational_ref") {
      function(x, y) {
        d2 <- (x - x_star)^2 + (y - y_star)^2
        d2 / (d2 + ref2)
      }
    } else if (type == "capR_ref") {
      R <- if (!is.null(pars$R)) pars$R else 1.0
      if (R <= 0) stop("capR_ref: R must be > 0")
      function(x, y) {
        d <- sqrt((x - x_star)^2 + (y - y_star)^2)
        pmin(1, d / R)
      }
    } else {
      stop(sprintf("Unknown overlap_type: %s", type))
    }
  }
  overlap_fn <- get_overlap_fn(overlap_type, overlap_params, x_star, y_star, ref2)
  
  # Theoretical limit at (x_A, A)
  limit_overlap_at_xA <- function(type, pars, x_star, y_star, x_A, y_A, ref2) {
    d2 <- (x_A - x_star)^2 + (y_A - y_star)^2
    switch(type,
           logistic_ref = {
             kappa <- if (!is.null(pars$kappa)) pars$kappa else 1.0
             1 / (1 + kappa * d2)
           },
           gaussian_ref = {
             sigma <- if (!is.null(pars$sigma)) pars$sigma else 1.0
             exp(- d2 / (2 * sigma^2))
           },
           rational_ref = { d2 / (d2 + ref2) },
           capR_ref     = {
             R <- if (!is.null(pars$R)) pars$R else 1.0
             pmin(1, sqrt(d2) / R)
           },
           stop(sprintf("Unknown overlap_type: %s", type))
    )
  }
  h <- limit_overlap_at_xA(overlap_type, overlap_params, x_star, y_star, x_A, y_A, ref2)
  
  # Initial conditions grid
  grid_x <- seq(0.05, 3.0, length.out = nx)
  grid_y <- seq(0.2,  3.0, length.out = ny)
  initial_conditions <- as.list(as.data.frame(t(expand.grid(grid_x, grid_y))))
  initial_conditions <- lapply(initial_conditions, as.numeric)
  
  times <- seq(0, t_max, length.out = n_time)
  
  # Simulate & classify
  results <- list()
  class_info <- data.frame(label = character(), attractor = character(), stringsAsFactors = FALSE)
  
  classify_attractor <- function(xT, yT, x_star, y_star, x_A, y_A) {
    d_star <- sqrt((xT - x_star)^2 + (yT - y_star)^2)
    d_A    <- sqrt((xT - x_A   )^2 + (yT - y_A   )^2)
    if (d_star < d_A) "to_1" else "to_h"
  }
  
  for (ic in initial_conditions) {
    out <- ode(y = ic, times = times, func = allee_model, parms = NULL,
               rtol = ode_ctrl$rtol, atol = ode_ctrl$atol)
    df  <- as.data.frame(out)
    colnames(df)[2:3] <- c("x", "y")
    df$overlap <- overlap_fn(df$x, df$y)
    
    lbl <- paste0("x0=", signif(ic[1], 3), ", y0=", signif(ic[2], 3))
    df$label <- lbl
    results[[lbl]] <- df
    
    iT <- nrow(df)
    attr_cls <- classify_attractor(df$x[iT], df$y[iT], x_star, y_star, x_A, y_A)
    class_info <- rbind(class_info, data.frame(label = lbl, attractor = attr_cls))
  }
  
  all_results <- do.call(rbind, results)
  all_results <- merge(all_results, class_info, by = "label")
  
  # pick up to 8 from each class to reduce clutter
  pick_labels <- function(df, cls, maxn = 8) {
    labs <- unique(df$label[df$attractor == cls])
    head(labs, maxn)
  }
  labs_to_1 <- pick_labels(all_results, "to_1", 8)
  labs_to_h <- pick_labels(all_results, "to_h", 8)
  sel_labels <- c(labs_to_1, labs_to_h)
  
  plot_df <- all_results[all_results$label %in% sel_labels, ]
  if (length(labs_to_1) == 0) message("No trajectories → 1 with current parameters/ICs.")
  if (length(labs_to_h) == 0) message("No trajectories → h with current parameters/ICs.")
  
  # Title with parameters and h
  ttl <- sprintf("m=%.3g, u=%.3g, K=%.3g, A=%.3g   (h=%.3f)", m, u, K, A, h)
  
  p <- ggplot(plot_df, aes(x = time, y = overlap, group = label)) +
    geom_path(aes(color = attractor), linewidth = 0.9, alpha = 0.9) +
    scale_color_manual(values = c(to_1 = "black", to_h = "dodgerblue"),
                       labels = c(to_1 = "→ 1", to_h = "→ h"),
                       guide = "none") +
    coord_cartesian(ylim = c(0, 1)) +
    geom_hline(yintercept = 1, lty = 2, color = "black") +
    geom_hline(yintercept = h, lty = 3, color = "dodgerblue") +
    labs(title = ttl, x = "t", y = "overlap(t)") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(size = 11))
  
  return(p)
}

# --------- Define FOUR parameter sets (m,u,K,A) ----------
# (d) One interior fixed point (Oja model)
pars_d <- c(2, 2, 0.7, 0)

# (b) One interior fixed point
pars_b <- c(2, 1.5, 0.4, 0.4)

# (c) Two interior fixed points (A is repeller)
pars_c <- c(2, 2, 0.7, 0.4)

# (a) Two interior fixed points (K is repeller)
pars_a <- c(0.01, 2.5, 0.4, 1.7)

# --------- Build the four plots ----------
p_a <- Masterer_fun(pars_a, Type, kappa = 1.0)
p_b <- Masterer_fun(pars_b, Type, kappa = 1.0)
p_c <- Masterer_fun(pars_c, Type, kappa = 1.0)
p_d <- Masterer_fun(pars_d, Type, kappa = 1.0)

# --------- Combine into a 2x2 panel ----------
panel <- (p_a | p_b) / (p_c | p_d)
panel <- panel + plot_annotation(title = "Overlap trajectories: convergence to 1 vs h")
print(panel)
