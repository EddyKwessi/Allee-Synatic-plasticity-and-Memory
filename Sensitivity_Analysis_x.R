library(deSolve)
library(ggplot2)

# Define the G function
G <- function(z) {
  1 / (1 + exp(-z))
}

# Define the system of equations
# model <- function(t, state, parameters) {
#   with(as.list(c(state, parameters)), {
#     dx <- -x + G(u * sqrt(y) + m * x)
#     dy <- x * (u - (x / K) * sqrt(y)) * (1 - A / y)
#     list(c(dx, dy))
#   })
# }
model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    dx <- -x + G(u * sqrt(y) + m * x)
    dy <- x * (u*sqrt(y) - (x*y) / K) * (1 - A / y)
    list(c(dx, dy))
  })
}

# Define parameters and initial conditions
# parameters <- list(m = 1, u = 0.5, A = 0.4, K = 1)
# state <- c(x = 0.5, y = 0.5)
# times <- seq(0, 100, by = 0.1)
parameters <- list(m = 1, u = 0.5, A = 0.4, K = 1)
state <- c(x = 0.5, y = 0.5)
times <- seq(0, 150, by = 0.1)

# Baseline simulation
baseline <- ode(y = state, times = times, func = model, parms = parameters)

# Sensitivity simulations
# param_range <- seq(0.1, 2, by = 0.2)
param_range <- seq(0.1, 5, by = 0.5)
sensitivity_results <- data.frame()

for (p in c("m", "u", "A","K")) {
  for (value in param_range) {
    params <- parameters
    params[[p]] <- value
    out <- ode(y = state, times = times, func = model, parms = params)
    out_df <- as.data.frame(out)
    out_df$Parameter <- p
    out_df$Value <- value
    sensitivity_results <- rbind(sensitivity_results, out_df)
  }
}

# Plot sensitivity results
ggplot(sensitivity_results, aes(x = time, y = x, color = as.factor(Value))) +
  geom_line(lwd=1.5) +
  facet_wrap(~Parameter, scales = "free") +
  labs(title = "", x = "Time", y = "x(t)", color = "Parameter Value") +
  theme_minimal()
