# Load required libraries
library(ggplot2)

# Define sigmoid function and its derivative
G <- function(v) 1 / (1 + exp(-v))
G_prime <- function(v) G(v) * (1 - G(v))

# Parameters
u <- 2
m <-5
K <- 2.0
A <- 1

# Define tr(x, y) and det(x, y)
tr_func <- function(x, y) {
  v <- u * sqrt(y) + m * x
  term1 <- -1 + m * G_prime(v)
  term2 <- (u * x / (2 * sqrt(y)) - x^2 / K) * (1 - A / y)
  term3 <- (u * x * sqrt(y) - x^2 * y / K) * A / y^2
  term1 + term2 + term3
}

det_func <- function(x, y) {
  v <- u * sqrt(y) + m * x
  g1 <- (u * x / (2 * sqrt(y)) - x^2 / K) * (1 - A / y)
  g2 <- (u * x * sqrt(y) - x^2 * y / K) * A / y^2
  part1 <- (-1 + m * G_prime(v)) * (g1 + g2)
  part2 <- - (u / (2 * sqrt(y))) * G_prime(v) * (u * sqrt(y) - 2 * x * y / K) * (1 - A / y)
  part1 + part2
}

# Generate grid
x_vals <- seq(0.001, 1, length.out = 400)
y_vals <- seq(0.001, 2, length.out = 400)
grid <- expand.grid(x = x_vals, y = y_vals)

# Evaluate functions
grid$tr <- mapply(tr_func, grid$x, grid$y)
grid$det <- mapply(det_func, grid$x, grid$y)

# Highlight region: det > 0 and tr < 0 (as a proxy for region bounded by tr=0 and det=0)
grid$highlight <- with(grid, det > 0 & tr > 0)
grid$highlight1 <- with(grid, det > 0 )
# Plot
ggplot(grid, aes(x = x, y = y)) +
  geom_raster(data = subset(grid, highlight), aes(fill = highlight), alpha = 0.4) +
  scale_fill_manual(values = c("TRUE" = "yellow"), guide = FALSE) +
  geom_raster(data = subset(grid, highlight1), aes(fill = highlight1), alpha = 0.4) +
  scale_fill_manual(values = c("TRUE" = "green"), guide = FALSE) +
  geom_contour(aes(z = tr), breaks = 0, color = "red", size = 1.2) +
  geom_contour(aes(z = det), breaks = 0, color = "blue", size = 1.2) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0.11,size=1.2) +
  geom_hline(yintercept = 0.24,size=1.2) +
  geom_vline(xintercept = u*K/sqrt(A)) +
  xlim(0,0.3)+
  ylim(0,1)+
  
  # labs(
  #   x = "x", y = "y",
  #   title = "Region where det(x,y) > 0 and tr(x,y) < 0\nYellow: Approx. bounded region"
  # ) +
  theme_minimal(base_size = 14)
