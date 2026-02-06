library(grid)

# Set up canvas
grid.newpage()
pushViewport(viewport())

# Parameters
n_groups <- 3
red_counts <- c(3, 3, 3, 2)
blue_counts <- c(2, 2, 2, 2)
circle_radius <- 0.12
neuron_radius <- 0.012

# Group positions
group_x <- seq(0.15, 0.85, length.out = n_groups)
blue_y <- 0.7
red_y <- 0.2

# Storage for all neurons
all_reds <- data.frame(x = numeric(0), y = numeric(0))
all_blues <- data.frame(x = numeric(0), y = numeric(0))

# Draw blue neuron groups
for (i in 1:n_groups) {
  grid.circle(x = group_x[i], y = blue_y, r = circle_radius,
              gp = gpar(col = "blue", fill = NA, lwd = 2))
  theta <- seq(0, 2 * pi, length.out = blue_counts[i] + 1)[-1]
  bx <- group_x[i] + 0.75 * circle_radius * cos(theta)
  by <- blue_y + 0.75 * circle_radius * sin(theta)
  grid.circle(x = bx, y = by, r = neuron_radius, gp = gpar(fill = "blue"))
  all_blues <- rbind(all_blues, data.frame(x = bx, y = by))
}

# Draw red neuron groups
for (i in 1:n_groups) {
  grid.circle(x = group_x[i], y = red_y, r = circle_radius,
              gp = gpar(col = "red", fill = NA, lwd = 2))
  theta <- seq(0, 2 * pi, length.out = red_counts[i] + 1)[-1]
  rx <- group_x[i] + 0.75 * circle_radius * cos(theta)
  ry <- red_y + 0.75 * circle_radius * sin(theta)
  grid.circle(x = rx, y = ry, r = neuron_radius, gp = gpar(fill = "red"))
  all_reds <- rbind(all_reds, data.frame(x = rx, y = ry))
}

# Connect each red neuron to every blue neuron
for (i in 1:nrow(all_reds)) {
  for (j in 1:nrow(all_blues)) {
    grid.lines(x = unit(c(all_reds$x[i], all_blues$x[j]), "npc"),
               y = unit(c(all_reds$y[i], all_blues$y[j]), "npc"),
               gp = gpar(col = "black", lty = "dashed", lwd = 0.35))
  }
}

#Draw curved blue-blue arrows (all-to-all)
for (i in 1:(nrow(all_blues))) {
  for (j in 1:(nrow(all_blues))) {
    if (i != j) {
      grid.curve(x1 = all_blues$x[i], y1 = all_blues$y[i],
                 x2 = all_blues$x[j], y2 = all_blues$y[j],
                 curvature = 0.3,
                 square = FALSE,
                 arrow = arrow(type = "closed", length = unit(0.04, "inches")),
                 gp = gpar(col = "blue", lwd = 0.75,lty=1))
    }
  }
}
# for (i in 1:(nrow(all_blues))) {
#   for (j in 1:(nrow(all_blues))) {
#     if (i != j) {
#       # Start and end points
#       x0 <- all_blues$x[i]
#       y0 <- all_blues$y[i]
#       x1 <- all_blues$x[j]
#       y1 <- all_blues$y[j]
# 
#       # Control point offset for curvature
#       ctrl_x <- (x0 + x1)/2 + 0.05 * (y1 - y0)
#       ctrl_y <- (y0 + y1)/2 - 0.05 * (x1 - x0)
# 
#       # Use xspline with one control point (quadratic-like)
#       grid.xspline(x = unit(c(x0, ctrl_x, x1), "npc"),
#                    y = unit(c(y0, ctrl_y, y1), "npc"),
#                    shape = 1, open = TRUE,
#                    gp = gpar(col = "blue", lwd = 0.6))
# 
#       # Midpoint of control polygon (approximate curve mid)
#       xm <- (x0 + 2 * ctrl_x + x1) / 4
#       ym <- (y0 + 2 * ctrl_y + y1) / 4
# 
#       # Approximate tangent vector at midpoint
#       dx <- x1 - x0
#       dy <- y1 - y0
#       mag <- sqrt(dx^2 + dy^2)
#       dx <- dx / mag
#       dy <- dy / mag
# 
#       # Short arrow segment at midpoint
#       grid.segments(x0 = xm - 0.015 * dx, y0 = ym - 0.015 * dy,
#                     x1 = xm + 0.015 * dx, y1 = ym + 0.015 * dy,
#                     default.units = "npc",
#                     arrow = arrow(type = "closed", length = unit(0.04, "inches")),
#                     gp = gpar(col = "blue", lwd = 0.6))
#     }
#   }
# }

# Labels (moved farther out for clarity)
label_offset <- 0.11
grid.text("M", x = unit(group_x[1] - 0.12, "npc"), y = unit(blue_y + 0.1, "npc"),
          gp = gpar(fontface = "bold", cex = 1.3))
grid.text("v", x = unit(group_x[1] - 0.13, "npc"), y = unit(blue_y, "npc"),
          gp = gpar(col = "blue", fontface = "bold", cex = 1.3))
grid.text("W", x = unit(group_x[1] - 0.12, "npc"), y = unit(0.45, "npc"),
          gp = gpar(fontface = "bold", cex = 1.3))
grid.text("u", x = unit(group_x[1] - 0.13, "npc"), y = unit(red_y, "npc"),
          gp = gpar(col = "red", fontface = "bold", cex = 1.3))
