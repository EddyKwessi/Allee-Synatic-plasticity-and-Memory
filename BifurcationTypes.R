# Load libraries
library(ggplot2)
library(gridExtra)

# Define parameter range
A_vals <- seq(-2, 2, length.out = 400)

# 1. Saddle-Node Bifurcation: dx/dt = A + x^2
x_sn_pos <- ifelse(A_vals >= 0, sqrt(A_vals), NA)
x_sn_neg <- ifelse(A_vals >= 0, -sqrt(A_vals), NA)
df_sn <- data.frame(A = A_vals, x_pos = x_sn_pos, x_neg = x_sn_neg)

p1 <- ggplot(df_sn, aes(x = A)) +
  geom_line(aes(y = x_pos), color = "blue",lwd=1.25, na.rm = TRUE) +
  geom_line(aes(y = x_neg), color = "blue",lwd=1.25, na.rm = TRUE) +
  geom_line(aes(y = 0), color = "black", linetype = "dashed") + 
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(title = "Saddle-Node bifurcation", x = expression(mu), y = "x") +
  theme_minimal()

# 2. Transcritical Bifurcation: dx/dt = Ax - x^2
df_tc <- data.frame(A = A_vals, x0 = 0, xA = A_vals)
p2 <- ggplot(df_tc, aes(x = A)) +
  geom_line(aes(y = xA), color = "blue",lwd=1.25) +  # stable
  geom_line(aes(y = x0), color = "red", lwd=1.25,linetype = "dashed") +  # unstable
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(title = "Transcritical bifurcation", x = expression(mu), y = "x") +
  theme_minimal()

# 3. Hopf Bifurcation (limit cycle amplitude ~ sqrt(A))
amp <- ifelse(A_vals >= 0, sqrt(A_vals), NA)
df_hopf <- data.frame(A = A_vals, fixed = 0, amp = amp)
p3 <- ggplot(df_hopf, aes(x = A)) +
  geom_line(aes(y = fixed), color = "blue",lwd=1.25) +
  geom_line(aes(y = amp), color = "red", lwd=1.25,linetype = "dashed", na.rm = TRUE) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(title = "Hopf bifurcation", x = expression(mu), y = "") +
  theme_minimal()

# 4. Takens-Bogdanov Bifurcation (Schematic)
p4 <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  annotate("point", x = 0, y = 0, color = "red", size = 3) +
  annotate("text", x = 1.5, y = 1.2, label = "Hopf", color = "blue",cex=4) +
  annotate("text", x = 1.5, y = -1.2, label = "Saddle-Node", cex=4,color = "darkgreen") +
  annotate("segment", x = 0, y = 0, xend = 1.2, yend = 1,
           arrow = arrow(length = unit(0.2, "cm")), color = "blue",lwd=1.25) +
  annotate("segment", x = 0, y = 0, xend = 1.2, yend = -1,
           arrow = arrow(length = unit(0.2, "cm")),lwd=1.25, color = "darkgreen") +
  coord_cartesian(xlim = c(-2, 2), ylim = c(-2, 2)) +
  labs(title = "Takens-Bogdanov bifurcation", x = expression(mu), y = "x") +
  theme_minimal()

# Combine all plots in a 2x2 layout
grid.arrange(p1, p2, p3, p4, ncol = 2)



# # Load required library
# library(ggplot2)
# library(gridExtra)
# 
# # Define parameter range
# A_vals <- seq(-1, 2, length.out = 400)
# 
# # 1. Saddle-Node Bifurcation
# x_sn_pos <- ifelse(A_vals >= 0, sqrt(A_vals), NA)
# x_sn_neg <- ifelse(A_vals >= 0, -sqrt(A_vals), NA)
# df_sn <- data.frame(A = A_vals, x_pos = x_sn_pos, x_neg = x_sn_neg)
# 
# p1 <- ggplot(df_sn, aes(x = A)) +
#   geom_line(aes(y = x_pos), color = "blue") +
#   geom_line(aes(y = x_neg), color = "blue") +
#   geom_vline(xintercept = 0, linetype = "dashed") +
#   labs(title = "Saddle-Node Bifurcation", x = "A", y = "x") +
#   theme_minimal()
# 
# # 2. Transcritical Bifurcation: dx/dt = A*x - x^2
# df_tc <- data.frame(A = A_vals, x0 = 0, xA = A_vals)
# p2 <- ggplot(df_tc, aes(x = A)) +
#   geom_line(aes(y = xA), color = "blue") +       # stable
#   geom_line(aes(y = x0), color = "red", linetype = "dashed") +  # unstable
#   geom_vline(xintercept = 0, linetype = "dashed") +
#   labs(title = "Transcritical Bifurcation", x = "A", y = "x") +
#   theme_minimal()
# 
# # 3. Hopf Bifurcation (amplitude of limit cycle)
# amp <- ifelse(A_vals >= 0, sqrt(A_vals), NA)
# df_hopf <- data.frame(A = A_vals, fixed = 0, amp = amp)
# p3 <- ggplot(df_hopf, aes(x = A)) +
#   geom_line(aes(y = fixed), color = "blue") +
#   geom_line(aes(y = amp), color = "red", linetype = "dashed") +
#   geom_vline(xintercept = 0, linetype = "dashed") +
#   labs(title = "Hopf Bifurcation", x = "A", y = "Amplitude") +
#   theme_minimal()
# 
# # 4. Takens-Bogdanov Bifurcation (Schematic)
# df_tb <- data.frame(x = c(-2, 2), y = 0)
# p4 <- ggplot(df_tb, aes(x = x, y = y)) +
#   geom_line(linetype = "dashed", color = "black") +
#   geom_point(aes(x = 0, y = 0), color = "red", size = 3) +
#   annotate("text", x = 1.5, y = 1.2, label = "Hopf", color = "blue") +
#   annotate("text", x = 1.5, y = -1.2, label = "Saddle-Node", color = "darkgreen") +
#   geom_segment(aes(x = 0, y = 0, xend = 1.2, yend = 1), arrow = arrow(length = unit(0.2, "cm")), color = "blue") +
#   geom_segment(aes(x = 0, y = 0, xend = 1.2, yend = -1), arrow = arrow(length = unit(0.2, "cm")), color = "darkgreen") +
#   coord_cartesian(xlim = c(-1, 2), ylim = c(-2, 2)) +
#   labs(title = "Takens-Bogdanov Bifurcation", x = "A", y = "x") +
#   theme_minimal()
# 
# # Combine plots
# grid.arrange(p1, p2, p3, p4, ncol = 2)
