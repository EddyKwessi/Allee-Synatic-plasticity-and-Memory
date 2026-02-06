library(ggplot2)
L=0.06


############################################ Case 1 ##############################################

#########
#Case 2
# b0=6
# c1=2
##case 4
#A=0
#Case 3
n=100
m=2
u=1.5
alpha=0.1
K=.04
A=2
beta=alpha/K
x0=0.3
y0=(u/(beta*x0))^2
Func<-function(x,y)
{
  u=m*x+u*sqrt(y)
  1/(1+exp(-u))
}


f <- function(x, y) {
  -x+Func(x,y)
}
g <- function(x, y) {
  x*(u-beta*x*sqrt(y))*(1-A/y)
}

### trajectories

traject<-function(x0,y0,n){
  X=numeric(n)
  Y=numeric(n)
  X[1]<-x0
  Y[1]<-y0
  
  for ( i in 1:(n-1))
  {
    X[i+1]<-f(X[i],Y[i])
    Y[i+1]<-g(X[i],Y[i])
  }
  return(cbind(X,Y))
}
xl=3.2;yl=3


## grid for contour 
x_grid <- seq(0, xl, length.out = 50)
y_grid <- seq(0, max(yl,y0), length.out = 50)
z_grid <- outer(x_grid, y_grid, function(x, y) Func(x,y)-x) # A Gaussian function
z_grid1 <- outer(x_grid, y_grid, function(x, y) u-beta*x*sqrt(y)) # A Gaussian function
contour_data <- expand.grid(x = x_grid, y = y_grid)
contour_data$z <- as.vector(z_grid)

contour_data$z1 <- as.vector(z_grid1)

#Create a grid of initial points
x_vals <- seq(x0, xl, length.out = 35)
y_vals <- seq(0, y0, length.out = 35)
grid <- expand.grid(x = x_vals, y = y_vals)

# Compute the vector field (next state minus current state)
grid$dx <- mapply(function(x, y) f(x, y), grid$x, grid$y)
grid$dy <- mapply(function(x, y) g(x, y), grid$x, grid$y)


# Normalize the vectors for consistent arrow lengths
grid$length <- sqrt(grid$dx^2 + grid$dy^2)
grid$dx <- grid$dx / grid$length
grid$dy <- grid$dy / grid$length



# Plot the vector field
ggplot(grid, aes(x = x, y = y)) +
  geom_segment(aes(xend = x + dx * L, yend = y + dy * L),
               arrow = arrow(length = unit(0.1, "cm")), size = 0.4, alpha = 1, col="magenta") +
  labs(x = "x(t)", y = "y(t)", title = "") +
  theme_minimal() +
  coord_fixed(ratio =.6)+
  geom_hline(yintercept = 0)+
  geom_vline(xintercept = 0)+
  geom_contour(data = contour_data, aes(x = x, y = y, z = z),breaks=0, lty=1,lwd=1.2,color = "red")+
  geom_contour(data = contour_data, aes(x = x, y = y, z = z1),breaks=0, lty=1,lwd=1.2,color = "blue")+
  geom_hline(yintercept = A,lwd=1,col="blue")
  #geom_vline(xintercept = x0,lwd=2)+
  #geom_hline(yintercept = y0,lwd=2)
