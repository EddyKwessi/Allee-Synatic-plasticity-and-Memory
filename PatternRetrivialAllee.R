# Step 1: Define the associative memory network
create_network <- function(n_neurons) {
  list(
    n_neurons = n_neurons,
    weights = matrix(0, nrow = n_neurons, ncol = n_neurons) # Initialize weights to zero
  )
}

# Step 2: Allee rule for storing patterns
store_patterns_allee <- function(network, patterns, learning_rate = 0.01, K=10, A = .01) {
  for (pattern in patterns) {
    for (i in 1:network$n_neurons) {
      for (j in 1:network$n_neurons) {
        if (i != j) {
          delta_w <- learning_rate * (pattern[i] * pattern[j] - (1/K)*pattern[i]^2 * network$weights[i, j]) *
            (1 - A * ifelse(network$weights[i, j] == 0, 0, 1 / network$weights[i, j]^2))
          network$weights[i, j] <- network$weights[i, j] + delta_w
        }
      }
    }
  }
  diag(network$weights) <- 0 # Prevent self-connections
  return(network)
}

# Step 3: Network dynamics for retrieval
retrieve_pattern <- function(network, initial_state, max_iterations = 30) {
  state <- initial_state
  for (i in 1:max_iterations) {
    state <- sign(network$weights %*% state) # Update state
  }
  return(state)
}

# Step 4: Generate random patterns
generate_pattern <- function(n) sample(c(-1, 1), size = n, replace = TRUE)

# Step 5: Store and retrieve patterns in an associative memory network
run_associative_memory <- function(n_neurons, n_patterns, noise_level = 0.2, learning_rate = 0.01, K=10, A =.01) {
  # Initialize the network and generate patterns
  network <- create_network(n_neurons)
  patterns <- lapply(1:n_patterns, function(x) generate_pattern(n_neurons))
  
  # Store patterns using the Allee rule
  network <- store_patterns_allee(network, patterns, learning_rate, A)
  
  # Test retrieval for each pattern
  retrieval_results <- list()
  for (idx in 1:n_patterns) {
    original_pattern <- patterns[[idx]]
    
    # Add noise to the pattern
    noisy_pattern <- original_pattern
    noisy_indices <- sample(1:n_neurons, size = floor(noise_level * n_neurons))
    noisy_pattern[noisy_indices] <- -noisy_pattern[noisy_indices]
    
    # Retrieve the pattern
    retrieved_pattern <- retrieve_pattern(network, noisy_pattern)
    
    # Store results
    retrieval_results[[idx]] <- list(
      original = original_pattern,
      noisy = noisy_pattern,
      retrieved = retrieved_pattern,
      accuracy = mean(retrieved_pattern == original_pattern)
    )
  }
  return(retrieval_results)
}

# Step 6: Run the associative memory experiment
set.seed(42) # For reproducibility
n_neurons <- 250 # Number of neurons in the network
n_patterns <- 150 # Number of patterns to store
noise_level <- 0.3 # Fraction of neurons flipped
learning_rate <- 0.01 # Learning rate for Allee rule
A <- 2 # Allee rule parameter

results <- run_associative_memory(n_neurons, n_patterns, noise_level, learning_rate, A)

# Step 7: Visualize one pattern retrieval
visualize_pattern <- function(pattern, title) {
  grid <- matrix(pattern, nrow = 10, ncol = 10)
  image(t(apply(grid, 2, rev)), col = c("red", "blue"), axes = FALSE, main = title)
}

# Visualize the results for the first pattern
par(mfrow = c(2,2),mar=c(4,2, 4, 2)) # Arrange plots side-by-side
visualize_pattern(results[[1]]$original, "Original Pattern")
visualize_pattern(results[[1]]$noisy, "Noisy Input")
visualize_pattern(results[[1]]$retrieved, "Retrieved Pattern")

#Step 8: Calculate and display overall accuracy
overall_accuracy <- sapply(results, function(res) res$accuracy)
plot(overall_accuracy, type="l",lwd=1.5,  ylab = "Retrieval Accuracy",xlab="Pattern Index")
abline(h=mean(overall_accuracy),lty=2)
# barplot(overall_accuracy, names.arg = 1:n_patterns, col = "green",
#         xlab = "Pattern Index", ylab = "Retrieval Accuracy",
#         main = "Retrieval Accuracy for Patterns")
#box()
