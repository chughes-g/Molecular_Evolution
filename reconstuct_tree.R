# Function to compute the limb length for leaf j
calc_limb <- function(i, k, j, adj_mat) {
  (adj_mat[i+1, j+1] + adj_mat[j+1, k+1] - adj_mat[i+1, k+1]) / 2
}

# Function to adjust the distance matrix for leaf j
adjust_matrix <- function(n, j, adj_mat) {
  min_len <- Inf
  I <- 0
  K <- 0
  
  # Step 1: Find the minimum limb length for leaf j
  for (i in 1:n) {
    for (k in 1:n) {
      if (i != k && i != j+1 && k != j+1) {   # R indices start at 1
        L <- calc_limb(i-1, k-1, j, adj_mat) # subtract 1 because leaves are 0-indexed
        if (L < min_len) {
          min_len <- L
          I <- i
          K <- k
        }
      }
    }
  }
  
  # Step 2: Make a copy of the matrix and subtract the limb length for leaf j
  new_mat <- adj_mat
  for (x in 1:n) {
    new_mat[x, j+1] <- adj_mat[x, j+1] - min_len
    new_mat[j+1, x] <- new_mat[x, j+1]    # keep symmetric
  }
  
  list(D_prime = new_mat, limb_length = min_len, attach_nodes = c(I-1, K-1))
}

# Sample input
n <- 4
j <- 1   # leaf 1
txt <- "0	13	21	22
13	0	12	13
21	12	0	13
22	13	13	0"

# Read matrix from text
lines <- strsplit(txt, "\n")[[1]]
num_list <- lapply(lines, function(x) as.numeric(strsplit(x, "[ \t]+")[[1]]))
adj_mat <- do.call(rbind, num_list)

# Apply function
result <- adjust_matrix(n, j, adj_mat)

# Print results
cat("Adjusted matrix D':\n")
print(result$D_prime)
cat("\nLimb length for leaf", j, ":", result$limb_length, "\n")
cat("Attach between nodes:", result$attach_nodes, "\n")
