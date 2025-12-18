# -------------------------------------------------------------
# Script: Distances Between Leaves in a Weighted Tree
# Goal: Compute pairwise distances between leaves using DFS
# -------------------------------------------------------------

# -----------------------------
# 1. Define the DFS helper function
# -----------------------------
# DFS = Depth-First Search
# It finds the unique path distance between two nodes in a tree
DFS <- function(start, end, adj_mat, visited) {
  
  # Convert node labels (0,1,2...) to R matrix row indices (1-based)
  start_idx <- start + 1
  end_idx <- end + 1
  
  # Base case: if we are already at the target node, distance = 0
  if (start_idx == end_idx) return(0)
  
  # Mark this node as visited to avoid revisiting
  visited[start_idx] <- TRUE
  
  # Explore all neighbors of the current node
  for (neighbor_idx in 1:nrow(adj_mat)) {
    
    # Check if there is an edge and the neighbor hasn't been visited
    if (adj_mat[start_idx, neighbor_idx] > 0 && !visited[neighbor_idx]) {
      
      # Recursively compute the path length from neighbor to target
      subpath <- DFS(neighbor_idx - 1, end, adj_mat, visited)
      # neighbor_idx - 1 converts R row index back to node label
      
      # If a path exists, add the edge weight from current node to neighbor
      if (!is.null(subpath)) {
        return(adj_mat[start_idx, neighbor_idx] + subpath)
      }
    }
  }
  
  # If no path is found (should not happen in a tree), return NULL
  return(NULL)
}

# -----------------------------
# 2. Define the main distance function
# -----------------------------
Distance_btwn_leaves <- function(n_leaves, adj_mat) {
  
  # Create an empty matrix to store distances between leaves
  m <- matrix(0, nrow = n_leaves, ncol = n_leaves)
  
  # Loop over all pairs of leaves (nodes 0 to n_leaves-1)
  for (i in 0:(n_leaves - 1)) {
    for (j in 0:(n_leaves - 1)) {
      if (i != j) {
        # Each search starts with all nodes unvisited
        visited <- rep(FALSE, nrow(adj_mat))
        
        # Compute distance between leaf i and leaf j using DFS
        m[i + 1, j + 1] <- DFS(i, j, adj_mat, visited)
      }
    }
  }
  
  return(m)
}

# -----------------------------
# 3. Read the adjacency list
# -----------------------------
# Example input: adjacency list of a tree
txt <- "0->4:11
1->4:2
2->5:6
3->5:7
4->0:11
4->1:2
4->5:4
5->4:4
5->3:7
5->2:6"

# Split the text into lines
lines <- strsplit(txt, "\n")[[1]]

# Convert the adjacency list into a data.frame of edges
edges <- do.call(rbind, lapply(lines, function(x) {
  parts <- strsplit(x, "->|:")[[1]]
  data.frame(
    from = as.integer(parts[1]),
    to   = as.integer(parts[2]),
    w    = as.integer(parts[3])
  )
}))

# -----------------------------
# 4. Create adjacency matrix
# -----------------------------
# Identify all nodes (both leaves and internal nodes)
nodes <- sort(unique(c(edges$from, edges$to)))

# Number of total nodes (leaves + internal nodes)
n_total <- length(nodes)

# Initialize adjacency matrix with zeros
adj_mat <- matrix(0, nrow = n_total, ncol = n_total,
                  dimnames = list(nodes, nodes))

# Fill in the weights from the edges
for (i in seq_len(nrow(edges))) {
  adj_mat[as.character(edges$from[i]), as.character(edges$to[i])] <- edges$w[i]
}

# -----------------------------
# 5. Compute distances between leaves
# -----------------------------
n_leaves <- 4  # Leaves are nodes 0,1,2,3

result <- Distance_btwn_leaves(n_leaves, adj_mat)

# -----------------------------
# 6. Print the leaf distance matrix (space/tab-separated)
# -----------------------------
apply(result, 1, function(row) cat(paste(row, collapse="\t"), "\n"))

# -------------------------------------------------------------
# End of script
# -------------------------------------------------------------
