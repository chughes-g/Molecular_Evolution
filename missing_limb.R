# ----------------------------
# Additive Phylogeny in R (fixed: remove both directed edges when splitting)
# ----------------------------

limb_length <- function(D, j) {
  n <- nrow(D)
  limb <- Inf
  for (i in 1:n) {
    for (k in 1:n) {
      if (i != j && k != j) {
        val <- (D[i,j] + D[j,k] - D[i,k]) / 2
        if (val < limb) limb <- val
      }
    }
  }
  limb
}

# find a path between two node labels (start & end are numeric labels)
find_path <- function(edges, start, end, path = c()) {
  path <- c(path, start)
  if (start == end) return(path)
  for (e in edges) {
    a <- e[1]; b <- e[2]
    if (a == start && !(b %in% path)) {
      res <- find_path(edges, b, end, path)
      if (!is.null(res)) return(res)
    } else if (b == start && !(a %in% path)) {
      res <- find_path(edges, a, end, path)
      if (!is.null(res)) return(res)
    }
  }
  return(NULL)
}

additive_phylogeny <- function(D, n, next_node = NULL) {
  if (is.null(next_node)) next_node <- n
  tol <- 1e-9
  
  # base case: two leaves (0 and 1)
  if (n == 2) {
    w <- D[1,2]
    edges <- list(c(0,1,w), c(1,0,w))
    return(list(edges = edges, next_node = next_node))
  }
  
  # compute limb length for leaf n (1-based matrix index n)
  limb <- limb_length(D, n)
  
  # subtract limb from last row/col
  D[n, 1:(n-1)] <- D[n, 1:(n-1)] - limb
  D[1:(n-1), n] <- D[1:(n-1), n] - limb
  
  # find i,k such that D[i,k] = D[i,n] + D[n,k]
  found <- FALSE
  for (i in 1:(n-1)) {
    for (k in 1:(n-1)) {
      if (i != k && abs(D[i,k] - (D[i,n] + D[n,k])) < 1e-8) {
        x <- D[i,n]
        ii <- i
        kk <- k
        found <- TRUE
        break
      }
    }
    if (found) break
  }
  if (!found) stop("No i,k found satisfying additive condition")
  
  # recurse on smaller matrix (remove last leaf)
  D_new <- D[1:(n-1), 1:(n-1)]
  res <- additive_phylogeny(D_new, n-1, next_node)
  edges <- res$edges
  next_node <- res$next_node
  
  # labels:
  leaf_id <- n - 1        # the leaf that we are reinserting (0-based)
  i_node <- ii - 1        # convert matrix index -> node label (0-based)
  k_node <- kk - 1
  
  # find path between i_node and k_node in current tree
  path <- find_path(edges, i_node, k_node)
  if (is.null(path)) stop("No path found between i and k in current tree")
  
  dist_so_far <- 0
  u <- path[1]
  
  for (v in path[-1]) {
    # find index/indices of the edge u-v in edges (either orientation)
    match_idx <- which(sapply(edges, function(e) (e[1]==u && e[2]==v) || (e[1]==v && e[2]==u)))
    if (length(match_idx) == 0) stop("Edge between path nodes not found")
    # edge weight (take first match)
    w <- edges[[match_idx[1]]][3]
    
    # exact match at node v? (use tight tolerance)
    if (abs(dist_so_far + w - x) < tol) {
      # attach leaf directly to node v (add both directions)
      edges <- append(edges, list(c(v, leaf_id, limb), c(leaf_id, v, limb)))
      return(list(edges = edges, next_node = next_node))
    }
    
    # if x falls strictly inside this edge -> split it
    if (dist_so_far + w > x + tol) {
      # create new internal node
      new_node <- next_node
      next_node <- next_node + 1
      alpha <- x - dist_so_far
      beta  <- w - alpha
      
      # remove the old edge in BOTH directions (remove all matching indices)
      # Important: remove the larger indices first to avoid reindexing issues
      for (idx in sort(match_idx, decreasing = TRUE)) edges <- edges[-idx]
      
      # add the two split segments (both directions)
      edges <- append(edges, list(c(u, new_node, alpha), c(new_node, u, alpha),
                                  c(new_node, v, beta), c(v, new_node, beta)))
      # attach the leaf to the new internal node (both directions)
      edges <- append(edges, list(c(new_node, leaf_id, limb), c(leaf_id, new_node, limb)))
      return(list(edges = edges, next_node = next_node))
    }
    
    # otherwise proceed
    dist_so_far <- dist_so_far + w
    u <- v
  }
  
  # fallback: if we walked whole path without attaching, attach at last node
  edges <- append(edges, list(c(u, leaf_id, limb), c(leaf_id, u, limb)))
  return(list(edges = edges, next_node = next_node))
}

# ----------------------------
# Sample Input (your example)
# ----------------------------
txt <- "0 7472 8238 7877 428 8613 4080 3831 1228 8327 7935 4278 6036 6823 1778 7826 3902 1307 7262 2659 2659 4847
7472 0 2000 1639 7284 2375 3674 5453 6502 2089 1697 5016 2614 2417 6404 1588 5318 7325 1024 5509 5711 2867
8238 2000 0 2301 8050 1059 4440 6219 7268 773 671 5782 3380 3183 7170 1944 6084 8091 1512 6275 6477 3633
7877 1639 2301 0 7689 2676 4079 5858 6907 2390 1998 5421 3019 2822 6809 1889 5723 7730 1325 5914 6116 3272
428 7284 8050 7689 0 8425 3892 3643 1040 8139 7747 4090 5848 6635 1590 7638 3714 1119 7074 2471 2471 4659
8613 2375 1059 2676 8425 0 4815 6594 7643 578 1046 6157 3755 3558 7545 2319 6459 8466 1887 6650 6852 4008
4080 3674 4440 4079 3892 4815 0 2061 3110 4529 4137 1624 2238 3025 3012 4028 1926 3933 3464 2117 2319 1049
3831 5453 6219 5858 3643 6594 2061 0 2861 6308 5916 2259 4017 4804 2763 5807 1883 3684 5243 1868 2070 2828
1228 6502 7268 6907 1040 7643 3110 2861 0 7357 6965 3308 5066 5853 808 6856 2932 1081 6292 1689 1689 3877
8327 2089 773 2390 8139 578 4529 6308 7357 0 760 5871 3469 3272 7259 2033 6173 8180 1601 6364 6566 3722
7935 1697 671 1998 7747 1046 4137 5916 6965 760 0 5479 3077 2880 6867 1641 5781 7788 1209 5972 6174 3330
4278 5016 5782 5421 4090 6157 1624 2259 3308 5871 5479 0 3580 4367 3210 5370 2124 4131 4806 2315 2517 2391
6036 2614 3380 3019 5848 3755 2238 4017 5066 3469 3077 3580 0 1965 4968 2968 3882 5889 2404 4073 4275 1431
6823 2417 3183 2822 6635 3558 3025 4804 5853 3272 2880 4367 1965 0 5755 2771 4669 6676 2207 4860 5062 2218
1778 6404 7170 6809 1590 7545 3012 2763 808 7259 6867 3210 4968 5755 0 6758 2834 1631 6194 1591 1591 3779
7826 1588 1944 1889 7638 2319 4028 5807 6856 2033 1641 5370 2968 2771 6758 0 5672 7679 1100 5863 6065 3221
3902 5318 6084 5723 3714 6459 1926 1883 2932 6173 5781 2124 3882 4669 2834 5672 0 3755 5108 1939 2141 2693
1307 7325 8091 7730 1119 8466 3933 3684 1081 8180 7788 4131 5889 6676 1631 7679 3755 0 7115 2512 2512 4700
7262 1024 1512 1325 7074 1887 3464 5243 6292 1601 1209 4806 2404 2207 6194 1100 5108 7115 0 5299 5501 2657
2659 5509 6275 5914 2471 6650 2117 1868 1689 6364 5972 2315 4073 4860 1591 5863 1939 2512 5299 0 898 2884
2659 5711 6477 6116 2471 6852 2319 2070 1689 6566 6174 2517 4275 5062 1591 6065 2141 2512 5501 898 0 3086
4847 2867 3633 3272 4659 4008 1049 2828 3877 3722 3330 2391 1431 2218 3779 3221 2693 4700 2657 2884 3086 0
"

lines <- strsplit(txt, "\n")[[1]]
num_list <- lapply(lines, function(x) as.numeric(strsplit(x, "[ \t]+")[[1]]))
D <- do.call(rbind, num_list)
n <- nrow(D)

# Run algorithm
res <- additive_phylogeny(D, n)
edges <- res$edges

# Print adjacency list (sorted for readability)
# (We print each stored directed edge)
for (e in edges) {
  cat(e[1], "->", e[2], ":", e[3], "\n", sep = "")
}

