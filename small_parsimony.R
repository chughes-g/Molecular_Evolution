# -----------------------------
# Parse input
# -----------------------------
parse_input <- function(filename) {
  lines <- readLines(filename)
  edges <- lines[-1]
  edges_split <- strsplit(edges, "->")
  edges_df <- data.frame(
    from = sapply(edges_split, `[`, 1),
    to   = sapply(edges_split, `[`, 2),
    stringsAsFactors = FALSE
  )
  nodes <- unique(c(edges_df$from, edges_df$to))
  adj <- setNames(vector("list", length(nodes)), nodes)
  for(node in nodes) adj[[node]] <- character(0)
  for(i in seq_len(nrow(edges_df))){
    a <- edges_df$from[i]; b <- edges_df$to[i]
    adj[[a]] <- c(adj[[a]], b)
    adj[[b]] <- c(adj[[b]], a)
  }
  is_seq <- grepl("^[ACGT]+$", nodes)
  leaves <- nodes[is_seq]
  list(adj=adj, leaves=leaves, edges_df=edges_df)
}

parse_input <- function(filename) {
  lines <- readLines(filename)
  edges <- lines[-1]
  edges_split <- strsplit(edges, "->")
  
  # Build adjacency list
  adj <- list()
  for(e in edges_split){
    a <- e[1]; b <- e[2]
    if(is.null(adj[[a]])) adj[[a]] <- character(0)
    if(is.null(adj[[b]])) adj[[b]] <- character(0)
    adj[[a]] <- unique(c(adj[[a]], b))
    adj[[b]] <- unique(c(adj[[b]], a))
  }
  
  nodes <- names(adj)
  is_seq <- grepl("^[ACGT]+$", nodes)
  leaves <- nodes[is_seq]
  
  list(adj=adj, leaves=leaves)
}

# -----------------------------
# Hamming distance
# -----------------------------
hamming <- function(a,b) sum(strsplit(a,"")[[1]] != strsplit(b,"")[[1]])

# -----------------------------
# Build rooted tree
# -----------------------------
build_rooted <- function(adj, root) {
  nodes <- names(adj)
  parent <- setNames(rep(NA_character_, length(nodes)), nodes)
  children <- lapply(nodes, function(x) character(0))
  names(children) <- nodes
  parent[root] <- ""   # mark root as visited
  dfs <- function(v){
    for(nbr in adj[[v]]){
      if(is.na(parent[nbr])){
        parent[nbr] <<- v
        children[[v]] <<- c(children[[v]], nbr)
        dfs(nbr)
      }
    }
  }
  dfs(root)
  list(parent=parent, children=children)
}

# -----------------------------
# Sankoff algorithm for a given root
# -----------------------------
sankoff_for_root <- function(adj, leaves, leaf_sequences, root, cost = NULL) {
  alphabet <- c("A","C","G","T")
  K <- length(alphabet)
  L <- nchar(leaf_sequences[[1]])
  if(is.null(cost)){
    cost <- matrix(1, nrow=K, ncol=K, dimnames=list(alphabet, alphabet))
    diag(cost) <- 0
  }
  
  nodes <- names(adj)
  rooted <- build_rooted(adj, root)
  children <- rooted$children
  
  # postorder traversal
  postorder <- character(0)
  visit <- function(v){
    for(ch in children[[v]]) visit(ch)
    postorder <<- c(postorder, v)
  }
  visit(root)
  
  INF <- 1e9
  S <- vector("list", length(nodes)); names(S) <- nodes
  
  # Initialize DP table
  for(v in nodes){
    if(v %in% leaves){
      M <- matrix(INF, nrow=L, ncol=K, dimnames=list(NULL, alphabet))
      seq_chars <- strsplit(leaf_sequences[[v]], "")[[1]]
      for(pos in 1:L){
        for(k in alphabet){
          if(seq_chars[pos] == k) M[pos, k] <- 0
        }
      }
      S[[v]] <- M
    } else {
      S[[v]] <- matrix(0, nrow=L, ncol=K, dimnames=list(NULL, alphabet))
    }
  }
  
  # DP: bottom-up
  for(v in postorder){
    if(v %in% leaves) next
    chs <- children[[v]]
    M <- matrix(0, nrow=L, ncol=K, dimnames=list(NULL, alphabet))
    for(pos in 1:L){
      for(k in alphabet){
        total <- 0
        for(ch in chs){
          vals <- S[[ch]][pos, ] + cost[, k]
          total <- total + min(vals)
        }
        M[pos, k] <- total
      }
    }
    S[[v]] <- M
  }
  
  # Score at root
  score <- sum(apply(S[[root]], 1, min))
  
  # Traceback top-down to assign sequences
  assigned <- setNames(rep(NA_character_, length(nodes)), nodes)
  
  assign_node <- function(v, parent_state = NULL){
    seq_chars <- character(L)
    M <- S[[v]]
    for(pos in 1:L){
      if(is.null(parent_state)){
        # root: pick argmin, tie-break alphabetically
        idx <- which.min(M[pos, ])
        seq_chars[pos] <- colnames(M)[idx]
      } else {
        scores <- M[pos, ] + cost[, parent_state[pos]]
        idx <- which.min(scores)
        seq_chars[pos] <- colnames(M)[idx]
      }
    }
    assigned[[v]] <<- paste(seq_chars, collapse="")
    for(ch in children[[v]]){
      if(is.na(assigned[[ch]])) assign_node(ch, seq_chars)
    }
  }
  assign_node(root)
  
  list(score=score, seqs=assigned)
}

# -----------------------------
# Small parsimony on unrooted tree
# -----------------------------
small_parsimony_unrooted <- function(adj, leaves) {
  leaf_sequences <- setNames(leaves, leaves)
  nodes <- names(adj)
  
  # Try all nodes as root (only internal nodes ideally)
  internal_nodes <- nodes[!(nodes %in% leaves)]
  best_score <- Inf
  best_result <- NULL
  
  for(root in internal_nodes){
    out <- sankoff_for_root(adj, leaves, leaf_sequences, root)
    if(out$score < best_score){
      best_score <- out$score
      best_result <- out
      best_root <- root
    }
  }
  
  list(score=best_score, seqs=best_result$seqs, root=best_root)
}

# -----------------------------
# Example usage
# -----------------------------
parsed <- parse_input("input.txt")
res <- small_parsimony_unrooted(parsed$adj, parsed$leaves)

cat("Minimal parsimony score:", res$score, "\n")
# print edges with Hamming distances
printed <- character(0)
for(a in names(parsed$adj)){
  for(b in parsed$adj[[a]]){
    key <- paste(sort(c(a,b)), collapse="_")
    if(!(key %in% printed)){
      cat(res$seqs[[a]], "->", res$seqs[[b]], ":", hamming(res$seqs[[a]], res$seqs[[b]]), "\n")
      printed <- c(printed, key)
    }
  }
}
