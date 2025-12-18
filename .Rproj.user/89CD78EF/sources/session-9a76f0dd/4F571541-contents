library(stringr)

# ----------------------------
# 1. Parse input
# ----------------------------
parse_input <- function(filename) {
  lines <- readLines(filename)
  n <- as.integer(lines[1])
  edges <- lines[-1]
  
  edges_split <- strsplit(edges, "->")
  edges_df <- data.frame(
    from = sapply(edges_split, function(x) x[1]),
    to   = sapply(edges_split, function(x) x[2]),
    stringsAsFactors = FALSE
  )
  
  # Identify leaves
  is_sequence <- grepl("^[ACGT]+$", edges_df$to)
  leaves <- unique(edges_df$to[is_sequence])
  
  # Build bidirectional adjacency
  adj <- list()
  nodes <- unique(c(edges_df$from, edges_df$to))
  for(node in nodes) adj[[node]] <- character(0)
  for(i in 1:nrow(edges_df)) {
    adj[[edges_df$from[i]]] <- c(adj[[edges_df$from[i]]], edges_df$to[i])
    adj[[edges_df$to[i]]]   <- c(adj[[edges_df$to[i]], edges_df$from[i])
    }
  
  return(list(n = n, edges_df = edges_df, adj = adj, leaves = leaves))
  }

# ----------------------------
# 2. Hamming distance
# ----------------------------
hamming <- function(s1, s2) sum(strsplit(s1, "")[[1]] != strsplit(s2, "")[[1]])

# ----------------------------
# 3. Small Parsimony with numeric internal nodes
# ----------------------------
small_parsimony_numbered <- function(adj, leaves, leaf_seqs) {
  bases <- c("A","C","G","T")
  
  # Map nodes to numeric labels: leaves keep original DNA, internal nodes start from n+1
  node_map <- list()
  next_internal <- length(leaves) + 1
  for(l in leaves) node_map[[l]] <- l
  
  # Identify internal nodes
  all_nodes <- names(adj)
  for(node in all_nodes) {
    if(!node %in% leaves) {
      node_map[[node]] <- as.character(next_internal)
      next_internal <- next_internal + 1
    }
  }
  
  # Replace adjacency keys with numeric labels
  adj_num <- list()
  for(node in names(adj)) {
    adj_num[[node_map[[node]]]] <- sapply(adj[[node]], function(x) node_map[[x]])
  }
  
  # Initialize S with leaves
  S <- list()
  seq_len <- nchar(leaf_seqs[[leaves[1]]])
  for(l in leaves) {
    seq_str <- leaf_seqs[[l]]
    S[[node_map[[l]]]] <- lapply(strsplit(seq_str,"")[[1]], function(b) {
      s <- rep(Inf,4); names(s) <- bases
      s[b] <- 0
      s
    })
  }
  
  # Pick an arbitrary edge connecting two internal nodes to root the tree
  root_edge <- NULL
  for(node in names(adj)) {
    for(nei in adj[[node]]) {
      if(!node %in% leaves && !nei %in% leaves) {
        root_edge <- c(node_map[[node]], node_map[[nei]])
        break
      }
    }
    if(!is.null(root_edge)) break
  }
  root <- paste0(root_edge, collapse="_")
  adj_num[[root]] <- root_edge
  for(r in root_edge) adj_num[[r]] <- c(setdiff(adj_num[[r]], root_edge), root)
  
  # Postorder traversal to fill internal nodes
  compute_scores <- function(node, parent=NULL) {
    for(nei in adj_num[[node]]) {
      if(!is.null(parent) && nei == parent) next
      if(is.null(S[[nei]])) compute_scores(nei, node)
    }
    
    if(!is.null(S[[node]])) return()
    
    S[[node]] <<- vector("list", seq_len)
    for(pos in 1:seq_len) {
      scores <- numeric(length(bases)); names(scores) <- bases
      for(b in bases) {
        total <- 0
        for(nei in adj_num[[node]]) {
          if(!is.null(parent) && nei == parent) next
          total <- total + min(S[[nei]][[pos]] + ifelse(bases==b,0,1))
        }
        scores[b] <- total
      }
      S[[node]][[pos]] <<- scores
    }
  }
  compute_scores(root)
  
  # Top-down sequence reconstruction
  seqs <- list()
  assign_sequences <- function(node, parent_seq=NULL, parent=NULL) {
    if(is.null(parent_seq)) {
      seq <- sapply(S[[node]], function(pos_scores) names(pos_scores)[which.min(pos_scores)])
    } else {
      seq <- character(seq_len)
      for(pos in 1:seq_len) {
        pos_scores <- S[[node]][[pos]]
        min_bases <- names(pos_scores)[pos_scores == min(pos_scores)]
        if(parent_seq[pos] %in% min_bases) seq[pos] <- parent_seq[pos]
        else seq[pos] <- min_bases[1]
      }
    }
    seqs[[node]] <<- paste(seq, collapse="")
    for(nei in adj_num[[node]]) {
      if(!is.null(parent) && nei == parent) next
      assign_sequences(nei, seq, node)
    }
  }
  assign_sequences(root)
  
  # Parsimony score
  parsimony_score <- sum(sapply(S[[root]], function(pos_scores) min(pos_scores)))
  
  return(list(score=parsimony_score, seqs=seqs, adj=adj_num))
}

# ----------------------------
# 4. Read input & prepare leaf sequences
# ----------------------------
parsed <- parse_input("input.txt")
leaf_seqs <- setNames(parsed$edges_df$to[grepl("^[ACGT]+$", parsed$edges_df$to)],
                      parsed$edges_df$to[grepl("^[ACGT]+$", parsed$edges_df$to)])

# ----------------------------
# 5. Run small parsimony with numeric internal nodes
# ----------------------------
res <- small_parsimony_numbered(parsed$adj, parsed$leaves, leaf_seqs)

cat(res$score, "\n")

# Print adjacency list in both directions
for(node in names(res$adj)) {
  for(nei in res$adj[[node]]) {
    cat(res$seqs[[node]], "->", res$seqs[[nei]], ":", hamming(res$seqs[[node]], res$seqs[[nei]]), "\n")
  }
}
