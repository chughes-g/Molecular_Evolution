UPGMA <- function(D) {
  n <- nrow(D)
  
  # -----------------------------
  # Step 0: initialize
  # -----------------------------
  cluster_labels <- 0:(n-1)          # leaf labels
  cluster_leaves <- rep(1, n)        # number of leaf nodes per cluster
  heights <- rep(0, n)               # heights of nodes
  edges <- list()                     # adjacency list
  next_node <- n - 1                  # next internal node ID
  
  # -----------------------------
  # Main loop: merge clusters until one left
  # -----------------------------
  while(nrow(D) > 1) {
    # Step 1: find the closest pair of clusters
    min_val <- Inf
    I <- K <- 0
    for(i in 1:nrow(D)) {
      for(k in 1:nrow(D)) {
        if(i != k && !is.na(D[i,k]) && D[i,k] < min_val) {
          min_val <- D[i,k]
          I <- i
          K <- k
        }
      }
    }
    
    # Step 2: create new cluster
    new_height <- min_val / 2
    next_node <- next_node + 1
    parent_label <- next_node
    
    child_I <- cluster_labels[I]
    child_K <- cluster_labels[K]
    
    # compute branch lengths
    edge_I <- new_height - heights[child_I + 1]
    edge_K <- new_height - heights[child_K + 1]
    
    # add edges
    edges <- append(edges, list(c(parent_label, child_I, edge_I)))
    edges <- append(edges, list(c(parent_label, child_K, edge_K)))
    
    # update heights
    heights <- c(heights, new_height)
    
    # Step 3: compute distances to new cluster using leaf counts
    keep <- setdiff(1:nrow(D), c(I,K))
    new_dist <- numeric(length(keep))
    for(idx in seq_along(keep)) {
      x <- keep[idx]
      new_dist[idx] <- (cluster_leaves[I] * D[I,x] + cluster_leaves[K] * D[K,x]) / 
        (cluster_leaves[I] + cluster_leaves[K])
    }
    
    # Step 4: update distance matrix and metadata
    # compute number of leaves in new cluster BEFORE removing I,K
    new_leaves <- cluster_leaves[I] + cluster_leaves[K]
    
    # remove merged clusters
    D <- D[-c(I,K), -c(I,K)]
    cluster_labels <- cluster_labels[-c(I,K)]
    cluster_leaves <- cluster_leaves[-c(I,K)]
    
    # add new cluster
    D <- cbind(D, new_dist)
    D <- rbind(D, c(new_dist, 0))
    cluster_labels <- c(cluster_labels, parent_label)
    cluster_leaves <- c(cluster_leaves, new_leaves)
  }
  
  # Step 5: format adjacency list
  adj_list <- c()
  for(e in edges) {
    parent <- e[1]
    child <- e[2]
    length <- sprintf("%.3f", e[3])
    adj_list <- c(adj_list, paste0(child,"->",parent,":",length))
    adj_list <- c(adj_list, paste0(parent,"->",child,":",length))
  }
  
  # sort by first node for readability
  adj_list <- adj_list[order(as.numeric(sub("([0-9]+)->.*","\\1",adj_list)))]
  return(adj_list)
}

# -----------------------------
# Example input
# -----------------------------
txt <- "0 725 550 937 922 802 930 594 794 501 855 846 640 494 914 718 809 595 761 818 619 690 
725 0 940 564 909 697 559 600 808 596 773 663 962 742 498 832 928 665 552 530 648 553 
550 940 0 803 791 660 739 826 593 776 893 857 933 882 825 521 728 877 641 638 870 951 
937 564 803 0 905 527 575 878 611 704 656 607 539 959 537 963 814 712 798 490 886 650 
922 909 791 905 0 896 493 523 845 616 891 871 652 627 881 923 685 633 714 531 680 816 
802 697 660 527 896 0 836 821 807 609 597 661 864 491 822 889 746 522 583 888 589 770 
930 559 739 575 493 836 0 651 602 558 502 708 876 853 676 924 897 541 670 572 874 662 
594 600 826 878 523 821 651 0 695 486 658 843 764 906 687 880 488 689 898 745 837 485 
794 808 593 611 845 807 602 695 0 684 949 709 799 715 727 567 484 678 762 932 950 729 
501 596 776 704 616 609 558 486 684 0 723 698 577 956 752 677 518 754 654 601 653 560 
855 773 893 656 891 597 502 658 949 723 0 967 693 510 863 918 528 958 777 734 495 667 
846 663 857 607 871 661 708 843 709 698 967 0 778 628 939 532 578 915 947 696 691 861 
640 962 933 539 652 864 876 764 799 577 693 778 0 540 768 966 568 926 720 590 934 606 
494 742 882 959 627 491 853 906 715 956 510 628 540 0 805 603 775 513 848 944 757 574 
914 498 825 537 881 822 676 687 727 752 863 939 768 805 0 895 624 716 622 868 580 903 
718 832 521 963 923 889 924 880 567 677 918 532 966 603 895 0 497 584 942 912 505 936 
809 928 728 814 685 746 897 488 484 518 528 578 568 775 624 497 0 854 793 919 557 533 
595 665 877 712 633 522 541 689 678 754 958 915 926 513 716 584 854 0 585 631 571 525 
761 552 641 798 714 583 670 898 762 654 777 947 720 848 622 942 793 585 0 740 833 759 
818 530 638 490 531 888 572 745 932 601 734 696 590 944 868 912 919 631 740 0 767 851 
619 648 870 886 680 589 874 837 950 653 495 691 934 757 580 505 557 571 833 767 0 968 
690 553 951 650 816 770 662 485 729 560 667 861 606 574 903 936 533 525 759 851 968 0 
"

D <- as.matrix(read.table(text=txt, header=FALSE))

# Run UPGMA
adjacency <- UPGMA(D)

# Print adjacency list
cat(paste(adjacency, collapse="\n"))
