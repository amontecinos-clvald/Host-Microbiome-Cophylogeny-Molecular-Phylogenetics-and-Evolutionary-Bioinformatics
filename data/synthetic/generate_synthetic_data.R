
# Synthetic host-symbiont dataset
# No empirical or confidential research data are used.

generate_synthetic_data <- function(
    output_dir = "data/synthetic",
    seed = 2026L
) {

  stopifnot(requireNamespace("ape", quietly = TRUE))

  set.seed(seed)

  n_hosts <- 15L
  n_symbionts <- 20L
  n_links <- 69L

  hosts <- sprintf("Host_%02d", seq_len(n_hosts))
  symbionts <- sprintf("Symbiont_%02d", seq_len(n_symbionts))

  # Simulate phylogenetic trees

  host_tree <- ape::rtree(
    n_hosts,
    tip.label = hosts
  )

  symbiont_tree <- ape::rtree(
    n_symbionts,
    tip.label = symbionts
  )

  # Construct a binary association matrix

  A <- matrix(
    0L,
    nrow = n_hosts,
    ncol = n_symbionts,
    dimnames = list(hosts, symbionts)
  )

  # Ensure every host has at least one association

  for (i in seq_len(n_hosts)) {
    A[i, sample.int(n_symbionts, 1L)] <- 1L
  }

  # Ensure every symbiont has at least one association

  for (j in which(colSums(A) == 0L)) {
    A[sample.int(n_hosts, 1L), j] <- 1L
  }

  # Add associations until the target is reached

  available <- which(A == 0L)

  A[sample(available, n_links - sum(A))] <- 1L

  # Validate data integrity

  stopifnot(
    nrow(A) == n_hosts,
    ncol(A) == n_symbionts,
    sum(A) == n_links,
    all(A %in% c(0L, 1L)),
    all(rowSums(A) > 0L),
    all(colSums(A) > 0L),
    setequal(host_tree$tip.label, rownames(A)),
    setequal(symbiont_tree$tip.label, colnames(A))
  )

  # Export portable input files

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  ape::write.tree(
    host_tree,
    file = file.path(output_dir, "host_tree.nwk")
  )

  ape::write.tree(
    symbiont_tree,
    file = file.path(output_dir, "symbiont_tree.nwk")
  )

  write.csv(
    A,
    file = file.path(output_dir, "association_matrix.csv")
  )

  cat("Hosts:", n_hosts, "\n")
  cat("Symbionts:", n_symbionts, "\n")
  cat("Associations:", sum(A), "\n")
  cat("SYNTHETIC DATA GENERATION: PASSED\n")

  invisible(list(
    host_tree = host_tree,
    symbiont_tree = symbiont_tree,
    association_matrix = A
  ))
}
