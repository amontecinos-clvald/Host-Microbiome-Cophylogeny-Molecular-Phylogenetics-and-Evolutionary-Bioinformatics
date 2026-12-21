
# ============================================================
# PACo: Procrustean Approach to Cophylogeny
# Reusable and reproducible cophylogenetic analysis module
# ============================================================

run_paco <- function(
    host_tree,
    symbiont_tree,
    association_matrix,
    output_dir = "outputs/paco",
    nperm = 9999L,
    seed = 2026L,
    correction = "lingoes",
    method = "r0",
    symmetric = FALSE,
    jackknife = TRUE
) {
  
  # --------------------------------------------------------
  # 1. Dependency and parameter validation
  # --------------------------------------------------------
  
  packages <- c("ape", "paco", "vegan")
  
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Required package: ", pkg)
    }
  }
  
  stopifnot(
    is.numeric(nperm),
    length(nperm) == 1L,
    is.finite(nperm),
    nperm >= 1,
    nperm == floor(nperm),
    nperm <= .Machine$integer.max,
    
    is.numeric(seed),
    length(seed) == 1L,
    is.finite(seed),
    seed >= 0,
    seed == floor(seed),
    seed <= .Machine$integer.max,
    
    is.logical(symmetric),
    length(symmetric) == 1L,
    !is.na(symmetric),
    
    is.logical(jackknife),
    length(jackknife) == 1L,
    !is.na(jackknife),
    
    is.character(method),
    length(method) == 1L,
    !is.na(method),
    nzchar(method)
  )
  
  correction <- match.arg(
    correction,
    c("lingoes", "cailliez", "none")
  )
  
  nperm <- as.integer(nperm)
  seed <- as.integer(seed)
  
  # --------------------------------------------------------
  # 2. Import and validate phylogenetic trees
  # --------------------------------------------------------
  
  import_tree <- function(x) {
    
    if (is.character(x) && length(x) == 1L) {
      x <- ape::read.tree(x)
    }
    
    if (!inherits(x, "phylo")) {
      stop("Expected a phylo object or Newick file.")
    }
    
    if (
      is.null(x$edge.length) ||
      any(!is.finite(x$edge.length)) ||
      any(x$edge.length < 0)
    ) {
      stop("Invalid phylogenetic branch lengths.")
    }
    
    if (
      length(x$tip.label) < 3L ||
      anyNA(x$tip.label) ||
      any(!nzchar(x$tip.label)) ||
      anyDuplicated(x$tip.label)
    ) {
      stop("Invalid or duplicated tree tip labels.")
    }
    
    x
  }
  
  host_tree <- import_tree(host_tree)
  symbiont_tree <- import_tree(symbiont_tree)
  
  # --------------------------------------------------------
  # 3. Import and validate association matrix
  # --------------------------------------------------------
  
  if (
    is.character(association_matrix) &&
    length(association_matrix) == 1L
  ) {
    
    association_matrix <- read.csv(
      association_matrix,
      row.names = 1,
      check.names = FALSE
    )
  }
  
  A <- as.matrix(association_matrix)
  
  if (!is.numeric(A) && !is.logical(A)) {
    stop("Association matrix must be numeric or logical.")
  }
  
  if (anyNA(A) || !all(A %in% c(0, 1))) {
    stop("Association matrix must be binary.")
  }
  
  storage.mode(A) <- "integer"
  
  if (
    is.null(rownames(A)) ||
    is.null(colnames(A)) ||
    anyNA(rownames(A)) ||
    anyNA(colnames(A)) ||
    any(!nzchar(rownames(A))) ||
    any(!nzchar(colnames(A))) ||
    anyDuplicated(rownames(A)) ||
    anyDuplicated(colnames(A))
  ) {
    stop("Invalid association identifiers.")
  }
  
  if (
    any(rowSums(A) == 0) ||
    any(colSums(A) == 0)
  ) {
    stop("Association matrix contains empty rows or columns.")
  }
  
  if (!setequal(rownames(A), host_tree$tip.label)) {
    stop("Host identifiers do not match tree tips.")
  }
  
  if (!setequal(colnames(A), symbiont_tree$tip.label)) {
    stop("Symbiont identifiers do not match tree tips.")
  }
  
  # --------------------------------------------------------
  # 4. Compute phylogenetic distances
  # --------------------------------------------------------
  
  H <- stats::cophenetic(host_tree)
  P <- stats::cophenetic(symbiont_tree)
  
  H <- H[
    rownames(A),
    rownames(A),
    drop = FALSE
  ]
  
  P <- P[
    colnames(A),
    colnames(A),
    drop = FALSE
  ]
  
  validate_distance <- function(D) {
    
    stopifnot(
      all(is.finite(D)),
      all(D >= 0),
      isSymmetric(unname(D)),
      all(diag(D) == 0),
      any(D > 0)
    )
    
    invisible(TRUE)
  }
  
  validate_distance(H)
  validate_distance(P)
  
  # --------------------------------------------------------
  # 5. Prepare PACo data and principal coordinates
  # --------------------------------------------------------
  
  D <- paco::prepare_paco_data(
    H = H,
    P = P,
    HP = A
  )
  
  D <- paco::add_pcoord(
    D,
    correction = correction
  )
  
  # --------------------------------------------------------
  # 6. Global permutation-based inference
  # --------------------------------------------------------
  
  set.seed(seed)
  
  D <- paco::PACo(
    D,
    nperm = nperm,
    seed = seed,
    method = method,
    symmetric = symmetric,
    proc.warnings = FALSE
  )
  
  # --------------------------------------------------------
  # 7. Reconstruct individual association identifiers
  # --------------------------------------------------------
  
  host_ids <- rownames(D$H_PCo)
  symbiont_ids <- rownames(D$P_PCo)
  
  stopifnot(
    !is.null(host_ids),
    !is.null(symbiont_ids),
    length(host_ids) == length(symbiont_ids)
  )
  
  link_keys <- paste(
    host_ids,
    symbiont_ids,
    sep = "-"
  )
  
  ij <- which(A == 1, arr.ind = TRUE)
  
  expected_keys <- paste(
    rownames(A)[ij[, 1]],
    colnames(A)[ij[, 2]],
    sep = "-"
  )
  
  stopifnot(
    length(link_keys) == sum(A),
    !anyDuplicated(link_keys),
    !anyDuplicated(expected_keys),
    setequal(link_keys, expected_keys)
  )
  
  # --------------------------------------------------------
  # 8. Individual Procrustes residuals
  # --------------------------------------------------------
  
  link_residuals <- stats::residuals(D$proc)
  
  stopifnot(
    length(link_residuals) == length(link_keys),
    identical(names(link_residuals), host_ids),
    all(is.finite(link_residuals))
  )
  
  links <- data.frame(
    Host_ID = host_ids,
    Symbiont_ID = symbiont_ids,
    Link_ID = link_keys,
    PACo_residual = unname(link_residuals),
    PACo_squared_residual = unname(link_residuals^2),
    stringsAsFactors = FALSE
  )
  
  # --------------------------------------------------------
  # 9. Optional jackknife analysis
  # --------------------------------------------------------
  
  if (jackknife) {
    
    D <- paco::paco_links(
      D,
      .parallel = FALSE,
      proc.warnings = FALSE
    )
    
    stopifnot(
      inherits(D, "paco"),
      is.numeric(D$jackknife),
      length(D$jackknife) == sum(A),
      !is.null(names(D$jackknife)),
      !anyDuplicated(names(D$jackknife)),
      setequal(names(D$jackknife), link_keys),
      all(is.finite(D$jackknife))
    )
    
    links$PACo_jackknife <- unname(
      D$jackknife[link_keys]
    )
    
  } else {
    
    links$PACo_jackknife <- NA_real_
  }
  
  # --------------------------------------------------------
  # 10. Global results
  # --------------------------------------------------------
  
  global_results <- data.frame(
    Hosts = nrow(A),
    Symbionts = ncol(A),
    Associations = sum(A),
    Connectance = sum(A) / length(A),
    PACo_m2 = D$gof$ss,
    P_value_package = D$gof$p,
    Permutations = nperm,
    Seed = seed,
    Correction = correction,
    Null_model = method,
    Symmetric = symmetric,
    Jackknife = jackknife
  )
  
  # --------------------------------------------------------
  # 11. Automated output validation
  # --------------------------------------------------------
  
  equivalent <- function(a, b) {
    
    isTRUE(
      all.equal(
        unname(a),
        unname(b),
        tolerance = 1e-8
      )
    )
  }
  
  checks <- c(
    
    Global_statistic_valid =
      length(D$gof$ss) == 1L &&
      is.finite(D$gof$ss) &&
      D$gof$ss >= 0,
    
    Global_p_valid =
      length(D$gof$p) == 1L &&
      is.finite(D$gof$p) &&
      D$gof$p >= 0 &&
      D$gof$p <= 1,
    
    Association_count =
      nrow(links) == sum(A),
    
    Association_identity =
      setequal(links$Link_ID, expected_keys),
    
    Unique_associations =
      !anyDuplicated(links$Link_ID),
    
    Residuals_finite =
      all(is.finite(links$PACo_residual)),
    
    Residuals_nonnegative =
      all(links$PACo_residual >= 0),
    
    Residual_sum_of_squares =
      equivalent(
        sum(links$PACo_squared_residual),
        D$gof$ss
      ),
    
    Correction_match =
      identical(D$correction, correction),
    
    Null_model_match =
      identical(D$method, method),
    
    Symmetric_match =
      identical(D$symmetric, symmetric),
    
    Jackknife_valid =
      if (jackknife) {
        all(is.finite(links$PACo_jackknife))
      } else {
        all(is.na(links$PACo_jackknife))
      }
  )
  
  validation <- data.frame(
    Check = names(checks),
    Passed = unname(checks)
  )
  
  if (!isTRUE(all(checks))) {
    
    print(validation, row.names = FALSE)
    
    stop("PACo output validation failed.")
  }
  
  # --------------------------------------------------------
  # 12. Computational provenance
  # --------------------------------------------------------
  
  provenance <- list(
    seed = seed,
    nperm = nperm,
    correction = correction,
    method = method,
    symmetric = symmetric,
    jackknife = jackknife,
    p_value_definition = "Native PACo package output",
    residual_definition = "Euclidean Procrustes residual",
    ape_version = as.character(
      utils::packageVersion("ape")
    ),
    paco_version = as.character(
      utils::packageVersion("paco")
    ),
    vegan_version = as.character(
      utils::packageVersion("vegan")
    ),
    R_version = R.version.string,
    RNG_kind = RNGkind()
  )
  
  result <- list(
    global = global_results,
    links = links,
    validation = validation,
    provenance = provenance,
    fit = D,
    association_matrix = A,
    host_distances = H,
    symbiont_distances = P
  )
  
  # --------------------------------------------------------
  # 13. Export results
  # --------------------------------------------------------
  
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  write.csv(
    global_results,
    file.path(output_dir, "paco_global.csv"),
    row.names = FALSE
  )
  
  write.csv(
    links,
    file.path(output_dir, "paco_links.csv"),
    row.names = FALSE
  )
  
  write.csv(
    validation,
    file.path(output_dir, "paco_validation.csv"),
    row.names = FALSE
  )
  
  saveRDS(
    result,
    file.path(output_dir, "paco_results.rds")
  )
  
  writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "session_info.txt")
  )
  
  writeLines(
    capture.output(dput(provenance)),
    file.path(output_dir, "analysis_parameters.txt")
  )
  
  # --------------------------------------------------------
  # 14. Final report
  # --------------------------------------------------------
  
  cat("\n=== PACO ANALYSIS ===\n\n")
  
  print(global_results, row.names = FALSE)
  
  cat("\nValidation checks:", length(checks), "\n")
  cat("Passed:", sum(checks), "\n")
  cat("FINAL STATUS: PASSED\n")
  
  invisible(result)
}
