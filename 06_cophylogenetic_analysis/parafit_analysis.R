# ============================================================
# Host-Microbiome Cophylogeny
# Module: ParaFit analysis
#
# Purpose:
# Reproducible global and link-level cophylogenetic inference
# using phylogenetic trees and binary association matrices.
#
# Dependency: ape
# ============================================================

run_parafit <- function(
    host_tree,
    symbiont_tree,
    association_matrix,
    output_dir = "outputs/parafit",
    nperm = 9999L,
    seed = 2026L,
    correction = "lingoes",
    alpha = 0.05
) {
  
  # --------------------------------------------------------
  # 1. Dependencies and parameters
  # --------------------------------------------------------
  
  if (!requireNamespace("ape", quietly = TRUE)) {
    stop("Package 'ape' is required.")
  }
  
  stopifnot(
    length(nperm) == 1L,
    is.numeric(nperm),
    is.finite(nperm),
    nperm >= 1,
    nperm <= .Machine$integer.max,
    nperm == floor(nperm),
    length(seed) == 1L,
    is.numeric(seed),
    is.finite(seed),
    seed >= 0,
    seed <= .Machine$integer.max,
    seed == floor(seed),
    length(alpha) == 1L,
    is.numeric(alpha),
    is.finite(alpha),
    alpha > 0,
    alpha < 1
  )
  
  correction <- match.arg(
    correction,
    c("lingoes", "cailliez", "none")
  )
  
  nperm <- as.integer(nperm)
  seed <- as.integer(seed)
  
  # --------------------------------------------------------
  # 2. Import phylogenetic trees
  # --------------------------------------------------------
  
  import_tree <- function(x) {
    
    if (is.character(x) && length(x) == 1L) {
      x <- ape::read.tree(x)
    }
    
    if (!inherits(x, "phylo")) {
      stop("Input must be a phylo object or Newick file.")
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
  # 3. Import association matrix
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
  
  if (
    !is.numeric(A) &&
    !is.logical(A)
  ) {
    stop("Association matrix must be numeric or logical.")
  }
  
  if (
    anyNA(A) ||
    !all(A %in% c(0, 1))
  ) {
    stop("Association matrix must contain only 0 and 1.")
  }
  
  storage.mode(A) <- "integer"
  
  # --------------------------------------------------------
  # 4. Validate association identities
  # --------------------------------------------------------
  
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
    stop("Missing or duplicated association identifiers.")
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
  # 5. Calculate phylogenetic distances
  # --------------------------------------------------------
  
  D_host <- ape::cophenetic.phylo(host_tree)
  D_symbiont <- ape::cophenetic.phylo(symbiont_tree)
  
  D_host <- D_host[
    rownames(A),
    rownames(A),
    drop = FALSE
  ]
  
  D_symbiont <- D_symbiont[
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
  
  validate_distance(D_host)
  validate_distance(D_symbiont)
  
  # --------------------------------------------------------
  # 6. Reproducible ParaFit inference
  # --------------------------------------------------------
  
  set.seed(seed)
  
  fit <- ape::parafit(
    host.D = D_host,
    para.D = D_symbiont,
    HP = A,
    nperm = nperm,
    test.links = TRUE,
    correction = correction,
    silent = TRUE
  )
  
  # --------------------------------------------------------
  # 7. Extract global results
  # --------------------------------------------------------
  
  global_results <- data.frame(
    Hosts = nrow(A),
    Symbionts = ncol(A),
    Associations = sum(A),
    Connectance = sum(A) / length(A),
    ParaFitGlobal = fit$ParaFitGlobal,
    P_value = fit$p.global,
    Significant_nominal = fit$p.global < alpha,
    Permutations = nperm,
    Seed = seed,
    Correction = correction,
    Alpha = alpha
  )
  
  # --------------------------------------------------------
  # 8. Extract individual associations
  # --------------------------------------------------------
  
  links <- as.data.frame(fit$link.table)
  
  links$Host_ID <- names(fit$para.per.host)[
    links$Host
  ]
  
  links$Symbiont_ID <- names(fit$host.per.para)[
    links$Parasite
  ]
  
  links$pF1_BH <- p.adjust(
    links$p.F1,
    method = "BH"
  )
  
  links$pF2_BH <- p.adjust(
    links$p.F2,
    method = "BH"
  )
  
  links$F1_significant_BH <- links$pF1_BH < alpha
  links$F2_significant_BH <- links$pF2_BH < alpha
  
  # --------------------------------------------------------
  # 9. Validate computational outputs
  # --------------------------------------------------------
  
  ij <- which(A == 1, arr.ind = TRUE)
  
  expected_pairs <- paste(
    rownames(A)[ij[, 1]],
    colnames(A)[ij[, 2]],
    sep = "::"
  )
  
  observed_pairs <- paste(
    links$Host_ID,
    links$Symbiont_ID,
    sep = "::"
  )
  
  valid_p <- function(p) {
    all(is.finite(p) & p >= 0 & p <= 1)
  }
  
  checks <- c(
    Global_statistic_valid =
      is.finite(fit$ParaFitGlobal),
    
    Global_p_valid =
      valid_p(fit$p.global),
    
    Association_count =
      nrow(links) == sum(A),
    
    Association_identity =
      setequal(expected_pairs, observed_pairs),
    
    Unique_associations =
      !anyDuplicated(observed_pairs),
    
    F1_statistics_valid =
      all(is.finite(links$F1.stat)),
    
    F2_statistics_valid =
      all(is.finite(links$F2.stat)),
    
    F1_p_valid =
      valid_p(links$p.F1),
    
    F2_p_valid =
      valid_p(links$p.F2),
    
    F1_BH_valid =
      valid_p(links$pF1_BH),
    
    F2_BH_valid =
      valid_p(links$pF2_BH)
  )
  
  validation <- data.frame(
    Check = names(checks),
    Passed = unname(checks)
  )
  
  if (!isTRUE(all(checks))) {
    print(validation)
    stop("ParaFit output validation failed.")
  }
  
  # --------------------------------------------------------
  # 10. Computational provenance
  # --------------------------------------------------------
  
  provenance <- list(
    seed = seed,
    nperm = nperm,
    correction = correction,
    alpha = alpha,
    adjustment = "BH",
    adjustment_scope = "Within analysis, separately F1/F2",
    ape_version = as.character(
      utils::packageVersion("ape")
    ),
    R_version = R.version.string,
    RNG_kind = RNGkind()
  )
  
  result <- list(
    global = global_results,
    links = links,
    validation = validation,
    provenance = provenance,
    fit = fit,
    association_matrix = A,
    host_distances = D_host,
    symbiont_distances = D_symbiont
  )
  
  # --------------------------------------------------------
  # 11. Export results
  # --------------------------------------------------------
  
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  write.csv(
    global_results,
    file.path(output_dir, "parafit_global.csv"),
    row.names = FALSE
  )
  
  write.csv(
    links,
    file.path(output_dir, "parafit_links.csv"),
    row.names = FALSE
  )
  
  write.csv(
    validation,
    file.path(output_dir, "parafit_validation.csv"),
    row.names = FALSE
  )
  
  saveRDS(
    result,
    file.path(output_dir, "parafit_results.rds")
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
  # 12. Execution summary
  # --------------------------------------------------------
  
  cat("\n=== PARAFIT ANALYSIS ===\n\n")
  
  print(global_results, row.names = FALSE)
  
  cat("\nValidation checks:", length(checks), "\n")
  cat("Passed:", sum(checks), "\n")
  cat("FINAL STATUS: PASSED\n")
  
  invisible(result)
}
