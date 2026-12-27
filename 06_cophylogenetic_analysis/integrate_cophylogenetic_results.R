
# ============================================================
# ParaFit-PACo integration
# Reproducible integration of cophylogenetic results
# ============================================================

integrate_cophylogenetic_results <- function(
    parafit,
    paco,
    output_dir = "outputs/cophylogeny_integrated",
    tolerance = 1e-8
) {

  # --------------------------------------------------------
  # 1. Import results
  # --------------------------------------------------------

  import_result <- function(x) {

    if (is.character(x) && length(x) == 1L) {
      x <- readRDS(x)
    }

    if (!is.list(x)) {
      stop("Expected a result list or RDS file.")
    }

    required <- c(
      "global",
      "links",
      "validation",
      "provenance",
      "association_matrix",
      "host_distances",
      "symbiont_distances"
    )

    if (!all(required %in% names(x))) {
      stop("Missing required result components.")
    }

    x
  }

  stopifnot(
    is.numeric(tolerance),
    length(tolerance) == 1L,
    is.finite(tolerance),
    tolerance > 0
  )

  pf <- import_result(parafit)
  pc <- import_result(paco)

  equivalent <- function(a, b) {

    isTRUE(
      all.equal(
        a,
        b,
        tolerance = tolerance
      )
    )
  }

  # --------------------------------------------------------
  # 2. Validate input structures
  # --------------------------------------------------------

  pf_required <- c(
    "Host_ID",
    "Symbiont_ID",
    "F1.stat",
    "F2.stat",
    "p.F1",
    "p.F2",
    "pF1_BH",
    "pF2_BH",
    "F1_significant_BH",
    "F2_significant_BH"
  )

  pc_required <- c(
    "Host_ID",
    "Symbiont_ID",
    "PACo_residual",
    "PACo_squared_residual",
    "PACo_jackknife"
  )

  stopifnot(
    all(pf_required %in% names(pf$links)),
    all(pc_required %in% names(pc$links)),
    nrow(pf$global) == 1L,
    nrow(pc$global) == 1L,
    length(pf$validation$Passed) > 0L,
    length(pc$validation$Passed) > 0L,
    isTRUE(all(pf$validation$Passed)),
    isTRUE(all(pc$validation$Passed))
  )

  # --------------------------------------------------------
  # 3. Validate association matrices
  # --------------------------------------------------------

  A <- pf$association_matrix
  B <- pc$association_matrix

  validate_matrix <- function(M) {

    stopifnot(
      is.matrix(M),
      !is.null(rownames(M)),
      !is.null(colnames(M)),
      !anyNA(rownames(M)),
      !anyNA(colnames(M)),
      !anyDuplicated(rownames(M)),
      !anyDuplicated(colnames(M)),
      all(nzchar(rownames(M))),
      all(nzchar(colnames(M))),
      !anyNA(M),
      all(M %in% c(0, 1)),
      all(rowSums(M) > 0),
      all(colSums(M) > 0)
    )
  }

  validate_matrix(A)
  validate_matrix(B)

  stopifnot(
    setequal(rownames(A), rownames(B)),
    setequal(colnames(A), colnames(B))
  )

  B <- B[
    rownames(A),
    colnames(A),
    drop = FALSE
  ]

  stopifnot(equivalent(A, B))

  # --------------------------------------------------------
  # 4. Validate phylogenetic distances
  # --------------------------------------------------------

  align_distance <- function(D, ids) {

    stopifnot(
      is.matrix(D),
      !anyDuplicated(rownames(D)),
      !anyDuplicated(colnames(D)),
      setequal(rownames(D), ids),
      setequal(colnames(D), ids),
      all(is.finite(D)),
      all(D >= 0)
    )

    D <- D[ids, ids, drop = FALSE]

    stopifnot(
      isSymmetric(unname(D)),
      all(diag(D) == 0)
    )

    D
  }

  H_pf <- align_distance(
    pf$host_distances,
    rownames(A)
  )

  H_pc <- align_distance(
    pc$host_distances,
    rownames(A)
  )

  P_pf <- align_distance(
    pf$symbiont_distances,
    colnames(A)
  )

  P_pc <- align_distance(
    pc$symbiont_distances,
    colnames(A)
  )

  stopifnot(
    equivalent(H_pf, H_pc),
    equivalent(P_pf, P_pc),
    identical(
      pf$provenance$correction,
      pc$provenance$correction
    )
  )

  # --------------------------------------------------------
  # 5. Construct unambiguous association keys
  # --------------------------------------------------------

  make_keys <- function(host, symbiont) {

    host <- as.character(host)
    symbiont <- as.character(symbiont)

    stopifnot(
      length(host) == length(symbiont),
      !anyNA(host),
      !anyNA(symbiont),
      all(nzchar(host)),
      all(nzchar(symbiont))
    )

    paste0(
      nchar(host, type = "bytes"),
      ":",
      host,
      nchar(symbiont, type = "bytes"),
      ":",
      symbiont
    )
  }

  pf_keys <- make_keys(
    pf$links$Host_ID,
    pf$links$Symbiont_ID
  )

  pc_keys <- make_keys(
    pc$links$Host_ID,
    pc$links$Symbiont_ID
  )

  ij <- which(A == 1, arr.ind = TRUE)

  expected_keys <- make_keys(
    rownames(A)[ij[, 1]],
    colnames(A)[ij[, 2]]
  )

  stopifnot(
    !anyDuplicated(pf_keys),
    !anyDuplicated(pc_keys),
    !anyDuplicated(expected_keys),
    length(pf_keys) == sum(A),
    length(pc_keys) == sum(A),
    setequal(pf_keys, expected_keys),
    setequal(pc_keys, expected_keys)
  )

  # --------------------------------------------------------
  # 6. Align results by association identity
  # --------------------------------------------------------

  pf_idx <- match(expected_keys, pf_keys)
  pc_idx <- match(expected_keys, pc_keys)

  stopifnot(
    !anyNA(pf_idx),
    !anyNA(pc_idx)
  )

  pf_links <- pf$links[
    pf_idx,
    pf_required,
    drop = FALSE
  ]

  pc_links <- pc$links[
    pc_idx,
    pc_required,
    drop = FALSE
  ]

  stopifnot(
    identical(
      as.character(pf_links$Host_ID),
      as.character(pc_links$Host_ID)
    ),
    identical(
      as.character(pf_links$Symbiont_ID),
      as.character(pc_links$Symbiont_ID)
    )
  )

  # --------------------------------------------------------
  # 7. Integrate link-level results
  # --------------------------------------------------------

  links <- data.frame(

    Host_ID = pf_links$Host_ID,

    Symbiont_ID = pf_links$Symbiont_ID,

    Association_ID = expected_keys,

    ParaFit_F1 = pf_links$F1.stat,

    ParaFit_F2 = pf_links$F2.stat,

    ParaFit_pF1 = pf_links$p.F1,

    ParaFit_pF2 = pf_links$p.F2,

    ParaFit_pF1_BH = pf_links$pF1_BH,

    ParaFit_pF2_BH = pf_links$pF2_BH,

    ParaFit_F1_significant_BH =
      pf_links$F1_significant_BH,

    ParaFit_F2_significant_BH =
      pf_links$F2_significant_BH,

    PACo_residual =
      pc_links$PACo_residual,

    PACo_squared_residual =
      pc_links$PACo_squared_residual,

    PACo_jackknife =
      pc_links$PACo_jackknife,

    stringsAsFactors = FALSE
  )

  # --------------------------------------------------------
  # 8. Validate numerical results
  # --------------------------------------------------------

  valid_p <- function(p) {

    is.numeric(p) &&
      all(is.finite(p)) &&
      all(p >= 0 & p <= 1)
  }

  stopifnot(
    all(is.finite(links$ParaFit_F1)),
    all(is.finite(links$ParaFit_F2)),
    valid_p(links$ParaFit_pF1),
    valid_p(links$ParaFit_pF2),
    valid_p(links$ParaFit_pF1_BH),
    valid_p(links$ParaFit_pF2_BH),
    all(is.finite(links$PACo_residual)),
    all(links$PACo_residual >= 0),
    all(is.finite(links$PACo_squared_residual)),
    all(links$PACo_squared_residual >= 0),
    is.logical(links$ParaFit_F1_significant_BH),
    is.logical(links$ParaFit_F2_significant_BH),
    !anyNA(links$ParaFit_F1_significant_BH),
    !anyNA(links$ParaFit_F2_significant_BH),
    equivalent(
      links$PACo_residual^2,
      links$PACo_squared_residual
    )
  )

  # --------------------------------------------------------
  # 9. Descriptive PACo contributions
  # --------------------------------------------------------

  total_squared_residual <- sum(
    links$PACo_squared_residual
  )

  stopifnot(
    equivalent(
      total_squared_residual,
      pc$global$PACo_m2
    )
  )

  links$PACo_contribution_percent <-
    if (total_squared_residual > 0) {

      100 *
        links$PACo_squared_residual /
        total_squared_residual

    } else {

      rep(NA_real_, nrow(links))
    }

  links$PACo_residual_rank <- rank(
    links$PACo_residual,
    ties.method = "average"
  )

  # --------------------------------------------------------
  # 10. Preserve global results separately
  # --------------------------------------------------------

  global <- data.frame(

    Method = c("ParaFit", "PACo"),

    Statistic_name = c(
      "ParaFitGlobal",
      "PACo_m2"
    ),

    Statistic = c(
      pf$global$ParaFitGlobal,
      pc$global$PACo_m2
    ),

    P_value_package = c(
      pf$global$P_value,
      pc$global$P_value_package
    ),

    Permutations = c(
      pf$global$Permutations,
      pc$global$Permutations
    ),

    Seed = c(
      pf$global$Seed,
      pc$global$Seed
    ),

    Correction = c(
      pf$global$Correction,
      pc$global$Correction
    ),

    Hosts = nrow(A),

    Symbionts = ncol(A),

    Associations = sum(A),

    stringsAsFactors = FALSE
  )

  # --------------------------------------------------------
  # 11. Descriptive summary
  # --------------------------------------------------------

  summary_results <- data.frame(

    Hosts = nrow(A),

    Symbionts = ncol(A),

    Associations = sum(A),

    Connectance = sum(A) / length(A),

    F1_significant_BH = sum(
      links$ParaFit_F1_significant_BH
    ),

    F2_significant_BH = sum(
      links$ParaFit_F2_significant_BH
    ),

    Median_PACo_residual = median(
      links$PACo_residual
    ),

    Maximum_PACo_residual = max(
      links$PACo_residual
    ),

    Jackknife_available = all(
      is.finite(links$PACo_jackknife)
    )
  )

  # --------------------------------------------------------
  # 12. Automated validation
  # --------------------------------------------------------

  checks <- c(

    ParaFit_internal_validation =
      isTRUE(all(pf$validation$Passed)),

    PACo_internal_validation =
      isTRUE(all(pc$validation$Passed)),

    Association_matrix =
      equivalent(A, B),

    Host_distances =
      equivalent(H_pf, H_pc),

    Symbiont_distances =
      equivalent(P_pf, P_pc),

    Correction_match =
      identical(
        pf$provenance$correction,
        pc$provenance$correction
      ),

    Association_count =
      nrow(links) == sum(A),

    Association_identity =
      setequal(
        links$Association_ID,
        expected_keys
      ),

    Unique_associations =
      !anyDuplicated(links$Association_ID),

    ParaFit_F1_preserved =
      equivalent(
        links$ParaFit_F1,
        pf$links$F1.stat[pf_idx]
      ),

    ParaFit_F2_preserved =
      equivalent(
        links$ParaFit_F2,
        pf$links$F2.stat[pf_idx]
      ),

    ParaFit_p_values_preserved =
      equivalent(
        links$ParaFit_pF1,
        pf$links$p.F1[pf_idx]
      ) &&
      equivalent(
        links$ParaFit_pF2,
        pf$links$p.F2[pf_idx]
      ),

    BH_values_preserved =
      equivalent(
        links$ParaFit_pF1_BH,
        pf$links$pF1_BH[pf_idx]
      ) &&
      equivalent(
        links$ParaFit_pF2_BH,
        pf$links$pF2_BH[pf_idx]
      ),

    BH_flags_preserved =
      identical(
        links$ParaFit_F1_significant_BH,
        pf$links$F1_significant_BH[pf_idx]
      ) &&
      identical(
        links$ParaFit_F2_significant_BH,
        pf$links$F2_significant_BH[pf_idx]
      ),

    PACo_residuals_preserved =
      equivalent(
        links$PACo_residual,
        pc$links$PACo_residual[pc_idx]
      ),

    PACo_jackknife_preserved =
      equivalent(
        links$PACo_jackknife,
        pc$links$PACo_jackknife[pc_idx]
      ),

    PACo_jackknife_valid =
      all(is.finite(links$PACo_jackknife)) ||
      all(is.na(links$PACo_jackknife)),

    PACo_sum_of_squares =
      equivalent(
        sum(links$PACo_squared_residual),
        pc$global$PACo_m2
      ),

    Contribution_total =
      if (total_squared_residual > 0) {

        equivalent(
          sum(
            links$PACo_contribution_percent
          ),
          100
        )

      } else {

        all(is.na(
          links$PACo_contribution_percent
        ))
      },

    Global_p_values_valid =
      valid_p(global$P_value_package),

    Global_statistics_valid =
      length(global$Statistic) == 2L &&
      all(is.finite(global$Statistic))
  )

  validation <- data.frame(
    Check = names(checks),
    Passed = unname(checks)
  )

  if (!isTRUE(all(checks))) {

    print(validation, row.names = FALSE)

    stop("Cophylogenetic integration failed.")
  }

  # --------------------------------------------------------
  # 13. Computational provenance
  # --------------------------------------------------------

  provenance <- list(

    integration_method =
      "One-to-one association matching",

    key_definition =
      "Length-prefixed host and symbiont identifiers",

    numerical_tolerance = tolerance,

    p_value_combination = "None",

    multiple_testing =
      "Original ParaFit BH results preserved",

    PACo_contribution =
      "Percentage of total squared residual",

    interpretation =
      "Complementary, non-independent evidence",

    parafit = pf$provenance,

    paco = pc$provenance,

    R_version = R.version.string
  )

  result <- list(
    global = global,
    links = links,
    summary = summary_results,
    validation = validation,
    provenance = provenance,
    association_matrix = A,
    host_distances = H_pf,
    symbiont_distances = P_pf
  )

  # --------------------------------------------------------
  # 14. Export integrated results
  # --------------------------------------------------------

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  write.csv(
    global,
    file.path(output_dir, "integrated_global.csv"),
    row.names = FALSE
  )

  write.csv(
    links,
    file.path(output_dir, "integrated_links.csv"),
    row.names = FALSE
  )

  write.csv(
    summary_results,
    file.path(output_dir, "integrated_summary.csv"),
    row.names = FALSE
  )

  write.csv(
    validation,
    file.path(output_dir, "integration_validation.csv"),
    row.names = FALSE
  )

  saveRDS(
    result,
    file.path(output_dir, "integrated_results.rds")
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
  # 15. Final report
  # --------------------------------------------------------

  cat("\n=== PARAFIT-PACO INTEGRATION ===\n\n")

  print(global, row.names = FALSE)

  cat("\nDescriptive summary:\n")

  print(summary_results, row.names = FALSE)

  cat("\nAssociations:", nrow(links), "\n")
  cat("Validation checks:", length(checks), "\n")
  cat("Passed:", sum(checks), "\n")
  cat("Failed:", sum(!checks), "\n")
  cat("FINAL STATUS: PASSED\n")

  invisible(result)
}
