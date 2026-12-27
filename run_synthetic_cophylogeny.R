
# ==================================================
# Reproducible host-symbiont cophylogeny workflow
# Synthetic demonstration
# ==================================================

run_synthetic_cophylogeny <- function(
    output_dir = "outputs/synthetic_demo",
    nperm = 999L,
    seed = 2026L
) {

  start_time <- Sys.time()

  # Check dependencies

  packages <- c("ape", "paco", "vegan")

  available <- vapply(
    packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )

  if (!all(available)) {
    stop(
      "Missing packages: ",
      paste(packages[!available], collapse = ", ")
    )
  }

  # Load analytical modules

  source("data/synthetic/generate_synthetic_data.R")

  source(
    "06_cophylogenetic_analysis/parafit_analysis.R"
  )

  source(
    "06_cophylogenetic_analysis/paco_analysis.R"
  )

  source(
    "06_cophylogenetic_analysis/integrate_cophylogenetic_results.R"
  )

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  # Stage 1: Synthetic data

  cat("\n[1/4] Generating synthetic data\n")

  synthetic <- generate_synthetic_data(
    output_dir = file.path(output_dir, "01_input"),
    seed = seed
  )

  # Stage 2: ParaFit

  cat("\n[2/4] Running ParaFit\n")

  parafit_result <- run_parafit(
    host_tree = synthetic$host_tree,
    symbiont_tree = synthetic$symbiont_tree,
    association_matrix = synthetic$association_matrix,
    output_dir = file.path(output_dir, "02_parafit"),
    nperm = nperm,
    seed = seed,
    correction = "lingoes",
    alpha = 0.05
  )

  # Stage 3: PACo

  cat("\n[3/4] Running PACo\n")

  paco_result <- run_paco(
    host_tree = synthetic$host_tree,
    symbiont_tree = synthetic$symbiont_tree,
    association_matrix = synthetic$association_matrix,
    output_dir = file.path(output_dir, "03_paco"),
    nperm = nperm,
    seed = seed,
    correction = "lingoes",
    method = "r0",
    symmetric = FALSE,
    jackknife = TRUE
  )

  # Stage 4: Integrated analysis

  cat("\n[4/4] Integrating results\n")

  integrated_result <- integrate_cophylogenetic_results(
    parafit = parafit_result,
    paco = paco_result,
    output_dir = file.path(output_dir, "04_integration")
  )

  # Record computational environment

  writeLines(
    capture.output(sessionInfo()),
    file.path(output_dir, "sessionInfo.txt")
  )

  versions <- data.frame(
    Package = packages,
    Version = vapply(
      packages,
      function(p) as.character(packageVersion(p)),
      character(1)
    )
  )

  write.csv(
    versions,
    file.path(output_dir, "package_versions.csv"),
    row.names = FALSE
  )

  elapsed <- as.numeric(
    difftime(Sys.time(), start_time, units = "secs")
  )

  summary <- data.frame(
    Stage = c(
      "Synthetic data",
      "ParaFit",
      "PACo",
      "Integrated analysis"
    ),
    Status = rep("COMPLETED", 4)
  )

  write.csv(
    summary,
    file.path(output_dir, "pipeline_summary.csv"),
    row.names = FALSE
  )

  cat("\n====================================\n")
  print(summary, row.names = FALSE)
  cat("Elapsed seconds:", round(elapsed, 2), "\n")
  cat("Output directory:", output_dir, "\n")
  cat("PIPELINE EXECUTION: PASSED\n")
  cat("====================================\n")

  invisible(list(
    synthetic = synthetic,
    parafit = parafit_result,
    paco = paco_result,
    integrated = integrated_result,
    summary = summary
  ))
}
