
# ==================================================
# Host-symbiont cophylogenetic visualization
# Reproducible synthetic demonstration
# ==================================================

plot_cophylogenetic_results <- function(
    input_dir = "outputs/synthetic_demo",
    output_dir = "outputs/synthetic_demo/05_figures",
    dpi = 300L
) {

  stopifnot(requireNamespace("ape", quietly = TRUE))

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  # Import validated analytical outputs

  host <- ape::read.tree(
    file.path(input_dir, "01_input/host_tree.nwk")
  )

  symbiont <- ape::read.tree(
    file.path(input_dir, "01_input/symbiont_tree.nwk")
  )

  A <- as.matrix(read.csv(
    file.path(input_dir, "01_input/association_matrix.csv"),
    row.names = 1,
    check.names = FALSE
  ))

  links <- read.csv(
    file.path(input_dir, "04_integration/integrated_links.csv")
  )

  stopifnot(
    sum(A) == nrow(links),
    all(is.finite(links$PACo_residual)),
    all(is.finite(links$ParaFit_pF1_BH)),
    all(links$ParaFit_pF1_BH >= 0),
    all(links$ParaFit_pF1_BH <= 1)
  )

  # Professional graphical palette

  navy <- "#17365D"
  teal <- "#168A8A"
  grey <- "#CBD5E1"
  orange <- "#C76D32"

  # Export every figure in PNG and PDF

  save_figure <- function(name, draw, width = 10, height = 7) {

    png(
      file.path(output_dir, paste0(name, ".png")),
      width = width,
      height = height,
      units = "in",
      res = dpi,
      bg = "white"
    )

    tryCatch(draw(), finally = dev.off())

    pdf(
      file.path(output_dir, paste0(name, ".pdf")),
      width = width,
      height = height
    )

    tryCatch(draw(), finally = dev.off())
  }

  # ================================================
  # Figure 1. Cophylogenetic tanglegram
  # ================================================

  cat("[1/4] Plotting tanglegram\n")

  association <- as.matrix(
    links[, c("Host_ID", "Symbiont_ID")]
  )

  save_figure(
    "01_cophylogenetic_tanglegram",
    function() {

      par(mar = c(2, 2, 4, 2))

      ape::cophyloplot(
        host,
        symbiont,
        assoc = association,
        length.line = 1,
        space = 2,
        gap = 0.15,
        type = "phylogram",
        use.edge.length = TRUE,
        rotate = FALSE,
        col = adjustcolor(teal, alpha.f = 0.30),
        lwd = 0.8,
        show.tip.label = TRUE,
        font = 1,
        cex = 0.75
      )

      title(
        main = "Host-symbiont cophylogenetic associations",
        sub = "Synthetic dataset | 69 associations"
      )
    },
    width = 12,
    height = 9
  )

  # ================================================
  # Figure 2. Binary association matrix
  # ================================================

  cat("[2/4] Plotting association matrix\n")

  save_figure(
    "02_association_matrix",
    function() {

      par(mar = c(9, 8, 4, 2))

      image(
        x = seq_len(ncol(A)),
        y = seq_len(nrow(A)),
        z = t(A[nrow(A):1, , drop = FALSE]),
        col = c("#F1F5F9", navy),
        breaks = c(-0.5, 0.5, 1.5),
        axes = FALSE,
        xlab = "",
        ylab = "",
        main = "Host-symbiont association matrix"
      )

      axis(
        1,
        at = seq_len(ncol(A)),
        labels = colnames(A),
        las = 2,
        cex.axis = 0.75
      )

      axis(
        2,
        at = seq_len(nrow(A)),
        labels = rev(rownames(A)),
        las = 2,
        cex.axis = 0.75
      )

      box()

      mtext(
        "Synthetic data | Connectance: 23%",
        side = 3,
        line = 0.3,
        cex = 0.8
      )
    }
  )

  # ================================================
  # Figure 3. Ranked PACo residuals
  # ================================================

  cat("[3/4] Plotting PACo residuals\n")

  ranked <- links[
    order(links$PACo_residual),
    ,
    drop = FALSE
  ]

  save_figure(
    "03_paco_ranked_residuals",
    function() {

      par(mar = c(5, 5, 4, 2))

      plot(
        seq_len(nrow(ranked)),
        ranked$PACo_residual,
        pch = 19,
        col = teal,
        cex = 1.1,
        xlab = "Association rank",
        ylab = "PACo residual",
        main = "Ranked PACo association residuals",
        las = 1,
        bty = "l"
      )

      abline(
        h = median(ranked$PACo_residual),
        col = orange,
        lty = 2,
        lwd = 2
      )

      legend(
        "topleft",
        legend = "Median residual",
        col = orange,
        lty = 2,
        lwd = 2,
        bty = "n"
      )
    }
  )

  # ================================================
  # Figure 4. Cross-method comparison
  # ================================================

  cat("[4/4] Plotting integrated results\n")

  save_figure(
    "04_parafit_paco_comparison",
    function() {

      par(mar = c(5, 5, 4, 2))

      plot(
        links$PACo_residual,
        links$ParaFit_pF1_BH,
        pch = 21,
        bg = adjustcolor(teal, alpha.f = 0.65),
        col = navy,
        cex = 1.2,
        ylim = c(0, 1),
        xlab = "PACo residual",
        ylab = "ParaFit F1 adjusted p-value (BH)",
        main = "Cross-method association diagnostics",
        las = 1,
        bty = "l"
      )

      abline(
        h = 0.05,
        col = orange,
        lty = 2,
        lwd = 2
      )

      legend(
        "bottomright",
        legend = "BH-adjusted threshold = 0.05",
        col = orange,
        lty = 2,
        lwd = 2,
        bty = "n"
      )
    }
  )

  # Verify graphical outputs

  files <- list.files(
    output_dir,
    pattern = "^0[1-4]_.*\\.(png|pdf)$",
    full.names = TRUE
  )

  audit <- data.frame(
    File = basename(files),
    Size_KB = round(file.info(files)$size / 1024, 2),
    Valid = file.info(files)$size > 0
  )

  stopifnot(
    nrow(audit) == 8L,
    all(audit$Valid)
  )

  write.csv(
    audit,
    file.path(output_dir, "figure_audit.csv"),
    row.names = FALSE
  )

  print(audit, row.names = FALSE)

  cat("\nVISUALIZATION: PASSED\n")

  invisible(audit)
}
