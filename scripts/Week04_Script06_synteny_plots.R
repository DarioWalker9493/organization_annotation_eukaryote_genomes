library(GENESPACE)
library(ggplot2)


# ============================================================================
# Settings
# ============================================================================

project_dir <- "/data/users/dwalker/organization_annotation_eukaryote_genomes"

wd <- file.path(
  project_dir,
  "output/comparisons/GENESPACE"
)

focal_genome <- "Lu1"

plot_dir <- file.path(
  project_dir,
  "plots"
)

riparian_dir <- file.path(
  wd,
  "processed_riparian"
)

dir.create(
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  riparian_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================================
# Load completed GENESPACE run
# ============================================================================

gsparams_file <- file.path(
  wd,
  "results",
  "gsParams.rda"
)

if (!file.exists(gsparams_file)) {
  stop(
    paste(
      "Missing GENESPACE parameter file:",
      gsparams_file
    )
  )
}

load(gsparams_file)

if (!exists("gsParam")) {
  stop("Object gsParam was not found in gsParams.rda")
}


message("============================================")
message("Week 5 - GENESPACE synteny visualization")
message("============================================")

message("")
message("GENESPACE directory:")
message(wd)

message("")
message("Focal genome:")
message(focal_genome)


# ============================================================================
# Lu1 scaffold orientation for visualization
# ============================================================================

# Six Lu1 scaffolds show predominantly reverse-oriented syntenic
# relationships relative to TAIR10.
#
# These scaffolds are inverted for visualization only in order to improve
# readability of the riparian plots. The underlying Lu1 assembly sequences
# are not modified.

flips <- data.frame(
  genome = rep(focal_genome, 6),
  chr = c(
    "contig_119",
    "contig_49",
    "contig_54",
    "contig_118",
    "contig_106",
    "contig_32"
  )
)


message("")
message("Lu1 scaffolds inverted for visualization:")

print(flips)


# ============================================================================
# PLOT 09
# Lu1 versus TAIR10
# ============================================================================

pairwise_pdf <- file.path(
  plot_dir,
  "09_Lu1_vs_TAIR10_riparian.pdf"
)

pairwise_png <- file.path(
  plot_dir,
  "09_Lu1_vs_TAIR10_riparian.png"
)


message("")
message("Creating Plot 09:")
message(pairwise_pdf)


rip09 <- plot_riparian(
  gsParam,
  genomeIDs = c(
    "TAIR10",
    focal_genome
  ),
  refGenome = "TAIR10",
  reorderBySynteny = TRUE,
  syntenyWeight = 1,
  invertTheseChrs = flips,
  forceRecalcBlocks = TRUE,
  scalePlotWidth = 1.25,
  pdfFile = pairwise_pdf
)


# Save the same GENESPACE plot as PNG for direct display in GitHub README.

ggsave(
  filename = pairwise_png,
  plot = rip09$plotData$ggplotObj,
  width = 12,
  height = 3,
  units = "in",
  dpi = 300,
  bg = "white"
)


# Also keep an analysis copy of the PDF with the GENESPACE results.

file.copy(
  pairwise_pdf,
  file.path(
    riparian_dir,
    "Lu1_vs_TAIR10.pdf"
  ),
  overwrite = TRUE
)


# ============================================================================
# PLOT 10
# All five genomes relative to TAIR10
# ============================================================================

all_genomes_pdf <- file.path(
  plot_dir,
  "10_all_genomes_TAIR10_riparian.pdf"
)

all_genomes_png <- file.path(
  plot_dir,
  "10_all_genomes_TAIR10_riparian.png"
)


message("")
message("Creating Plot 10:")
message(all_genomes_pdf)


rip10 <- plot_riparian(
  gsParam,
  refGenome = "TAIR10",
  reorderBySynteny = TRUE,
  syntenyWeight = 1,
  invertTheseChrs = flips,
  forceRecalcBlocks = TRUE,
  scalePlotWidth = 1.5,
  pdfFile = all_genomes_pdf
)


# Save the same GENESPACE plot as PNG for direct display in GitHub README.

ggsave(
  filename = all_genomes_png,
  plot = rip10$plotData$ggplotObj,
  width = 12,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)


# Also keep an analysis copy of the PDF with the GENESPACE results.

file.copy(
  all_genomes_pdf,
  file.path(
    riparian_dir,
    "all_genomes_TAIR10.pdf"
  ),
  overwrite = TRUE
)


# ============================================================================
# Final checks
# ============================================================================

expected_outputs <- c(
  pairwise_pdf,
  pairwise_png,
  all_genomes_pdf,
  all_genomes_png
)

missing_outputs <- expected_outputs[
  !file.exists(expected_outputs)
]

if (length(missing_outputs) > 0) {

  stop(
    paste(
      "Missing expected plot(s):",
      paste(
        missing_outputs,
        collapse = ", "
      )
    )
  )

}


message("")
message("============================================")
message("Synteny plots completed successfully")
message("============================================")

message("")
message("Plot 09 PDF:")
message(pairwise_pdf)

message("")
message("Plot 09 PNG:")
message(pairwise_png)

message("")
message("Plot 10 PDF:")
message(all_genomes_pdf)

message("")
message("Plot 10 PNG:")
message(all_genomes_png)

message("")
message("GENESPACE analysis copies:")
message(riparian_dir)

message("")
message(
  "Lu1 scaffold inversions affect visualization only and do not modify the assembly."
)