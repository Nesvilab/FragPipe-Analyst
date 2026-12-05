# Small synthetic reports for every data type the app supports, run through
# the same steps server.R uses: make_unique -> make_se_customized -> limma ->
# add_rejections_customized -> get_results_proteins_customized.

n_proteins <- 8
sites_per_protein <- 3  # several rows share one protein, as in real site/peptide reports
samples <- paste0("S", 1:6)

make_exp_design <- function() {
  data.frame(
    label = samples,
    sample = samples,
    sample_name = paste0("sample_", 1:6),
    condition = rep(c("A", "B"), each = 3),
    replicate = rep(1:3, 2),
    stringsAsFactors = FALSE
  )
}

make_quant <- function(n_rows, log_scale) {
  set.seed(1)
  m <- matrix(rnorm(n_rows * length(samples)), nrow = n_rows,
              dimnames = list(NULL, samples))
  m[1:5, 4:6] <- m[1:5, 4:6] + 3  # a few differential features
  m[6, 1] <- NA
  if (!log_scale) m <- 2^(m + 20)  # raw intensities, log2-transformed by make_se_customized
  as.data.frame(m)
}

# Info columns per (exp, level), named as in the FragPipe / DIA-NN reports.
make_report <- function(exp, level) {
  proteins <- sprintf("P%05d", seq_len(n_proteins))
  genes <- paste0("GENE", seq_len(n_proteins))
  if (level %in% c("site", "peptide")) {
    protein <- rep(proteins, each = sites_per_protein)
    gene <- rep(genes, each = sites_per_protein)
    suffix <- if (level == "site") {
      paste0("S", seq_along(protein) * 10)
    } else {
      paste0("PEPTIDE", seq_along(protein), "K")
    }
    index <- paste0(protein, "_", suffix)
  } else {
    protein <- sprintf("P%05d", seq_len(n_proteins * sites_per_protein))
    gene <- paste0("GENE", seq_along(protein))
  }

  info <- switch(paste(exp, level),
    "LFQ protein" = data.frame(`Protein ID` = protein, Gene = gene,
                               Description = "desc", check.names = FALSE),
    "LFQ peptide" = data.frame(Index = index, `Protein ID` = protein, Gene = gene,
                               Description = "desc", Peptide.Sequence = suffix,
                               check.names = FALSE),
    "LFQ site"    = data.frame(Index = index, `Protein ID` = protein, Gene = gene,
                               check.names = FALSE),
    "TMT protein" = data.frame(Index = protein, Gene = gene, ProteinID = protein),
    "TMT gene"    = data.frame(Index = gene, NumberPSM = 3, ProteinID = protein),
    "TMT peptide" = data.frame(Index = index, Gene = gene, ProteinID = protein,
                               Peptide = suffix),
    "TMT site"    = data.frame(Index = index, Gene = gene, ProteinID = protein,
                               Peptide = "PEPTIDEK", SequenceWindow = "AAAAAAASAAAAAAA"),
    "DIA protein" = data.frame(Protein.Group = protein, Protein.Ids = protein,
                               Protein.Names = protein, Genes = gene,
                               First.Protein.Description = "desc"),
    "DIA peptide" = data.frame(Index = index, ProteinID = protein, Gene = gene,
                               Peptide = suffix),
    "DIA site"    = data.frame(Index = index, ProteinID = protein, Gene = gene,
                               Peptide = "PEPTIDEK", SequenceWindow = "AAAAAAASAAAAAAA"),
    stop("unknown case: ", exp, " ", level)
  )
  # TMT-I reports are already log2 ratios; LFQ and DIA are raw intensities.
  cbind(info, make_quant(nrow(info), log_scale = exp == "TMT"),
        stringsAsFactors = FALSE)
}

# make_unique() arguments used by server.R for each data type.
unique_cols <- function(exp, level) {
  switch(paste(exp, level),
    "LFQ protein" = c("Gene", "Protein ID"),
    "LFQ peptide" = , "LFQ site" = c("Protein ID", "Index"),
    "DIA protein" = c("Genes", "Protein.Group"),
    c("ProteinID", "Index")  # all TMT, DIA peptide/site
  )
}

build_dep <- function(exp, level) {
  report <- make_report(exp, level)
  cols <- unique_cols(exp, level)
  data_unique <- make_unique(report, cols[1], cols[2])
  quant_cols <- which(colnames(data_unique) %in% samples)
  se <- make_se_customized(data_unique, quant_cols, make_exp_design(),
                           log2transform = exp != "TMT", exp = exp,
                           lfq_type = if (exp == "LFQ") "Intensity" else NULL,
                           level = level)
  # no imputation, as in server.R's imputed_data() with imputation = "none"
  rowData(se)$imputed <- FALSE
  rowData(se)$num_NAs <- rowSums(is.na(assay(se)))
  dep <- suppressMessages(suppressWarnings(
    test_limma_customized(se, type = "all", paired = FALSE)))
  dep <- add_rejections_customized(dep, alpha = 0.05, lfc = 1)
  list(se = se, dep = dep)
}

# Every data type selectable in the app (ui.R analysis_options) as exp/level.
all_data_types <- list(
  c("LFQ", "protein"), c("LFQ", "peptide"), c("LFQ", "site"),
  c("TMT", "protein"), c("TMT", "gene"), c("TMT", "peptide"), c("TMT", "site"),
  c("DIA", "protein"), c("DIA", "peptide"), c("DIA", "site")
)
