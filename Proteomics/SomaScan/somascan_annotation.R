# somascan_annotation.R - analyte annotation map (SeqId -> protein) plus
# organ-of-origin via the Uhlen tissue-enriched table.
#
# Inputs are vendored under Code/pipeline/annotations/ so the pipeline runs in
# one shot. Regenerate them with annotations/build_annotation_inputs.R.

clean_ensg <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- sub("\\..*$", "", x)
  x[!nzchar(x)] <- NA_character_
  x
}

load_annotation_inputs <- function(annotations_dir) {
  uh_path <- file.path(annotations_dir, "uhlen_s2_tissue_enriched.csv")
  e2e_path <- file.path(annotations_dir, "entrez_to_ensembl.csv")
  if (!file.exists(uh_path)) {
    stop("Missing annotation file: ", uh_path,
         "\nRun: Rscript Code/pipeline/annotations/build_annotation_inputs.R")
  }
  if (!file.exists(e2e_path)) {
    stop("Missing annotation file: ", e2e_path,
         "\nRun: Rscript Code/pipeline/annotations/build_annotation_inputs.R")
  }
  uh <- utils::read.csv(uh_path, stringsAsFactors = FALSE, check.names = FALSE)
  e2e <- utils::read.csv(e2e_path, stringsAsFactors = FALSE, check.names = FALSE)

  need <- c("ensg_id", "description", "display_name", "enriched_tissue")
  missing <- setdiff(need, names(uh))
  if (length(missing) > 0) {
    stop("Uhlen annotation is missing column(s): ", paste(missing, collapse = ", "))
  }
  if (!all(c("ENTREZID", "ENSEMBL") %in% names(e2e))) {
    stop("entrez_to_ensembl.csv must have columns ENTREZID and ENSEMBL")
  }
  uh$ensg_id <- clean_ensg(uh$ensg_id)
  uh <- uh[!is.na(uh$ensg_id) & !duplicated(uh$ensg_id), , drop = FALSE]
  list(uhlen = uh, entrez_to_ensembl = e2e)
}

build_analyte_annotation <- function(ai, annotations_dir) {
  inp <- load_annotation_inputs(annotations_dir)
  uh <- inp$uhlen
  e2e <- inp$entrez_to_ensembl

  e2e$ENTREZID <- trimws(as.character(e2e$ENTREZID))
  e2e$ENSEMBL <- clean_ensg(e2e$ENSEMBL)
  e2e <- e2e[!is.na(e2e$ENSEMBL) & !duplicated(e2e$ENTREZID), , drop = FALSE]
  ensg_lookup <- stats::setNames(e2e$ENSEMBL, e2e$ENTREZID)

  getcol <- function(df, col) {
    if (col %in% names(df)) as.character(df[[col]]) else rep(NA_character_, nrow(df))
  }

  out <- data.frame(
    SeqId = as.character(ai$SeqId),
    AptName = as.character(ai$AptName),
    Target = getcol(ai, "Target"),
    TargetFullName = getcol(ai, "TargetFullName"),
    EntrezGeneID = getcol(ai, "EntrezGeneID"),
    EntrezGeneSymbol = getcol(ai, "EntrezGeneSymbol"),
    UniProt = getcol(ai, "UniProt"),
    SomaId = getcol(ai, "SomaId"),
    Organism = getcol(ai, "Organism"),
    Type = getcol(ai, "Type"),
    Dilution = getcol(ai, "Dilution"),
    stringsAsFactors = FALSE
  )

  is_human_protein <- out$Organism == "Human" & out$Type == "Protein"
  entrez <- trimws(out$EntrezGeneID)
  out$ENSG_ID <- NA_character_
  out$ENSG_ID[is_human_protein] <- unname(ensg_lookup[entrez[is_human_protein]])

  m <- match(out$ENSG_ID, uh$ensg_id)
  out$Uhlen_description <- uh$description[m]
  out$Uhlen_display_name <- uh$display_name[m]
  out$enriched_tissue <- uh$enriched_tissue[m]

  out$tissue_annotation_status <- ifelse(
    !is_human_protein, "non_human",
    ifelse(is.na(out$ENSG_ID), "no_ensg_mapping",
           ifelse(is.na(out$enriched_tissue), "not_tissue_enriched", "annotated"))
  )

  out
}

# Keep annotation rows in the same order as the analysis-ready SeqId columns.
annotation_for_seqids <- function(annot, seqids) {
  idx <- match(seqids, annot$SeqId)
  out <- annot[idx, , drop = FALSE]
  if (anyNA(idx)) {
    missing <- seqids[is.na(idx)]
    stop("No annotation found for SeqId(s): ",
         paste(utils::head(missing, 10), collapse = ", "))
  }
  out
}

annotation_coverage <- function(annot) {
  data.frame(
    group = c("all_analytes", "human_proteins", "human_with_ensg",
              "human_with_tissue", "human_not_tissue_enriched", "human_no_ensg"),
    n = c(
      nrow(annot),
      sum(annot$Organism == "Human" & annot$Type == "Protein", na.rm = TRUE),
      sum(!is.na(annot$ENSG_ID), na.rm = TRUE),
      sum(annot$tissue_annotation_status == "annotated", na.rm = TRUE),
      sum(annot$tissue_annotation_status == "not_tissue_enriched", na.rm = TRUE),
      sum(annot$tissue_annotation_status == "no_ensg_mapping", na.rm = TRUE)
    ),
    stringsAsFactors = FALSE
  )
}
