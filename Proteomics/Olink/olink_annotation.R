# olink_annotation.R - analyte annotation (OlinkID/UniProt) plus organ-of-origin
# via the Uhlen tissue-enriched table.
#
# Inputs are vendored under Code/pipeline/annotations/ so the pipeline runs in
# one shot. Regenerate them with annotations/build_annotation_inputs.R.

clean_ensg <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- sub("\\..*$", "", x)
  x[!nzchar(x)] <- NA_character_
  x
}

clean_uniprot <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- sub("-[0-9]+$", "", x) # drop isoform suffix
  x[!nzchar(x)] <- NA_character_
  x
}

split_uniprot_tokens <- function(x) {
  x <- clean_uniprot(x)
  if (is.na(x)) return(character(0))
  toks <- unlist(strsplit(x, "[_,;[:space:]]+", perl = TRUE))
  toks <- clean_uniprot(toks)
  toks <- toks[!is.na(toks) & nzchar(toks)]
  # Drop Olink control/extension tokens
  toks <- toks[!grepl("^(EXT|INC|AMP)[0-9]*$", toks)]
  unique(toks)
}

load_olink_annotation_inputs <- function(annotations_dir) {
  uh_path <- file.path(annotations_dir, "uhlen_s2_tissue_enriched.csv")
  u2e_path <- file.path(annotations_dir, "uniprot_to_ensembl.csv")
  if (!file.exists(uh_path)) {
    stop("Missing annotation file: ", uh_path,
         "\nRun: Rscript Code/pipeline/annotations/build_annotation_inputs.R")
  }
  if (!file.exists(u2e_path)) {
    stop("Missing annotation file: ", u2e_path,
         "\nRun: Rscript Code/pipeline/annotations/build_annotation_inputs.R")
  }
  uh <- utils::read.csv(uh_path, stringsAsFactors = FALSE, check.names = FALSE)
  u2e <- utils::read.csv(u2e_path, stringsAsFactors = FALSE, check.names = FALSE)

  need <- c("ensg_id", "description", "display_name", "enriched_tissue")
  missing <- setdiff(need, names(uh))
  if (length(missing) > 0) {
    stop("Uhlen annotation is missing column(s): ", paste(missing, collapse = ", "))
  }
  if (!all(c("UNIPROT", "ENSEMBL") %in% names(u2e))) {
    stop("uniprot_to_ensembl.csv must have columns UNIPROT and ENSEMBL")
  }

  uh$ensg_id <- clean_ensg(uh$ensg_id)
  uh <- uh[!is.na(uh$ensg_id) & !duplicated(uh$ensg_id), , drop = FALSE]

  u2e$UNIPROT <- clean_uniprot(u2e$UNIPROT)
  u2e$ENSEMBL <- clean_ensg(u2e$ENSEMBL)
  u2e <- u2e[!is.na(u2e$UNIPROT) & !is.na(u2e$ENSEMBL), , drop = FALSE]
  u2e <- u2e[!duplicated(u2e[, c("UNIPROT", "ENSEMBL")]), , drop = FALSE]

  # UniProt -> character vector of ENSGs (deterministic order)
  ensg_by_uniprot <- split(u2e$ENSEMBL, u2e$UNIPROT)
  ensg_by_uniprot <- lapply(ensg_by_uniprot, function(x) unique(x[!is.na(x) & nzchar(x)]))

  list(uhlen = uh, ensg_by_uniprot = ensg_by_uniprot)
}

build_olink_annotation <- function(meta_df, annotations_dir) {
  inp <- load_olink_annotation_inputs(annotations_dir)
  uh <- inp$uhlen
  ensg_by_uniprot <- inp$ensg_by_uniprot

  if (!"UniProt" %in% names(meta_df)) {
    stop("Cannot annotate Olink metadata: 'UniProt' column not found")
  }
  if (!"OlinkID" %in% names(meta_df)) {
    stop("Cannot annotate Olink metadata: 'OlinkID' column not found")
  }

  out <- as.data.frame(meta_df, stringsAsFactors = FALSE, check.names = FALSE)

  n <- nrow(out)
  ensg_ids <- rep(NA_character_, n)
  uh_desc <- rep(NA_character_, n)
  uh_name <- rep(NA_character_, n)
  enriched <- rep(NA_character_, n)
  status <- rep("control_or_missing_uniprot", n)

  for (i in seq_len(n)) {
    toks <- split_uniprot_tokens(out$UniProt[i])
    if (length(toks) == 0) {
      status[i] <- "control_or_missing_uniprot"
      next
    }

    mapped <- unique(unlist(ensg_by_uniprot[toks], use.names = FALSE))
    mapped <- mapped[!is.na(mapped) & nzchar(mapped)]

    if (length(mapped) == 0) {
      status[i] <- "no_ensg_mapping"
      next
    }

    ensg_ids[i] <- paste(mapped, collapse = "|")

    m <- match(mapped, uh$ensg_id)
    m <- m[!is.na(m)]
    if (length(m) == 0) {
      status[i] <- "not_tissue_enriched"
      next
    }

    uh_rows <- uh[m, , drop = FALSE]
    # Keep deterministic order of first appearance across mapped ENSGs
    tissues <- unique(as.character(uh_rows$enriched_tissue))
    tissues <- tissues[!is.na(tissues) & nzchar(tissues)]

    descs <- unique(as.character(uh_rows$description))
    descs <- descs[!is.na(descs) & nzchar(descs)]
    names_uh <- unique(as.character(uh_rows$display_name))
    names_uh <- names_uh[!is.na(names_uh) & nzchar(names_uh)]

    uh_desc[i] <- if (length(descs) > 0) paste(descs, collapse = "|") else NA_character_
    uh_name[i] <- if (length(names_uh) > 0) paste(names_uh, collapse = "|") else NA_character_
    enriched[i] <- if (length(tissues) > 0) paste(tissues, collapse = "|") else NA_character_

    status[i] <- if (!is.na(enriched[i]) && nzchar(enriched[i])) "annotated" else "not_tissue_enriched"
  }

  out$ENSG_ID <- ensg_ids
  out$Uhlen_description <- uh_desc
  out$Uhlen_display_name <- uh_name
  out$enriched_tissue <- enriched
  out$tissue_annotation_status <- status
  out
}

annotation_coverage <- function(annot) {
  data.frame(
    group = c(
      "all_analytes",
      "with_uniprot",
      "with_ensg_mapping",
      "annotated_tissue_enriched",
      "not_tissue_enriched",
      "no_ensg_mapping",
      "control_or_missing_uniprot"
    ),
    n = c(
      nrow(annot),
      sum(annot$tissue_annotation_status != "control_or_missing_uniprot", na.rm = TRUE),
      sum(!is.na(annot$ENSG_ID) & nzchar(annot$ENSG_ID), na.rm = TRUE),
      sum(annot$tissue_annotation_status == "annotated", na.rm = TRUE),
      sum(annot$tissue_annotation_status == "not_tissue_enriched", na.rm = TRUE),
      sum(annot$tissue_annotation_status == "no_ensg_mapping", na.rm = TRUE),
      sum(annot$tissue_annotation_status == "control_or_missing_uniprot", na.rm = TRUE)
    ),
    stringsAsFactors = FALSE
  )
}
