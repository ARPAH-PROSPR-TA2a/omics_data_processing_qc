# somascan_io.R - ADAT loading, assay-version detection, phenotype ingest,
# sex recoding, exclusions, and metadata attachment.

require_pkg <- function(pkg, what = pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("R package '", pkg, "' is required (", what, "). Install it first.")
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# ADAT
# ---------------------------------------------------------------------------
read_somascan_adat <- function(path) {
  require_pkg("SomaDataIO", "reading .adat files")
  if (is.null(path) || !nzchar(as.character(path))) {
    stop("config$adat_file is required")
  }
  if (!file.exists(path)) stop("ADAT file not found: ", path)
  adat <- SomaDataIO::read_adat(path)
  if (!inherits(adat, "soma_adat")) {
    stop("File did not parse as a soma_adat: ", path)
  }
  adat
}

# Normalize a string to one of v4 / v4.1 / v5, or NA.
normalize_assay_version <- function(x) {
  if (is.null(x) || length(x) == 0 || all(is.na(x))) return(NA_character_)
  s <- tolower(paste(as.character(x), collapse = " "))
  m <- regmatches(s, regexpr("v4\\.1|v5|v4(?![.0-9])", s, perl = TRUE))
  if (length(m) == 0) return(NA_character_)
  m[[1]]
}

# Assay version from Header.Meta, then Title, then filename.
detect_assay_version <- function(adat, adat_file = NULL) {
  accepted <- c("v4", "v4.1", "v5")
  raw <- NA_character_
  source <- NA_character_

  hm <- attr(adat, "Header.Meta")
  if (!is.null(hm) && !is.null(hm$HEADER) && !is.null(hm$HEADER$AssayVersion)) {
    raw <- as.character(hm$HEADER$AssayVersion)
    source <- "Header.Meta$HEADER$AssayVersion"
  }
  if (is.na(raw) || !nzchar(raw)) {
    if (!is.null(hm) && !is.null(hm$HEADER) && !is.null(hm$HEADER$Title)) {
      raw <- as.character(hm$HEADER$Title)
      source <- "Header.Meta$HEADER$Title"
    }
  }

  version <- normalize_assay_version(raw)
  if (is.na(version) && !is.null(adat_file) && nzchar(adat_file)) {
    version <- normalize_assay_version(basename(adat_file))
    if (!is.na(version)) source <- "filename"
  }

  list(
    version = version,
    raw = raw,
    source = source,
    supported = !is.na(version) && version %in% accepted,
    accepted = accepted
  )
}

analyte_info <- function(adat) {
  require_pkg("SomaDataIO", "reading analyte metadata")
  ai <- as.data.frame(SomaDataIO::getAnalyteInfo(adat), stringsAsFactors = FALSE)
  need <- c("SeqId", "AptName", "Organism", "Type")
  missing <- setdiff(need, names(ai))
  if (length(missing) > 0) {
    stop("Analyte metadata is missing required columns: ", paste(missing, collapse = ", "))
  }
  ai
}

# TRUE/FALSE when ReportConfig is available, NA when the header does not say.
# OrganAge expects raw ANML-normalized RFU (an anmlSMP step in the ADAT header).
detect_anml_normalized <- function(adat) {
  hm <- attr(adat, "Header.Meta")
  rc <- NULL
  if (!is.null(hm) && !is.null(hm$HEADER)) rc <- hm$HEADER$ReportConfig
  if (is.null(rc) || length(rc) == 0) return(NA)
  any(grepl("anmlSMP", as.character(rc)))
}

# ---------------------------------------------------------------------------
# Phenotype
# ---------------------------------------------------------------------------
read_pheno_table <- function(path) {
  if (is.null(path) || !nzchar(path)) stop("pheno_file is NULL or empty")
  if (!file.exists(path)) stop("Phenotype file not found: ", path)
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else if (ext %in% c("tsv", "txt")) {
    utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else if (ext %in% c("xlsx", "xls")) {
    require_pkg("readxl", "reading Excel phenotype files")
    as.data.frame(readxl::read_excel(path))
  } else {
    stop("Unsupported phenotype file extension '", ext, "'. Use csv/tsv/xlsx.")
  }
}

# Map female codes -> 1, male codes -> 0, NA/blank -> NA. Anything else errors.
recode_sex <- function(x, female_codes, male_codes) {
  xc <- tolower(trimws(as.character(x)))
  fc <- tolower(trimws(as.character(female_codes)))
  mc <- tolower(trimws(as.character(male_codes)))
  if (length(fc) == 0) stop("config$phenotype$female_codes is empty")
  if (length(mc) == 0) stop("config$phenotype$male_codes is empty")

  out <- rep(NA_integer_, length(xc))
  amb <- xc %in% fc & xc %in% mc
  if (any(amb)) {
    stop("Sex code(s) listed in both female_codes and male_codes: ",
         paste(unique(x[amb]), collapse = ", "))
  }
  out[xc %in% fc] <- 1L
  out[xc %in% mc] <- 0L

  unmapped <- !is.na(xc) & nzchar(xc) & !(xc %in% c(fc, mc))
  if (any(unmapped)) {
    stop("Unmapped sex value(s): ", paste(unique(x[unmapped]), collapse = ", "),
         ". Add them to female_codes or male_codes in config$phenotype.")
  }
  out
}

# Build a standardized phenotype table: SampleId, Age, Sex_raw, Sex_F.
# If pheno_file is NULL, Age/Sex are read from the ADAT columns named in config.
resolve_phenotype <- function(dat, config) {
  ph <- config$phenotype %||% list()
  sid <- config$sample_id_col

  # Configured replicate columns are resolved from the phenotype table (or, when
  # pheno_file is NULL, from the ADAT). They are carried through resolve_phenotype
  # so attach_phenotype() can put the phenotype values onto the working data.
  rep_cols <- c(ph$replicate_subject_col, ph$replicate_time_col)
  rep_cols <- unique(as.character(
    rep_cols[!is.na(rep_cols) & nzchar(as.character(rep_cols))]
  ))

  if (is.null(ph$pheno_file) || !nzchar(as.character(ph$pheno_file))) {
    age_col <- ph$pheno_age_col %||% "Age"
    sex_col <- ph$pheno_sex_col %||% "Sex"
    if (!age_col %in% names(dat)) {
      stop("ADAT has no Age column '", age_col, "'. Set config$phenotype$pheno_file")
    }
    if (!sex_col %in% names(dat)) {
      stop("ADAT has no Sex column '", sex_col, "'. Set config$phenotype$pheno_file")
    }
    out <- data.frame(
      SampleId = as.character(dat[[sid]]),
      Age = suppressWarnings(as.numeric(dat[[age_col]])),
      Sex_raw = dat[[sex_col]],
      stringsAsFactors = FALSE
    )
    missing_rep <- setdiff(rep_cols, names(dat))
    if (length(missing_rep) > 0) {
      stop("Replicate column(s) not found in the ADAT (pheno_file is NULL): ",
           paste(missing_rep, collapse = ", "))
    }
    for (col in rep_cols) out[[col]] <- dat[[col]]
  } else {
    p_raw <- read_pheno_table(ph$pheno_file)
    id_col <- ph$pheno_id_col %||% "sample_id"
    age_col <- ph$pheno_age_col %||% "Age"
    sex_col <- ph$pheno_sex_col %||% "Sex"
    missing <- setdiff(c(id_col, age_col, sex_col), names(p_raw))
    if (length(missing) > 0) {
      stop("Phenotype file is missing column(s): ", paste(missing, collapse = ", "))
    }
    # Configured replicate columns are phenotype columns, not ADAT columns.
    # Validate them here so a misconfiguration fails with a clear message.
    missing_rep <- setdiff(rep_cols, names(p_raw))
    if (length(missing_rep) > 0) {
      stop("Phenotype file is missing configured replicate column(s): ",
           paste(missing_rep, collapse = ", "),
           ". Check config$phenotype$replicate_subject_col / replicate_time_col.")
    }
    p <- data.frame(
      SampleId = as.character(p_raw[[id_col]]),
      Age = suppressWarnings(as.numeric(p_raw[[age_col]])),
      Sex_raw = p_raw[[sex_col]],
      stringsAsFactors = FALSE
    )
    for (col in rep_cols) p[[col]] <- p_raw[[col]]
    # Restrict to IDs we actually need before checking uniqueness: phenotype
    # files sometimes also list Buffer/QC rows that reuse placeholder IDs.
    needed_ids <- unique(as.character(dat[[sid]][sample_rows(dat, config)]))
    p <- p[p$SampleId %in% needed_ids, , drop = FALSE]
    if (anyDuplicated(p$SampleId)) {
      stop("Phenotype file has duplicated sample IDs in '", id_col, "'.")
    }

    base_ids <- as.character(dat[[sid]])
    idx <- match(base_ids, p$SampleId)
    out <- data.frame(
      SampleId = base_ids,
      Age = p$Age[idx],
      Sex_raw = p$Sex_raw[idx],
      stringsAsFactors = FALSE
    )
    for (col in rep_cols) out[[col]] <- p[[col]][idx]
    not_found <- sum(!(needed_ids %in% p$SampleId))
    if (not_found > 0) {
      warning(not_found, " ADAT sample ID(s) not found in the phenotype file; Age/Sex will be NA.")
    }
  }

  out$Sex_F <- recode_sex(
    out$Sex_raw,
    ph$female_codes %||% c("F", "Female", "1"),
    ph$male_codes %||% c("M", "Male", "0")
  )
  out
}

# Attach Age/Sex_F plus the configured replicate columns onto the working data.
# Replicate columns always come from the phenotype table (when one is used), so
# the phenotype names/values dictate replicate grouping rather than any
# same-named column that happens to exist in the ADAT.
attach_phenotype <- function(dat, pheno, config) {
  sid <- config$sample_id_col
  idx <- match(as.character(dat[[sid]]), pheno$SampleId)
  dat$Age <- pheno$Age[idx]
  dat$Sex_F <- pheno$Sex_F[idx]
  if (!"Sex" %in% names(dat)) dat$Sex <- pheno$Sex_raw[idx]

  ph <- config$phenotype %||% list()
  rep_cols <- c(ph$replicate_subject_col, ph$replicate_time_col)
  rep_cols <- unique(as.character(
    rep_cols[!is.na(rep_cols) & nzchar(as.character(rep_cols))]
  ))
  for (col in intersect(rep_cols, names(pheno))) {
    dat[[col]] <- pheno[[col]][idx]
  }
  dat
}

# ---------------------------------------------------------------------------
# Exclusions
# ---------------------------------------------------------------------------
apply_exclusions <- function(dat, config) {
  ids <- character(0)
  if (length(config$exclude_samples) > 0) {
    ids <- c(ids, as.character(config$exclude_samples))
  }
  f <- config$exclude_samples_file
  if (!is.null(f) && length(f) == 1 && nzchar(as.character(f))) {
    if (!file.exists(f)) stop("exclude_samples_file not found: ", f)
    x <- trimws(readLines(f, warn = FALSE))
    x <- x[nzchar(x) & !grepl("^#", x)]
    ids <- c(ids, x)
  }
  ids <- unique(ids[nzchar(ids)])
  sid <- config$sample_id_col

  present <- ids[ids %in% as.character(dat[[sid]])]
  not_found <- setdiff(ids, present)
  keep <- !(as.character(dat[[sid]]) %in% ids)
  dat2 <- dat[keep, , drop = FALSE]

  list(dat = dat2, excluded = present, not_found = not_found, requested = ids)
}

# ---------------------------------------------------------------------------
# Convenience
# ---------------------------------------------------------------------------
sample_rows <- function(dat, config) {
  st <- config$sample_type_col
  sv <- config$sample_type_value
  if (!st %in% names(dat)) stop("Sample-type column not found: ", st)
  which(dat[[st]] == sv)
}

assert_columns <- function(dat, cols, where = "data") {
  missing <- setdiff(cols, names(dat))
  if (length(missing) > 0) {
    stop(where, " is missing required column(s): ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}
