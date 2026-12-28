#' rebveal Seurat integration helpers
#'
#' Small helper functions to move cells between a Seurat object and rebveal.
#' Source this file directly; it is intentionally not a full R package.
#'
#' Usage:
#'   source("path/to/rebveal/R/rebveal_seurat.R")
#'   seu <- add_rebveal_calls(seu, "results/my_cohort/ebv_positive_cells.csv")
#'
#' Cell IDs. rebveal names a cell SAMPLE_BARCODE, where BARCODE is the bare
#' sequence with no "-1" GEM-well suffix. Seurat usually keeps the suffix
#' ("AAACCTGAGAAACCAT-1") and may or may not carry a sample prefix. Both
#' helpers below reconcile the two spellings, and both stop with examples from
#' each side when nothing lines up, because a join that silently matches
#' nothing looks exactly like a sample with no EBV+ cells.

# Bare barcode inside a cell name: the first run of >= 12 bases.
.rebveal_bare_barcode <- function(cells) {
    hit <- regexpr("[ACGTN]{12,}", cells)
    out <- rep(NA_character_, length(cells))
    out[hit > 0] <- regmatches(cells, hit)
    out
}

# Read either rebveal output, skipping the "#" header block of the answer file,
# and return one frame with the same columns whichever file was given.
.rebveal_read_calls <- function(path) {
    lines <- readLines(path, warn = FALSE)
    body <- which(!startsWith(lines, "#"))
    if (length(body) == 0) {
        stop(sprintf("%s has no header row", path))
    }
    raw <- utils::read.csv(text = paste(lines[body[1]:length(lines)], collapse = "\n"),
                           stringsAsFactors = FALSE, check.names = FALSE,
                           colClasses = "character")
    cols <- colnames(raw)
    pick <- function(name) {
        if (name %in% cols) raw[[name]] else rep(NA_character_, nrow(raw))
    }

    if ("call" %in% cols) {
        # ebv_positive_cells.csv, the answer file: one row per candidate.
        needed <- c("sample", "barcode", "call")
        fdr <- pick("fdr")
        level <- raw[["call"]]
    } else if (all(c("sample", "barcode") %in% cols)) {
        # positive_cells.csv from the standard caller: every row is a call.
        needed <- c("sample", "barcode", "tier", "confidence")
        fdr <- pick("fdr_combined")
        level <- rep("high", nrow(raw))
    } else if ("cell" %in% cols) {
        # positive_cells.csv from a hybridisation-capture library.
        needed <- c("cell", "confidence")
        fdr <- pick("fdr")
        level <- rep("high", nrow(raw))
    } else {
        stop(sprintf(paste0(
            "%s is not a rebveal call table: expected the columns of ",
            "ebv_positive_cells.csv (cell_id, sample, barcode, call, ...) or ",
            "of positive_cells.csv (sample, barcode, tier, ...). Found: %s"),
            path, paste(cols, collapse = ", ")))
    }
    missing <- setdiff(needed, cols)
    if (length(missing) > 0) {
        stop(sprintf("%s is missing required columns: %s",
                     path, paste(missing, collapse = ", ")))
    }

    cell_id <- if ("cell" %in% cols && !"sample" %in% cols) {
        raw[["cell"]]
    } else {
        paste0(raw[["sample"]], "_", raw[["barcode"]])
    }
    data.frame(
        cell_id = cell_id,
        sample = pick("sample"),
        barcode = pick("barcode"),
        call = level,
        latency = pick("latency_program"),
        confidence = pick("confidence"),
        fdr = suppressWarnings(as.numeric(fdr)),
        tier = pick("tier"),
        stability = pick("stability"),
        stringsAsFactors = FALSE
    )
}

#' Add rebveal calls to a Seurat object.
#'
#' Reads `ebv_positive_cells.csv` (the answer file, recommended) or
#' `positive_cells.csv`. The answer file lists every candidate with a `call`
#' of "high", "filtered", "eber_candidate" or "evidence_only"; only "high" is
#' an EBV+ call. An "eber_candidate" is an untested B cell holding EBER below
#' the calling floor: unconfirmed, and `rebveal_call` is FALSE for it.
#' `positive_cells.csv` lists called cells only.
#'
#' @param seurat_obj A Seurat object.
#' @param calls_csv Path to `ebv_positive_cells.csv` or `positive_cells.csv`.
#' @param sample_col Metadata column holding the rebveal sample name of each
#'   cell. Needed when cell names carry no sample prefix and the calls cover
#'   more than one sample. Default NULL: cell names are matched as
#'   SAMPLE_BARCODE, or as the bare barcode when the calls cover one sample.
#'   A trailing "-1" on the Seurat side is ignored either way.
#' @param cell_id_fn Optional function taking (sample, barcode) and returning
#'   the exact cell name used in your Seurat object. Overrides the matching
#'   described above.
#' @return The Seurat object with new metadata columns: `rebveal_call`
#'   (logical, TRUE for a "high" call), `rebveal_call_level` ("high",
#'   "filtered", "eber_candidate", "evidence_only", or NA for a cell rebveal
#'   did not list),
#'   `rebveal_latency` (NA unless called), `rebveal_confidence`,
#'   `rebveal_fdr`, `rebveal_tier`, `rebveal_stability`. Columns the given
#'   file does not carry are NA. A cell without a call is not thereby
#'   EBV-negative; it is a cell rebveal found no call for.
#' @examples
#' \dontrun{
#' seu <- add_rebveal_calls(seu, "results/cohort/ebv_positive_cells.csv")
#' DimPlot(seu, group.by = "rebveal_call_level")
#' table(seu$rebveal_latency, useNA = "ifany")
#' }
#' @export
add_rebveal_calls <- function(seurat_obj,
                              calls_csv,
                              sample_col = NULL,
                              cell_id_fn = NULL) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
        stop("Seurat is required. Install with install.packages('Seurat').")
    }
    calls <- .rebveal_read_calls(calls_csv)
    cells <- colnames(seurat_obj)

    if (!is.null(cell_id_fn)) {
        seurat_ids <- cells
        call_ids <- as.character(mapply(cell_id_fn, calls$sample, calls$barcode))
    } else if (!is.null(sample_col)) {
        if (!sample_col %in% colnames(seurat_obj[[]])) {
            stop(sprintf("sample_col '%s' not found in Seurat metadata", sample_col))
        }
        seurat_ids <- paste0(as.character(seurat_obj[[]][[sample_col]]), "_",
                             .rebveal_bare_barcode(cells))
        call_ids <- calls$cell_id
    } else {
        seurat_ids <- sub("-[0-9]+$", "", cells)
        call_ids <- calls$cell_id
        one_sample <- length(unique(stats::na.omit(calls$sample))) == 1
        if (nrow(calls) > 0 && !any(seurat_ids %in% call_ids) && one_sample) {
            call_ids <- calls$barcode
        }
    }

    idx <- match(seurat_ids, call_ids)
    if (nrow(calls) > 0 && all(is.na(idx))) {
        stop(sprintf(paste0(
            "rebveal: none of the %d cells in %s match a cell in the Seurat ",
            "object, so nothing would be annotated.\n",
            "  Seurat cell names:  %s\n",
            "  rebveal cell IDs:   %s\n",
            "rebveal IDs are SAMPLE_BARCODE with no '-1' suffix. Pass ",
            "sample_col= (the metadata column holding the rebveal sample ",
            "name) or cell_id_fn= to say how your cells are named."),
            nrow(calls), calls_csv,
            paste(utils::head(cells, 3), collapse = ", "),
            paste(utils::head(calls$cell_id, 3), collapse = ", ")))
    }

    level <- calls$call[idx]
    high <- !is.na(level) & level == "high"
    seurat_obj$rebveal_call       <- high
    seurat_obj$rebveal_call_level <- level
    seurat_obj$rebveal_latency    <- ifelse(high, calls$latency[idx], NA_character_)
    seurat_obj$rebveal_confidence <- calls$confidence[idx]
    seurat_obj$rebveal_fdr        <- calls$fdr[idx]
    seurat_obj$rebveal_tier       <- calls$tier[idx]
    seurat_obj$rebveal_stability  <- calls$stability[idx]

    n_high <- sum(calls$call == "high")
    message(sprintf(
        "rebveal: %d of %d EBV+ calls matched a cell in the Seurat object (%d cells)",
        sum(high), n_high, length(cells)
    ))
    if (sum(high) < n_high) {
        message(sprintf(paste0(
            "rebveal: %d call(s) are on barcodes absent from the Seurat ",
            "object, for example cells removed by QC filtering."),
            n_high - sum(high)))
    }

    seurat_obj
}


#' Export ncount and metadata CSVs from a Seurat object in rebveal format.
#'
#' Writes a depth table (`sample,barcode,nCount_RNA`) and a cell-type table
#' (`cell,celltype,is_b_cell`) from an annotated Seurat object. Cells are
#' written the way rebveal names them: `cell` is SAMPLE_BARCODE and `barcode`
#' is the bare sequence, with no "-1" suffix. The values in `sample_col` must
#' therefore be the sample `name`s used in the rebveal config.
#'
#' Point `metadata:` in the rebveal config at the metadata file. (`rebveal run`
#' builds its own depth table; the ncount file is for `rebveal call`.)
#'
#' @param seurat_obj A Seurat object with metadata columns for sample + cell type.
#' @param out_dir Output directory (will be created).
#' @param cohort_name Cohort name used for output filenames.
#' @param sample_col Metadata column naming the sample (default: "orig.ident").
#' @param celltype_col Metadata column with cell type labels (default: "celltype").
#' @param bcell_regex Regex matching B-lineage labels, case-insensitive
#'   (default: "B[_ -]?cell|^B$|^B[ _.]|memory.B|naive.B|plasma", which
#'   covers Azimuth-style "B naive" / "B memory" / "Plasmablast"). Plasmacytoid
#'   dendritic cells are never counted as B lineage, whatever the regex.
#'   Check the B-cell count this function prints against your annotation.
#' @export
export_for_rebveal <- function(seurat_obj,
                               out_dir,
                               cohort_name,
                               sample_col = "orig.ident",
                               celltype_col = "celltype",
                               bcell_regex = "B[_ -]?cell|^B$|^B[ _.]|memory.B|naive.B|plasma") {
    meta <- seurat_obj[[]]
    for (col in c(sample_col, celltype_col, "nCount_RNA")) {
        if (!col %in% colnames(meta)) {
            stop(sprintf("column '%s' not found in Seurat metadata", col))
        }
    }

    samples <- as.character(meta[[sample_col]])
    cells <- rownames(meta)
    barcodes <- .rebveal_bare_barcode(cells)
    if (anyNA(barcodes)) {
        stop(sprintf(
            "could not find a cell barcode in %d cell name(s), for example: %s",
            sum(is.na(barcodes)),
            paste(utils::head(cells[is.na(barcodes)], 3), collapse = ", ")))
    }
    cell_ids <- paste0(samples, "_", barcodes)
    if (anyDuplicated(cell_ids) > 0) {
        dup <- cell_ids[duplicated(cell_ids)]
        stop(sprintf(paste0(
            "%d cell(s) share a sample and barcode, for example: %s. This is ",
            "what several libraries under one '%s' value look like. Use a ",
            "sample_col that is unique per library."),
            length(dup), paste(utils::head(dup, 3), collapse = ", "), sample_col))
    }

    ncount <- data.frame(
        sample = samples,
        barcode = barcodes,
        nCount_RNA = meta$nCount_RNA,
        stringsAsFactors = FALSE
    )

    celltype <- as.character(meta[[celltype_col]])
    is_b <- grepl(bcell_regex, celltype, ignore.case = TRUE) &
        !grepl("plasmacytoid|(^|[^a-z])pdc($|[^a-z])", celltype, ignore.case = TRUE)
    metadata <- data.frame(
        cell = cell_ids,
        celltype = celltype,
        is_b_cell = is_b,
        stringsAsFactors = FALSE
    )

    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    ncount_path   <- file.path(out_dir, paste0(cohort_name, "_ncount.csv"))
    metadata_path <- file.path(out_dir, paste0(cohort_name, "_metadata.csv"))
    utils::write.csv(ncount, ncount_path, row.names = FALSE)
    utils::write.csv(metadata, metadata_path, row.names = FALSE)

    message(sprintf(
        "rebveal: wrote %s (%d cells) and %s (%d B cells / %d total)",
        ncount_path, nrow(ncount),
        metadata_path, sum(is_b), nrow(metadata)
    ))
    message(sprintf(
        "rebveal: sample names written: %s. They must equal the sample `name`s in the rebveal config.",
        paste(utils::head(unique(samples), 5), collapse = ", ")
    ))

    invisible(list(ncount = ncount_path, metadata = metadata_path))
}
