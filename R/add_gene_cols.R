### =========================================================================
### add_gene_cols()
### -------------------------------------------------------------------------


### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### compute_gene_segment_cols()
### compute_gene_family_cols()

### 'col_group' not a user-supplied argument.
.compute_gene_cols <- function(AIRR_df, col_group)
{
    if (!is.data.frame(AIRR_df))
        stop(wmsg("'AIRR_df' must be data.frame or tibble ",
                  "as returned by igblastn()"))
    stopifnot(isSingleString(col_group))
    FUN <- switch(col_group, segment=allele2genesegment,
                             family =allele2genefamily,
                             stop(wmsg("invalid 'col_group'")))
    all_region_types <- tolower(VDJC_REGION_TYPES)
    in_colnames  <- paste0(all_region_types, "_call")
    out_colnames <- paste0(all_region_types, "_gene_", col_group)
    idx <- which(in_colnames %in% colnames(AIRR_df))
    if (length(idx) == 0L)
        return(data.frame(row.names=seq_len(nrow(AIRR_df))))
    in_colnames  <- in_colnames[idx]
    out_colnames <- out_colnames[idx]
    gene_cols <- lapply(in_colnames,
        function(in_colname) {
            in_col <- AIRR_df[ , in_colname]
            if (is_tibble(in_col))
                in_col <- in_col[[1L]]
            FUN(in_col)
        })
    as.data.frame(setNames(gene_cols, out_colnames))
}

### Both functions return a data.frame where the rows are aligned with
### the rows in 'AIRR_df' (which can be either a data.frame or a tibble).

compute_gene_segment_cols <- function(AIRR_df)
    .compute_gene_cols(AIRR_df, col_group="segment")

compute_gene_family_cols <- function(AIRR_df)
    .compute_gene_cols(AIRR_df, col_group="family")


### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### add_gene_cols()
###

VALID_GENE_COL_GROUPS <- c("segment", "family", "both")

### 'col.group' is a user-supplied argument.
.expand_col.group <- function(col.group)
{
    if (!isSingleString(col.group))
        stop(wmsg("'col.group' must be a single string"))
    if (!(col.group %in% VALID_GENE_COL_GROUPS)) {
        in1string <- paste0("\"", VALID_GENE_COL_GROUPS, "\"", collapse=", ")
        stop(wmsg("Invalid 'col.group'. Must be one of: ", in1string))
    }
    if (col.group == "both")
        return(c("segment", "family"))
    col.group
}

.stop_on_gene_cols_already_present <- function(already_present)
{
    in1string <- paste(already_present, collapse=", ")
    stop(wmsg("The following \"gene columns\" are already present ",
              "in 'AIRR_df': ", in1string, "."),
         "\n  ",
         wmsg("--> Not adding them again."))
}

### Requires dplyr if 'AIRR_df' is a tibble!
add_gene_cols <- function(AIRR_df, col.group="segment")
{
    if (!is.data.frame(AIRR_df))
        stop(wmsg("'AIRR_df' must be data.frame or tibble ",
                  "as returned by igblastn()"))
    if (is_tibble(AIRR_df)) {
        if (!requireNamespace("dplyr", quietly=TRUE))
            stop("dplyr is required when the input is a tibble")
        cbind <- dplyr::bind_cols
    }
    col_groups <- .expand_col.group(col.group)
    gene_cols <- NULL
    cbind2 <- function(x, y) if (is.null(x)) y else cbind(x, y)
    if ("segment" %in% col_groups)
        gene_cols <- cbind2(gene_cols, compute_gene_segment_cols(AIRR_df))
    if ("family" %in% col_groups)
        gene_cols <- cbind2(gene_cols, compute_gene_family_cols(AIRR_df))
    already_present <- intersect(colnames(gene_cols), colnames(AIRR_df))
    if (length(already_present) != 0L)
        .stop_on_gene_cols_already_present(already_present)
    cbind(AIRR_df, gene_cols)
}

