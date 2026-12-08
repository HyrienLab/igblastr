
test_that("compute_gene_*_cols()", {
    query <- system.file(package="igblastr", "extdata",
                         "BCR", "light_sequences.fasta")
    query <- head(readDNAStringSet(query), n=10L)
    use_germline_db("_OGRDB.human.IGH+IGK+IGL.202605")

    ## --- No C-region db ---

    use_c_region_db("")
    AIRR_df1 <- igblastn(query)

    gene_cols1a <- compute_gene_segment_cols(AIRR_df1)
    expect_true(is.data.frame(gene_cols1a))
    expect_identical(nrow(gene_cols1a), nrow(AIRR_df1))
    expect_identical(colnames(gene_cols1a),
                     paste0(c("v", "d", "j"), "_gene_segment"))
    expect_true(all(sapply(gene_cols1a, is.character)))
    expect_identical(gene_cols1a[1L, "v_gene_segment"], "IGKV1-12,IGKV1D-12")
    expect_identical(compute_gene_segment_cols(as.data.frame(AIRR_df1)),
                     gene_cols1a)

    gene_cols1b <- compute_gene_family_cols(AIRR_df1)
    expect_true(is.data.frame(gene_cols1b))
    expect_identical(nrow(gene_cols1b), nrow(AIRR_df1))
    expect_identical(colnames(gene_cols1b),
                     paste0(c("v", "d", "j"), "_gene_family"))
    expect_true(all(sapply(gene_cols1b, is.character)))
    expect_identical(gene_cols1b[1L, "v_gene_family"], "IGKV1,IGKV1D")
    expect_identical(compute_gene_family_cols(as.data.frame(AIRR_df1)),
                     gene_cols1b)

    ## --- With a C-region db ---

    use_c_region_db("_IMGT.human.IGH+IGK+IGL.202605")
    AIRR_df2 <- igblastn(query)

    gene_cols2a <- compute_gene_segment_cols(AIRR_df2)
    expect_true(is.data.frame(gene_cols2a))
    expect_identical(nrow(gene_cols2a), nrow(AIRR_df2))
    expect_identical(colnames(gene_cols2a),
                     paste0(c("v", "d", "j", "c"), "_gene_segment"))
    expect_true(all(sapply(gene_cols2a, is.character)))
    expect_identical(gene_cols2a,
                     cbind(gene_cols1a,
                           c_gene_segment=gene_cols2a$c_gene_segment))
    expect_identical(gene_cols2a$c_gene_segment,
                     c(rep("IGKC", 6), rep("IGLC2,IGLC2A", 2), "IGLC1", "IGKC"))
    expect_identical(compute_gene_segment_cols(as.data.frame(AIRR_df2)),
                     gene_cols2a)

    gene_cols2b <- compute_gene_family_cols(AIRR_df2)
    expect_true(is.data.frame(gene_cols2b))
    expect_identical(nrow(gene_cols2b), nrow(AIRR_df2))
    expect_identical(colnames(gene_cols2b),
                     paste0(c("v", "d", "j", "c"), "_gene_family"))
    expect_true(all(sapply(gene_cols2b, is.character)))
    expect_identical(gene_cols2b,
                     cbind(gene_cols1b,
                           c_gene_family=gene_cols2b$c_gene_family))
    expect_identical(compute_gene_family_cols(as.data.frame(AIRR_df2)),
                     gene_cols2b)

    ## --- Edge cases ---

    AIRR_df00 <- AIRR_df1[1:7]  # no "*_call" columns!

    gene_cols <- compute_gene_segment_cols(AIRR_df00)
    expect_true(is.data.frame(gene_cols))
    expect_identical(dim(gene_cols), c(nrow(AIRR_df00), 0L))
    expect_identical(compute_gene_segment_cols(as.data.frame(AIRR_df00)),
                     gene_cols)

    expect_identical(compute_gene_family_cols(AIRR_df00), gene_cols)
    expect_identical(compute_gene_family_cols(as.data.frame(AIRR_df00)),
                     gene_cols)
})

test_that("add_gene_cols()", {
    query <- system.file(package="igblastr", "extdata",
                         "BCR", "light_sequences.fasta")
    query <- head(readDNAStringSet(query), n=10L)
    use_germline_db("_OGRDB.human.IGH+IGK+IGL.202605")

    for (c_region_db_name in c("", "_IMGT.human.IGH+IGK+IGL.202605")) {
        use_c_region_db(c_region_db_name)
        AIRR_df0 <- igblastn(query)
        AIRR_df00 <- AIRR_df0[1:7]  # no "*_call" columns!

        ## Note that 'AIRR_df0' is a tibble so we must use dplyr::bind_cols()
        ## instead of cbind() below to bind it with the gene columns.

        ## --- Add gene segment columns ---
        expect_identical(add_gene_cols(AIRR_df00), AIRR_df00)
        AIRR_df <- add_gene_cols(AIRR_df0)
        expect_true(is_tibble(AIRR_df))
        gene_cols <- compute_gene_segment_cols(AIRR_df0)
        expect_identical(AIRR_df, dplyr::bind_cols(AIRR_df0, gene_cols))
        expect_error2(add_gene_cols(AIRR_df, col.group="segment"),
                      "already present")

        ## --- Add gene family columns ---
        expect_identical(add_gene_cols(AIRR_df00, col.group="family"),
                         AIRR_df00)
        AIRR_df <- add_gene_cols(AIRR_df0, col.group="family")
        expect_true(is_tibble(AIRR_df))
        gene_cols <- compute_gene_family_cols(AIRR_df0)
        expect_identical(AIRR_df, dplyr::bind_cols(AIRR_df0, gene_cols))
        expect_error2(add_gene_cols(AIRR_df, col.group="family"),
                      "already present")

        ## --- Add gene segment and gene family columns ---
        expect_identical(add_gene_cols(AIRR_df00, col.group="both"), AIRR_df00)
        AIRR_df <- add_gene_cols(AIRR_df0, col.group="both")
        expect_true(is_tibble(AIRR_df))
        gene_cols <- cbind(compute_gene_segment_cols(AIRR_df0),
                           compute_gene_family_cols(AIRR_df0))
        expect_identical(AIRR_df, dplyr::bind_cols(AIRR_df0, gene_cols))
        expect_error2(add_gene_cols(AIRR_df, col.group="segment"),
                      "already present")
        expect_error2(add_gene_cols(AIRR_df, col.group="family"),
                      "already present")
        expect_identical(
            add_gene_cols(add_gene_cols(AIRR_df0), col.group="family"),
            AIRR_df
        )
    }
})

