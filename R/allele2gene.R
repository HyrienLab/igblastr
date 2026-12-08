### =========================================================================
### allele2gene()
### -------------------------------------------------------------------------
###


### allele2genesegment() and allele2genefamily() both assume that allele
### names are of the form <gene-family>-<gene-number>*<allele-number>, e.g.
### IGHD3-16*03.

.apply_to_allele_names <- function(allele_names, FUN)
{
    if (!is.character(allele_names))
        stop(wmsg("'allele_names' must be a character vector"))
    na_idx <- which(is.na(allele_names))
    allele_list <- CharacterList(strsplit(allele_names, ",", fixed=TRUE))
    gene_list <- relist(FUN(unlist(allele_list)), allele_list)
    ans <- unstrsplit(unique(gene_list), sep=",")
    ans[na_idx] <- NA_character_  # propagate NAs
    ans
}

allele2genesegment <- function(allele_names)
{
    FUN <- function(x) sub("\\*.*$", "", x)
    .apply_to_allele_names(allele_names, FUN)
}

allele2genefamily <- function(allele_names)
{
    ## Extract longest prefix made of uppercase latters or digits.
    FUN <- function(x) sub("^([A-Za-z0-9]*)(.*)$", "\\1", x)
    .apply_to_allele_names(allele_names, FUN)
}

### An alias for allele2genesegment().
allele2gene <- allele2genesegment

