\name{read_igblastn_AIRR_output}

\alias{read_igblastn_AIRR_output}

\title{igblastn output format 19 (AIRR format)}

\description{
  Read \code{igblastn} output format 19 (AIRR format). This is the
  output produced by \code{igblastn} when \code{outfmt} is set
  to \code{"AIRR"} or 19.

  This format is sometimes called "Rearrangement summary report" or
  simply "AIRR rearrangement tabular" format. See for example IgBLAST
  web interface at \url{https://www.ncbi.nlm.nih.gov/igblast/}.
}

\usage{
read_igblastn_AIRR_output(out, add.gene.cols=FALSE)
}

\arguments{
  \item{out}{
    The path to a file containing the output produced by \code{igblastn}
    when \code{outfmt} is set to \code{"AIRR"} or 19.
  }
  \item{add.gene.cols}{
    Must be \code{FALSE} (the default), \code{"segment"}, \code{"family"},
    or \code{TRUE}.

    If set to \code{"segment"}, \code{"family"}, or \code{TRUE}, then
    \code{\link{add_gene_cols}()} will be called internally to add "gene
    segment" and/or "gene family" columns to the returned data.frame.
    Note that when \code{add.gene.cols} is set to \code{TRUE} then
    \code{add_gene_cols()} will be called with \code{col.group="both"},
    resulting in both groups of columns ("gene segment" and "gene family")
    being added to the returned data.frame.
    See \code{?\link{add_gene_cols}} for more information.
  }
}

\value{
  A data.frame with 1 row per query sequence and many columns.

  The columns are standard "Rearrangement Schema" fields, which
  are defined and documented by the AIRR Community at
  \url{https://docs.airr-community.org/en/latest/datarep/rearrangements.html#fields}
}

\seealso{
  \itemize{
    \item The "Rearrangement Schema" at
          \url{https://docs.airr-community.org/en/latest/datarep/rearrangements.html}

    \item The \code{\link{igblastn}} function to run the \code{igblastn}
          \emph{standalone executable} included in IgBLAST from R. This
          is the main function in the \pkg{igblastr} package.

    \item \code{\link{add_gene_cols}} to add "gene segment" and/or "gene
          family" columns to IgBLAST output.

    \item \code{\link{read_igblastn_fmt7_output}} to read and parse
          \code{igblastn} output format 7.

    \item IgBLAST web interface at \url{https://www.ncbi.nlm.nih.gov/igblast/}.

    \item IgBLAST is described at
          \url{https://pubmed.ncbi.nlm.nih.gov/23671333/}.
  }
}

\examples{
## ---------------------------------------------------------------------
## Preliminary steps
## ---------------------------------------------------------------------

if (!has_igblast()) install_igblast()

query <- system.file(package="igblastr", "extdata",
                     "BCR", "light_sequences.fasta")
query <- head(readDNAStringSet(query), n=15L)

use_germline_db("_OGRDB.human.IGH+IGK+IGL.202605")
use_c_region_db("")  # no C-region

out <- tempfile()
igblastn(query, out=out)

## ---------------------------------------------------------------------
## read_igblastn_AIRR_output()
## ---------------------------------------------------------------------

AIRR_df0 <- read_igblastn_AIRR_output(out)

class(AIRR_df0)   # data.frame
dim(AIRR_df0)     # 1 row per query sequence

tibble(AIRR_df0)  # same as 'igblastn(query)'

AIRR_df0[paste0(c("v", "d", "j"), "_call")]

## Add the "gene segment" columns:
AIRR_df1 <- read_igblastn_AIRR_output(out, add.gene.cols="segment")
AIRR_df1[tail(names(AIRR_df1))]  # last 6 columns

## Add the "gene family" columns:
AIRR_df2 <- read_igblastn_AIRR_output(out, add.gene.cols="family")
AIRR_df2[tail(names(AIRR_df2))]  # last 6 columns

## Add the "gene segment" and "gene family" columns:
AIRR_df3 <- read_igblastn_AIRR_output(out, add.gene.cols=TRUE)
AIRR_df3[tail(names(AIRR_df3))]  # last 6 columns

## Sanity checks:
gene_segment_colnames <- paste0(c("v", "d", "j"), "_gene_segment")
gene_family_colnames  <- paste0(c("v", "d", "j"), "_gene_family")
stopifnot(
  identical(class(AIRR_df0), "data.frame"),
  identical(tibble(AIRR_df0), igblastn(query)),
  identical(tail(names(AIRR_df1), n=3), gene_segment_colnames),
  identical(tail(names(AIRR_df2), n=3), gene_family_colnames),
  identical(tail(names(AIRR_df3), n=6), c(gene_segment_colnames,
                                          gene_family_colnames))
)
}

\keyword{manip}
\keyword{utilities}
