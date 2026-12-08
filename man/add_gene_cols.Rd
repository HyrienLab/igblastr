\name{add_gene_cols}

\alias{compute_gene_segment_cols}
\alias{compute_gene_family_cols}
\alias{add_gene_cols}

\title{Add gene segment and/or gene family columns to IgBLAST output}

\description{
  A convenience function to add the "gene segment" and/or "gene family"
  columns to the AIRR-formatted data.frame or \link[tibble]{tibble}
  returned by \code{\link{igblastn}()}.
}

\usage{
add_gene_cols(AIRR_df, col.group="segment")

## The two helper functions used behind the scene by add_gene_cols():
compute_gene_segment_cols(AIRR_df)
compute_gene_family_cols(AIRR_df)
}

\arguments{
  \item{AIRR_df}{
    An AIRR-formatted data.frame or \link[tibble]{tibble} representing
    a set of annotated BCR or TCR sequences. This is typically obtained
    with \code{\link{igblastn}()}.
  }
  \item{col.group}{
    Must be \code{"segment"}, \code{"family"}, \code{"both"}.
    Set to \code{"segment"} by default.

    If set to \code{"segment"}, then \code{add_gene_cols()} will add
    the "gene segment" columns to \code{AIRR_df}. More precisely, it
    will compute and add the \code{v/d/j/c_gene_segment} columns that
    correspond to the \code{v/d/j/c_call} columns present in \code{AIRR_df}.

    Similarly, if \code{col.group} is set to \code{"family"} then
    \code{add_gene_cols()} will add the "gene family" columns to
    \code{AIRR_df}. These are the \code{v/d/j/c_gene_family} columns that
    correspond to the \code{v/d/j/c_call} columns present in \code{AIRR_df}.

    Finally, if \code{col.group} is set to \code{"both"}, then the
    "gene segment" and "gene family" columns will get added to \code{AIRR_df}.
  }
}

\details{
  See \code{?\link{allele2gene}} for details about the germline gene
  allele name nomenclature and how the gene segment and family are
  inferred from an allele name.
}

\value{
  \code{add_gene_cols()} returns the input data.frame or
  \link[tibble]{tibble} with the requested group(s) of columns
  added to it. See documentation of the \code{col.group} argument
  above for the details.

  \code{compute_gene_segment_cols()} and \code{compute_gene_family_cols()}
  compute the "gene segment" and "gene family" columns and return
  them in a data.frame. The functions are used behind the scene by
  \code{add_gene_cols()} to compute the columns to add to \code{AIRR_df}.
}

\seealso{
  \itemize{
    \item \code{\link{allele2gene}} to infer the gene segments and families
          from a vector of allele names.

    \item The \code{\link{igblastn}} function to run the \code{igblastn}
          \emph{standalone executable} included in IgBLAST from R. This
          is the main function in the \pkg{igblastr} package.

    \item \code{\link{read_igblastn_AIRR_output}} to read \code{igblastn}
          output format 19 (AIRR format).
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

AIRR_df0 <- igblastn(query)
AIRR_df0[paste0(c("v", "d", "j"), "_call")]

## ---------------------------------------------------------------------
## add_gene_cols()
## ---------------------------------------------------------------------

## Only the "gene segment" columns get added by default:
AIRR_df <- add_gene_cols(AIRR_df0)
AIRR_df[tail(names(AIRR_df))]  # last 6 columns

## Add the "gene family" columns:
AIRR_df <- add_gene_cols(AIRR_df0, col.group="family")
AIRR_df[tail(names(AIRR_df))]  # last 6 columns

## Add the "gene segment" and "gene family" columns:
AIRR_df <- add_gene_cols(AIRR_df0, col.group="both")
AIRR_df[tail(names(AIRR_df))]  # last 6 columns

## ---------------------------------------------------------------------
## compute_gene_segment_cols() and compute_gene_family_cols()
## ---------------------------------------------------------------------

compute_gene_segment_cols(AIRR_df0)

compute_gene_family_cols(AIRR_df0)
}

\keyword{utilities}
