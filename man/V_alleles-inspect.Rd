\name{V_alleles-inspect}

\alias{V_alleles-inspect}
\alias{V_alleles_inspect}

\alias{translate_V_alleles}
\alias{V_allele_has_stop_codon}

\title{Basic inspection of V allele sequences}

\description{
  A small set of utilities for (very) basic inspection of V allele sequences.

  Note that all of them require access to the \emph{internal data}
  associated with the V alleles to inspect. See \code{intdata} argument
  below for how to obtain this data.
}

\usage{
translate_V_alleles(V_alleles, intdata, V_segment=NULL)
V_allele_has_stop_codon(V_alleles, intdata)
}

\arguments{
  \item{V_alleles}{
    A \link[Biostrings]{DNAStringSet} object containing germline V
    gene allele \emph{ungapped} sequences.
  }
  \item{intdata}{
    A data.frame as returned by \code{\link{load_intdata}(..., for.aa=FALSE)}
    that contains the V gene delineations for the alleles in \code{V_alleles}.
  }
  \item{V_segment}{
    The name of a V gene segment. This can be set to \code{"fwr1"},
    \code{"cdr1"}, \code{"fwr2"}, \code{"cdr2"}, or \code{"fwr3"}.

    By default \code{translate_V_alleles()} will translate the entire coding
    frame in each allele. Otherwise, it will translate the specified segment
    only.
  }
}

\value{
  \code{translate_V_alleles()} returns a named character vector with 1
  amino acid sequence per supplied allele. The vector contains an \code{NA}
  for any allele that is not annotated in \code{intdata} or for which
  the required information is \code{NA}. The names on it are
  the names of the supplied alleles.

  \code{V_allele_has_stop_codon()} returns a named logical vector with 1
  value per supplied allele. The vector contains an \code{NA} for any
  allele that is not annotated in \code{intdata} or for which
  \code{intdata$coding_frame_start} has an \code{NA}. The names on it are
  the names of the supplied alleles.
}

\seealso{
  \itemize{
    \item \code{\link{print_gapped_V_alleles}} to display a set of gapped
          V allele sequences where the sequences are colored and split by
          FWR/CDR regions.

    \item \code{\link{load_intdata}} to access IgBLAST \emph{internal data}.

    \item \link{J_alleles_inspect} for basic inspection of J allele sequences.

    \item \code{\link{update_live_igdata}} for more information about "live"
          and "original" IgBLAST data.

    \item \link[Biostrings]{DNAStringSet} objects in the \pkg{Biostrings}
          package.

    \item The \code{\link{translate_codons}} function upon which
          \code{translate_V_alleles()} is based.

    \item \code{\link{allele2gene}} to infer the gene segments and families
          from a vector of allele names.

    \item IgBLAST is described at
          \url{https://pubmed.ncbi.nlm.nih.gov/23671333/}.
  }
}

\examples{
## Let's inspect the V allele sequences stored in
## germline db _OGRDB.human.IGH+IGK+IGL.202605.

## Load the V allele sequences:
db_name <- "_OGRDB.human.IGH+IGK+IGL.202605"
V_alleles <- load_germline_sequences(db_name, region_types="V")
V_alleles  # DNAStringSet object

## Load the corresponding internal data:
intdata <- load_intdata(db_name)

## Translate the V allele sequences:
V_aa <- translate_V_alleles(V_alleles, intdata)
head(V_aa)

## Translate the FWR2 portion of the V allele sequences:
fwr2_aa <- translate_V_alleles(V_alleles, intdata, V_segment="fwr2")
head(fwr2_aa)

## Surprisingly, 13 V alleles in _OGRDB.human.IGH+IGK+IGL.202605
## contain the stop codon:
has_stop_codon <- grepl("*", V_aa, fixed=TRUE)
table(has_stop_codon)

## Display the V allele sequences with stop codon:
V_aa[has_stop_codon]       # protein
V_alleles[has_stop_codon]  # nucleotides
}

\keyword{utilities}
