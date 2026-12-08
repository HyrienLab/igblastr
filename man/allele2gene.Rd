\name{allele2gene}

\alias{allele2genesegment}
\alias{allele2genefamily}
\alias{allele2gene}

\title{Infer gene segments and families from allele names}

\description{
  Two convenience functions to infer the gene segments and families
  from a vector of germline gene allele names.
}

\usage{
allele2genesegment(allele_names)
allele2genefamily(allele_names)

## Same as allele2genesegment():
allele2gene(allele_names)
}

\arguments{
  \item{allele_names}{
    A character vector of germline gene allele names.

    Note that each vector element can contain a single allele name:
    \preformatted{    IGHD3-16*03}
    or several allele names separated by commas:
    \preformatted{    IGHV1-18*01,IGHV1-2*02,IGHV1-18*03}
    In the latter case, \code{allele2genesegment()} and
    \code{allele2genefamily()} will both collapse repeated gene segment
    or gene families. See examples below.
  }
}

\details{
  Germline gene allele names often follow a specific nomenclature where
  the gene family, gene segment, and allele number are embedded in the
  allele name.

  More formally, with this nomenclature, an allele name has the following
  format:
  \preformatted{    <gene-segment>*<allele-number>}
  where <gene-segment> itself is:
  \preformatted{    <gene-family>-<gene-segment-number>}

  For example, for allele name IGHD3-16*03, the gene family is IGHD3, the
  gene segment is IGHD3-16, and the allele number is 03.

  Note that sometimes the gene segment (<gene-segment>) contains more than
  one dash (-), like in IGHV8-51-1*05 where the gene family is IGHV8, the
  gene segment is IGHV8-51-1, and the allele number is 05.
}

\value{
  A character vector \emph{parallel} to the input vector.

  Note that the names on the input vector are propagated, and so are
  the \code{NA}s in it.
}

\seealso{
  \itemize{
    \item \code{\link{load_germline_sequences}} to load the nucleotide
          sequences of the gene alleles stored in a cached germline db.

    \item \code{\link{load_c_region_sequences}} to load the nucleotide
          sequences of the gene alleles stored in a cached C-region db.

    \item \code{\link{add_gene_cols}} to add "gene segment" and/or "gene
          family" columns to IgBLAST output.
  }
}

\examples{
allele_names <- c("IGHD3-16*03", "IGHV8-51-1*05",
                  "IGHV1-18*01,IGHV1-2*02,IGHV1-18*03")

allele2genesegment(allele_names)

allele2genesegment(allele_names)[3]  # 2 unique gene segments

allele2genefamily(allele_names)

allele2genefamily(allele_names)[3]   # 1 unique gene family

J_alleles <- load_germline_sequences("_OGRDB.human.IGH+IGK+IGL.202605",
                                     region_types="J")
names(J_alleles)
allele2genesegment(names(J_alleles))

C_alleles <- load_c_region_sequences("_IMGT.human.IGH+IGK+IGL.202605")
names(C_alleles)
allele2genesegment(names(C_alleles))
}

\keyword{utilities}
