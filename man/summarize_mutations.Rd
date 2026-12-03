\name{summarize_mutations}

\alias{summarize_mutations}

\alias{tabulate_mismatches}
\alias{tabulate_insertions}
\alias{tabulate_deletions}

\title{Summarize mismatches and indels between query and germline sequences}

\description{
  WARNING: This is work-in-progress. Do NOT use yet!

  The functions documented in this man page require the \pkg{cigarillo}
  package (or \pkg{GenomicAlignments} package if you're using Bioconductor
  3.21 or older).
}

\examples{
## The functions documented in this man page require the cigarillo
## package (or GenomicAlignments package if you're using Bioconductor
## 3.21 or older).

if (require("cigarillo")) {

  if (!has_igblast()) install_igblast()

  query <- system.file(package="igblastr", "extdata",
                       "BCR", "heavy_sequences.fasta")
  germline_db_name <- "_OGRDB.human.IGH+IGK+IGL.202605"
  use_germline_db(germline_db_name)

  AIRR_df <- igblastn(query)

  mm_mat <- tabulate_mismatches(AIRR_df, germline_db_name)

  ## 'mm_mat' is a matrix with one row per BCR sequence:
  mm_mat[1:5, ]

  ## Total nb of mismatches for each BCR sequences:
  rowSums(mm_mat)

  ## TODO: Connect the above with percent_mutation().

  ## MORE EXAMPLES COMING SOON...
}
}

\keyword{utilities}
