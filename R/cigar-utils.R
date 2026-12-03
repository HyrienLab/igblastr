### =========================================================================
### CIGAR utilities
### -------------------------------------------------------------------------
###
### Thin wrappers around some of the CIGAR utilities that are defined in the
### cigarillo package. They will fall back to the old CIGAR utilities defined
### in GenomicAlignments < 1.47.0 if cigarillo is not installed.
###
### Nothing in this file is exported.
###


### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### stop_if_cigar_utils_not_available()
###

.has_cigarillo <- function()
{
    requireNamespace("cigarillo", quietly=TRUE)
}

.has_usable_GenomicAlignments <- function()
{
    requireNamespace("GenomicAlignments", quietly=TRUE) &&
    packageVersion("GenomicAlignments") < package_version("1.47.0")
}

.stop_on_cigar_utils_not_found <- function()
{
    stop(wmsg("You need the cigarillo package to use ",
              "this functionality. Please install it with:"),
         "\n\n    BiocManager::install(\"cigarillo\")\n\n  ",
         wmsg("Note that if you're using Bioconductor 3.21 or older, then ",
              "you need to install the GenomicAlignments package instead:"),
         "\n\n    BiocManager::install(\"GenomicAlignments\")")
}

stop_if_cigar_utils_not_available <- function()
{

    if (!(.has_cigarillo() || .has_usable_GenomicAlignments()))
        .stop_on_cigar_utils_not_found()
}


### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### cigar_extent_along_query()
### cigars_as_ranges_along_query()
### cigars_as_ranges_along_ref()
### project_sequences()

### Replacement for '<pkg>::<name>'.
### Using this instead of `::` avoids the following 'R CMD check' warning
### that we get when GenomicAlignments >= 1.51.1 is installed (the old CIGAR
### utilities got removed from GenomicAlignments 1.51.1):
### * checking dependencies in R code ... WARNING
### Missing or unexported objects:
###   ‘GenomicAlignments::CIGAR_OPS’
###   ‘GenomicAlignments::cigarRangesAlongQuerySpace’
###   ‘GenomicAlignments::cigarRangesAlongReferenceSpace’
###   ‘GenomicAlignments::cigarWidthAlongQuerySpace’
###   ‘GenomicAlignments::sequenceLayer’
.get <- function(name, pkg)
{
    ns <- asNamespace(pkg)
    get(name, envir=ns, inherits=FALSE)
}

### For the CIGAR utilities defined in cigarillo, the default value for
### argument 'ops' is CIGAR_OPS. Since we cannot use this default value in
### our wrappers below (because CIGAR_OPS could be defined in cigarillo or
### in GenomicAlignments), we use NULL instead.
.normarg_ops <- function(ops)
{
    if (!is.null(ops))
        return(ops)
    if (.has_cigarillo())
        return(cigarillo::CIGAR_OPS)
    if (.has_usable_GenomicAlignments())
        return(.get("CIGAR_OPS", "GenomicAlignments"))
    .stop_on_cigar_utils_not_found()
}

cigar_extent_along_query <-
    function(cigars, before.hard.clipping=FALSE, after.soft.clipping=FALSE,
                     flags=NULL)
{
    if (.has_cigarillo())
        return(cigarillo::cigar_extent_along_query(cigars,
                   before.hard.clipping=before.hard.clipping,
                   after.soft.clipping=after.soft.clipping,
                   flags=flags))
    if (.has_usable_GenomicAlignments()) {
        fun <- .get("cigarWidthAlongQuerySpace", "GenomicAlignments")
        return(fun(cigars,
                   flag=flags,
                   before.hard.clipping=before.hard.clipping,
                   after.soft.clipping=after.soft.clipping))
    }
    .stop_on_cigar_utils_not_found()
}

### Dropping the 'with.oplens' argument because
### GenomicAlignments::cigarRangesAlongQuerySpace() doesn't have it
### and we don't need it anyways.
cigars_as_ranges_along_query <-
    function(cigars, before.hard.clipping=FALSE, after.soft.clipping=FALSE,
                     flags=NULL,
                     ops=NULL, drop.empty.ranges=FALSE,
                     reduce.ranges=FALSE, with.ops=FALSE)
{
    ops <- .normarg_ops(ops)
    if (.has_cigarillo())
        return(cigarillo::cigars_as_ranges_along_query(cigars,
                   before.hard.clipping=before.hard.clipping,
                   after.soft.clipping=after.soft.clipping,
                   flags=flags, ops=ops, drop.empty.ranges=drop.empty.ranges,
                   reduce.ranges=reduce.ranges, with.ops=with.ops))
    if (.has_usable_GenomicAlignments()) {
        fun <- .get("cigarRangesAlongQuerySpace", "GenomicAlignments")
        return(fun(cigars, flag=flags,
                   before.hard.clipping=before.hard.clipping,
                   after.soft.clipping=after.soft.clipping, ops=ops,
                   drop.empty.ranges=drop.empty.ranges,
                   reduce.ranges=reduce.ranges, with.ops=with.ops))
    }
    .stop_on_cigar_utils_not_found()
}

### Dropping the 'with.oplens' argument because
### GenomicAlignments::cigarRangesAlongReferenceSpace() doesn't have it
### and we don't need it anyways.
cigars_as_ranges_along_ref <-
    function(cigars, N.regions.removed=FALSE,
                     flags=NULL, lmmpos=1L, f=NULL,
                     ops=NULL, drop.empty.ranges=FALSE,
                     reduce.ranges=FALSE, with.ops=FALSE)
{
    ops <- .normarg_ops(ops)
    if (.has_cigarillo())
        return(cigarillo::cigars_as_ranges_along_ref(cigars,
                   N.regions.removed=N.regions.removed, flags=flags,
                   lmmpos=lmmpos, f=f, ops=ops,
                   drop.empty.ranges=drop.empty.ranges,
                   reduce.ranges=reduce.ranges, with.ops=with.ops))
    if (.has_usable_GenomicAlignments()) {
        fun <- .get("cigarRangesAlongReferenceSpace", "GenomicAlignments")
        return(fun(cigars,
                   flag=flags, N.regions.removed=N.regions.removed,
                   pos=lmmpos, f=f, ops=ops,
                   drop.empty.ranges=drop.empty.ranges,
                   reduce.ranges=reduce.ranges, with.ops=with.ops))
    }
    .stop_on_cigar_utils_not_found()
}

project_sequences <- function(x, cigars, from="query", to="reference",
                              I.letter="-", D.letter="-", N.letter=".",
                              S.letter="+", H.letter="+")
{
    if (.has_cigarillo())
        return(cigarillo::project_sequences(x, cigars, from=from, to=to,
                   I.letter=I.letter, D.letter=D.letter, N.letter=N.letter,
                   S.letter=S.letter, H.letter=H.letter))
    if (.has_usable_GenomicAlignments()) {
        fun <- .get("sequenceLayer", "GenomicAlignments")
        return(fun(x, cigars, from=from, to=to,
                   D.letter=D.letter, N.letter=N.letter, I.letter=I.letter,
                   S.letter=S.letter, H.letter=H.letter))
    }
    .stop_on_cigar_utils_not_found()
}

