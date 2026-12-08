
test_that("allele2genesegment", {
    allele_names <- c(a="IGHD3-16*03", b=NA, c="AA-1-2*3-4,AA-1-2",
                      d="AA-1-2*3-4*5", e="*-2*3-4", f="", g="aa",
                      h="BB03*1,IGHV1-7*1,IGHV1-6*1,IGHV1-7*2,BB03*2")
    segment <- allele2genesegment(allele_names)
    expected <- c(a="IGHD3-16", b=NA, c="AA-1-2",
                  d="AA-1-2", e="", f="", g="aa",
                  h="BB03,IGHV1-7,IGHV1-6")
    expect_identical(segment, expected)
    expect_identical(unname(segment), unname(expected))

    x0 <- setNames(character(0), character(0))
    expect_identical(allele2genesegment(x0), x0)
    expect_identical(unname(allele2genesegment(x0)), unname(x0))

    x1 <- setNames(NA_character_, "A")
    expect_identical(allele2genesegment(x1), x1)
    expect_identical(unname(allele2genesegment(x1)), unname(x1))
})

test_that("allele2genefamily", {
    allele_names <- c(a="IGHD3-16*03", b=NA, c="AA-1-2*3-4,AA-1-2",
                      d="AA-1-2*3-4*5", e="*-2*3-4", f="", g="aa",
                      h="BB03*1,IGHV1-7*1,IGHV1-6*1,IGHV1-7*2,BB03*2")
    family <- allele2genefamily(allele_names)
    expected <- c(a="IGHD3", b=NA, c="AA",
                  d="AA", e="", f="", g="aa",
                  h="BB03,IGHV1")
    expect_identical(family, expected)
    expect_identical(unname(family), unname(expected))

    x0 <- setNames(character(0), character(0))
    expect_identical(allele2genefamily(x0), x0)
    expect_identical(unname(allele2genefamily(x0)), unname(x0))

    x1 <- setNames(NA_character_, "A")
    expect_identical(allele2genefamily(x1), x1)
    expect_identical(unname(allele2genefamily(x1)), unname(x1))
})

