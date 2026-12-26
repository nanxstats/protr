group1_std <- list(
  "hydrophobicity" = c("R", "K", "E", "D", "Q", "N"),
  "normwaalsvolume" = c("G", "A", "S", "T", "P", "D", "C"),
  "polarity" = c("L", "I", "F", "W", "C", "M", "V", "Y"),
  "polarizability" = c("G", "A", "S", "D", "T"),
  "charge" = c("K", "R"),
  "secondarystruct" = c("E", "A", "L", "M", "Q", "K", "R", "H"),
  "solventaccess" = c("A", "L", "F", "C", "G", "I", "V", "W")
)

group2_std <- list(
  "hydrophobicity" = c("G", "A", "S", "T", "P", "H", "Y"),
  "normwaalsvolume" = c("N", "V", "E", "Q", "I", "L"),
  "polarity" = c("P", "A", "T", "G", "S"),
  "polarizability" = c("C", "P", "N", "V", "E", "Q", "I", "L"),
  "charge" = c(
    "A", "N", "C", "Q", "G", "H", "I", "L",
    "M", "F", "P", "S", "T", "W", "Y", "V"
  ),
  "secondarystruct" = c("V", "I", "Y", "C", "W", "F", "T"),
  "solventaccess" = c("R", "K", "Q", "E", "N", "D")
)

group3_std <- list(
  "hydrophobicity" = c("C", "L", "V", "I", "M", "F", "W"),
  "normwaalsvolume" = c("M", "H", "K", "F", "R", "Y", "W"),
  "polarity" = c("H", "Q", "R", "K", "N", "E", "D"),
  "polarizability" = c("K", "M", "H", "F", "R", "Y", "W"),
  "charge" = c("D", "E"),
  "secondarystruct" = c("G", "N", "P", "S", "D"),
  "solventaccess" = c("M", "S", "P", "T", "H", "Y")
)

test_that("CTDClass functions match standard CTD functions on full and sparse sequences", {
  p00750 <- readFASTA(system.file("protseq/P00750.fasta", package = "protr"))[[1]]
  seqs <- c(p00750, "RRRRR", "RG", "RRG", "RRRG", "RGCAA", "RRRRGGGGCCCC")

  for (seq in seqs) {
    ctdc <- extractCTDCClass(seq, group1_std, group2_std, group3_std)
    expect_equal(unname(ctdc), unname(extractCTDC(seq)))
    expect_length(ctdc, 21L)
    expect_false(anyNA(ctdc))

    ctdt <- extractCTDTClass(seq, group1_std, group2_std, group3_std)
    expect_equal(unname(ctdt), unname(extractCTDT(seq)))
    expect_length(ctdt, 21L)
    expect_false(anyNA(ctdt))

    ctdd <- extractCTDDClass(seq, group1_std, group2_std, group3_std)
    expect_equal(unname(ctdd), unname(extractCTDD(seq)))
    expect_length(ctdd, 105L)
    expect_false(anyNA(ctdd))
  }
})

test_that("CTDClass functions handle single-residue and unmapped-residue inputs", {
  ctdc_single <- extractCTDCClass("R", group1_std[1:2], group2_std[1:2], group3_std[1:2])
  expect_equal(unname(ctdc_single), c(1, 0, 0, 0, 0, 1))
  expect_named(ctdc_single, c("prop1.G1", "prop1.G2", "prop1.G3", "prop2.G1", "prop2.G2", "prop2.G3"))

  ctdd_single <- extractCTDDClass("R", group1_std[1:2], group2_std[1:2], group3_std[1:2])
  expect_equal(
    unname(ctdd_single),
    c(rep(100, 5), rep(0, 10), rep(0, 10), rep(100, 5))
  )

  # Sequence containing an amino acid omitted from custom classes
  g1_sub <- list(c("R", "K"))
  g2_sub <- list(c("G", "A"))
  g3_sub <- list(c("C", "L"))

  ctdc_unmapped <- extractCTDCClass("RAGW", g1_sub, g2_sub, g3_sub)
  expect_equal(unname(ctdc_unmapped), c(0.25, 0.5, 0))
  expect_named(ctdc_unmapped, c("prop1.G1", "prop1.G2", "prop1.G3"))

  ctdt_unmapped <- extractCTDTClass("RAGW", g1_sub, g2_sub, g3_sub)
  expect_equal(unname(ctdt_unmapped), c(1 / 3, 0, 0))
  expect_named(ctdt_unmapped, c("prop1.Tr1221", "prop1.Tr1331", "prop1.Tr2332"))

  ctdd_unmapped <- extractCTDDClass("RAGW", g1_sub, g2_sub, g3_sub)
  expect_equal(
    unname(ctdd_unmapped),
    c(rep(25, 5), 50, 50, 50, 50, 75, rep(0, 5))
  )
})
