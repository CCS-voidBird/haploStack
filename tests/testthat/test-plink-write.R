# =============================================================================
# test-plink-write.R
#
# write_geno_meta(preset = "PL") writes PLINK's own codes, never R's NA or R's
# number formatting (intake issue 14; 0.8.10 on the 0.8 line, 0.9.0.9000):
#   missing allele                        -> 0 (also in the last marker column,
#                                            which ends the .ped line)
#   half call (one allele observed)       -> "0 0" by default ("A 0" with
#                                            half_calls = "keep")
#   unknown family / parent / sex         -> 0
#   marker without chromosome or position -> 0 in the .map
#   positions                             -> full decimal text (1000000, never
#                                            1e+06)
# Without these PLINK refuses the pair, and read_plink_ped() either refuses it
# (a missing allele ending a line) or reads "NA NA" back as the half call
# (NA, "A") (0.8.8 and earlier).
# =============================================================================

# Four lines x four markers: a fully missing call mid-line (L002, snp0003), a
# half call (L003, snp0004 = "A-"), a missing call in the last column (L004,
# snp0004), round positions, a marker without a chromosome and one without a
# position, and NA family / parent / sex fields.
.plink_write_container <- function() {
  g <- matrix(c("AA", "TT", "GA", "CC",
                "AT", "TT", NA,   "CT",
                "TT", "AT", "GG", "A-",
                "AA", NA,   "GG", NA),
              nrow = 4, byrow = TRUE,
              dimnames = list(paste0("L00", 1:4), paste0("snp000", 1:4)))
  map <- data.frame(Chrom  = c("1H", "1H", "1H", "2H"),
                    Marker = colnames(g),
                    Pos    = c(1e6, 1830000, 2410000, 3050000),
                    stringsAsFactors = FALSE)
  fam <- data.frame(Family  = c("F1", "F1", "F2", "F2"),
                    Sample  = rownames(g),
                    Parent1 = c("0", "0", "L001", "L001"),
                    Parent2 = c("0", "0", "L002", "L002"),
                    Sex     = c("1", "2", "0", "0"),
                    stringsAsFactors = FALSE)
  gm <- suppressMessages(suppressWarnings(
    build_geno_meta(g, map, fam = fam, split_char = "", encoding = "nucleotide")))
  # The NA fields a user-supplied map or pedigree can carry.
  gm$map_info$Chrom[gm$map_info$Marker == "snp0003"] <- NA
  gm$map_info$Pos[gm$map_info$Marker == "snp0004"]   <- NA
  si <- gm$sample_info
  si$Family[si$Sample == "L002"]  <- NA
  si$Parent1[si$Sample == "L002"] <- NA
  si$Parent2[si$Sample == "L001"] <- NA
  si$Sex[si$Sample == "L003"]     <- NA
  gm$sample_info <- si
  gm
}

.ped_fields <- function(ped) {
  f <- strsplit(ped, " ", fixed = TRUE)
  stats::setNames(f, vapply(f, function(x) x[2L], ""))
}
.ped_call <- function(fields, id, j) fields[[id]][6L + 2L * (j - 1L) + 1:2]
.map_rows <- function(map) {
  f <- strsplit(map, "[[:blank:]]+")
  stats::setNames(f, vapply(f, function(x) x[2L], ""))
}

test_that("PLINK export writes PLINK's codes, never NA, and full-width lines", {
  gm   <- .plink_write_container()
  stem <- tempfile("plink_write_")
  on.exit(unlink(paste0(stem, c(".ped", ".map"))), add = TRUE)
  msgs <- capture_messages(write_geno_meta(gm, stem, preset = "PL"))
  expect_true(any(grepl("1 half call", msgs, fixed = TRUE)))
  expect_true(any(grepl("2 marker(s) without a chromosome or position", msgs,
                        fixed = TRUE)))
  ped <- readLines(paste0(stem, ".ped"))
  map <- readLines(paste0(stem, ".map"))
  mn  <- dimnames(gm$geno_arrays)[[2L]]

  # No NA token anywhere, no scientific notation in the map.
  expect_false(any(grepl("(^| )NA( |$)", ped)))
  expect_false(any(grepl("(^|[[:blank:]])NA([[:blank:]]|$)", map)))
  expect_false(any(grepl("e+", map, fixed = TRUE)))

  # Every line has the full width: 6 FAM fields + 2 alleles x 4 markers, even
  # the line whose last call is missing.
  f <- .ped_fields(ped)
  expect_equal(length(f), 4L)
  expect_true(all(lengths(f) == 6L + 2L * length(mn)))

  # FAM block: an unknown family, parent or sex is 0; the phenotype is -9.
  expect_identical(f[["L002"]][1L], "0")
  expect_identical(f[["L002"]][3L], "0")
  expect_identical(f[["L001"]][4L], "0")
  expect_identical(f[["L003"]][5L], "0")
  expect_identical(f[["L001"]][1L], "F1")
  expect_identical(f[["L003"]][3:4], c("L001", "L002"))
  expect_true(all(vapply(f, function(x) x[6L], "") == "-9"))

  # Alleles: a missing call is 0 0, mid-line and in the last column; a half
  # call is 0 0 by default; a complete call is untouched.
  expect_identical(.ped_call(f, "L002", match("snp0003", mn)), c("0", "0"))
  expect_identical(.ped_call(f, "L004", match("snp0004", mn)), c("0", "0"))
  expect_identical(.ped_call(f, "L004", match("snp0002", mn)), c("0", "0"))
  expect_identical(.ped_call(f, "L003", match("snp0004", mn)), c("0", "0"))
  expect_setequal(.ped_call(f, "L001", match("snp0003", mn)), c("G", "A"))

  # Map: chromosome, marker, cM 0, position in full; NA chromosome / position
  # written as PLINK's 0.
  m <- .map_rows(map)
  expect_equal(length(m), 4L)
  expect_identical(m[["snp0001"]], c("1H", "snp0001", "0", "1000000"))
  expect_identical(m[["snp0002"]][4L], "1830000")
  expect_identical(m[["snp0003"]][1L], "0")
  expect_identical(m[["snp0003"]][4L], "2410000")
  expect_identical(m[["snp0004"]][1L], "2H")
  expect_identical(m[["snp0004"]][4L], "0")
})

test_that("the default PLINK export reads back with every call but the half call unchanged", {
  gm   <- .plink_write_container()
  stem <- tempfile("plink_default_")
  on.exit(unlink(paste0(stem, c(".ped", ".map"))), add = TRUE)
  suppressMessages(write_geno_meta(gm, stem, preset = "PL"))
  back <- suppressMessages(suppressWarnings(
    read_plink_ped(paste0(stem, ".ped"), paste0(stem, ".map"))))
  a0 <- gm$geno_arrays
  a1 <- back$geno_arrays[rownames(a0), colnames(a0), , drop = FALSE]
  dimnames(a1)[[3L]] <- dimnames(a0)[[3L]]
  # The half call is the one cell that changes: it comes back fully missing.
  expect_true(all(is.na(a1["L003", "snp0004", ])))
  a0["L003", "snp0004", ] <- NA_character_
  expect_identical(is.na(a1), is.na(a0))
  expect_identical(a1[!is.na(a1)], a0[!is.na(a0)])
  # The fully missing call stays fully missing (never the half call (NA, "A")).
  expect_true(all(is.na(a1["L002", "snp0003", ])))
  expect_true(all(is.na(a1["L004", "snp0004", ])))
})

test_that("half_calls = 'keep' writes the observed allele and round-trips exactly", {
  gm   <- .plink_write_container()
  stem <- tempfile("plink_keep_")
  on.exit(unlink(paste0(stem, c(".ped", ".map"))), add = TRUE)
  suppressMessages(write_geno_meta(gm, stem, preset = "PL", half_calls = "keep"))
  ped <- readLines(paste0(stem, ".ped"))
  mn  <- dimnames(gm$geno_arrays)[[2L]]
  f   <- .ped_fields(ped)
  expect_setequal(.ped_call(f, "L003", match("snp0004", mn)), c("A", "0"))
  expect_false(any(grepl("(^| )NA( |$)", ped)))

  back <- suppressMessages(suppressWarnings(
    read_plink_ped(paste0(stem, ".ped"), paste0(stem, ".map"))))
  a0 <- gm$geno_arrays
  a1 <- back$geno_arrays[rownames(a0), colnames(a0), , drop = FALSE]
  dimnames(a1)[[3L]] <- dimnames(a0)[[3L]]
  expect_identical(is.na(a1), is.na(a0))
  expect_identical(a1[!is.na(a1)], a0[!is.na(a0)])
})

test_that("pos_unit = 'mbp' writes plain decimals in the map", {
  gm   <- .plink_write_container()
  stem <- tempfile("plink_mbp_")
  on.exit(unlink(paste0(stem, c(".ped", ".map"))), add = TRUE)
  suppressMessages(write_geno_meta(gm, stem, preset = "PL", pos_unit = "mbp"))
  m <- .map_rows(readLines(paste0(stem, ".map")))
  expect_identical(m[["snp0001"]][4L], "1")
  expect_identical(m[["snp0002"]][4L], "1.83")
  expect_identical(m[["snp0003"]][4L], "2.41")
  expect_identical(m[["snp0004"]][4L], "0")
})

test_that("write_geno_meta() refuses an unknown half_calls value", {
  gm <- .plink_write_container()
  expect_error(write_geno_meta(gm, tempfile(), preset = "PL", half_calls = "drop"))
})
