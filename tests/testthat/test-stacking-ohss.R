# =============================================================================
# test-stacking-ohss.R
#
# The standard OHS-set scheme "OHSS" (R/stacking_ohss.R, 0.8.9, thread #042):
# HapSelect's parent-selection methods reproduced in haploStack.
#
# Toy (3 samples x 2 blocks, ploidy 2), hand-computed:
#   per-sample best B:  S1 (5, 0)  S2 (4, 2)  S3 (0, 6)
#   OHS   {S1,S2} = (5+4) + (0+2) = 11   {S1,S3} = 11   {S2,S3} = 12   all = 17
#   Haploid_OHS {S1,S2} = top2{5,1,4,3} + top2{0,0,2,2} = 9 + 4 = 13 (= M[1,2])
#   OPV   {S1,S2} = 2*5 + 2*2 = 14
#   genotype G: S1 (6, 0)  S2 (7, 4)  S3 (0, 7)
#   no_selfing {S1,S2} = (6+7)/2 + (0+4)/2 = 8.5     selfing {S1,S2} = 7 + 4 = 11
# =============================================================================

library(testthat)
library(haploStack)
library(data.table)

.toy <- function() {
  data.table(Block = c("b1", "b2"),
             S1.1 = c(5, 0), S1.2 = c(1, 0),
             S2.1 = c(4, 2), S2.2 = c(3, 2),
             S3.1 = c(0, 6), S3.2 = c(0, 1))
}
.toy_geno <- function()
  data.table(Block = c("b1", "b2"), S1 = c(6, 0), S2 = c(7, 4), S3 = c(0, 7))

.ohss_fixture <- function(seed = 5L, n_samples = 12L) {
  m <- sim_geno_meta(n_samples = n_samples, n_markers = 24L, n_chrom = 2L,
                     block_size = 3L, seed = seed)
  e <- sim_effect_df(dimnames(m$geno_arrays)[[2L]], alleles = c("1", "4"))
  list(meta = m, eff = e,
       lg = compute_profile_localgebv(m, e, level = "haplotype"))
}

# Exhaustive optimum of a fitness over all k-subsets of n.
.exhaustive <- function(fit, n, k) {
  cb <- utils::combn(n, k)
  v  <- apply(cb, 2L, fit)
  list(value = max(v), sets = cb[, v >= max(v) - 1e-9, drop = FALSE])
}

# HapSelect's haploblock object from a haplotype-level table (as the bench hook
# builds it: rows "<Sample>_<copy>").
.hs_obj <- function(lg) {
  dt   <- as.data.table(lg)
  cols <- setdiff(names(dt), "Block")
  EM   <- as.data.frame(t(as.matrix(dt[, cols, with = FALSE])))
  rownames(EM) <- paste0(sub("[.][0-9]+$", "", cols), "_", sub("^.*[.]", "", cols))
  colnames(EM) <- dt$Block
  list(Haplotype_Effect_Matrix_GA = EM,
       Haploblocks_GA = data.frame(Block_ID = dt$Block))
}

# ── objective, hand-computed ──────────────────────────────────────────────────

test_that("ohss_value reproduces the hand-computed objectives", {
  lg <- .toy()
  expect_equal(ohss_value(lg, c("S1", "S2")), 11)
  expect_equal(ohss_value(lg, c("S1", "S3")), 11)
  expect_equal(ohss_value(lg, c("S2", "S3")), 12)
  expect_equal(ohss_value(lg), 17)                                   # ceiling
  expect_equal(ohss_value(lg, c("S1", "S2"), strategy = "Haploid_OHS"), 13)
  expect_equal(ohss_value(lg, c("S1", "S2"), strategy = "OPV"), 14)
  expect_equal(ohss_value(lg, "S1"), 0)                              # no pair
  expect_equal(ohss_value(lg, "S1", strategy = "OPV"), 10)
  expect_equal(ohss_value(lg, "S1", strategy = "Haploid_OHS"), 6)   # 5+1, 0+0
  # Haploid_OHS of a pair is the OHS pair ceiling M[i, j]
  M <- haploStack:::.pairwise_block_value_matrix(lg)
  expect_equal(ohss_value(lg, c("S2", "S3"), strategy = "Haploid_OHS"), M["S2", "S3"])
})

test_that("genotype level: G becomes two pseudo-haplotypes G / 2", {
  g <- .toy_geno()
  expect_equal(ohss_value(g, c("S1", "S2"), level = "genotype"), 8.5)
  expect_equal(ohss_value(g, c("S1", "S2"), level = "genotype",
                          strategy = "selfing"), 11)
  # a haplotype table at the genotype level is summed per sample first
  expect_equal(ohss_value(.toy(), c("S1", "S2"), level = "genotype"), 8.5)
  # the pseudo-haplotype table itself
  tab <- haploStack:::.ohss_hap_table(g, "genotype")
  expect_named(tab, c("Block", "S1.1", "S1.2", "S2.1", "S2.2", "S3.1", "S3.2"))
  expect_equal(tab$S2.1, c(3.5, 2)); expect_equal(tab$S2.2, c(3.5, 2))
})

test_that("a genotype-level table at level = 'haplotype' is refused by name", {
  expect_error(ohss_value(.toy_geno(), c("S1", "S2")),
               "level = \"haplotype\" needs one column per haplotype copy")
  expect_error(ohss_selection(.toy_geno(), n_parents = 2L), "level = \"genotype\"")
})

test_that("strategy names are checked against the level, with a hint", {
  expect_error(ohss_value(.toy(), c("S1", "S2"), strategy = "selfing"),
               "belongs to level = \"genotype\"")
  expect_error(ohss_value(.toy_geno(), level = "genotype", strategy = "OPV"),
               "belongs to level = \"haplotype\"")
  expect_error(ohss_value(.toy(), c("S1", "S9")), "not in the table: S9")
})

test_that("missing values never contribute", {
  lg <- .toy(); lg[1L, S2.1 := NA_real_]          # S2's b1 best is now 3
  expect_equal(ohss_value(lg, c("S1", "S2")), (5 + 3) + (0 + 2))
  lg[1L, S2.2 := NA_real_]                        # S2 has no b1 value at all
  expect_equal(ohss_value(lg, c("S1", "S2")), 5 + 2)
})

# ── greedy ────────────────────────────────────────────────────────────────────

test_that("Greedy picks the toy optimum, in pick order, with the attributes", {
  sel <- ohss_selection(.toy(), n_parents = 2L)
  expect_equal(as.character(sel), c("S2", "S3"))  # seed S2 (row sum 6, first max)
  expect_equal(attr(sel, "ohss_fitness"), 12)
  expect_equal(attr(sel, "ohss_strategy"), "OHS")
  expect_equal(attr(sel, "ohss_level"), "haplotype")
  expect_equal(attr(sel, "ohss_method"), "Greedy")
  r <- attr(sel, "ohss_ranking")
  expect_s3_class(r, "data.table")
  expect_named(r, c("Parent", "contribution", "gebv", "score", "rank", "kept"))
  # contribution = fitness lost without the parent (a pair: both lose it all)
  expect_equal(r$contribution, c(12, 12))
  expect_true(all(r$kept))
  # n_parents >= n returns everyone
  expect_equal(as.character(ohss_selection(.toy(), n_parents = 5L)), c("S1", "S2", "S3"))
})

test_that("Greedy follows the exhaustive optimum on the fixture for every strategy", {
  fx <- .ohss_fixture()
  n  <- length(unique(sub("[.][0-9]+$", "", setdiff(names(fx$lg), "Block"))))
  for (st in c("OHS", "Haploid_OHS", "OPV")) {
    sel <- ohss_selection(fx$lg, n_parents = 3L, strategy = st)
    arr <- haploStack:::.ohss_arrays(fx$lg)
    fit <- haploStack:::.ohss_fit_factory(arr, haploStack:::.ohss_rule("haplotype", st))
    opt <- .exhaustive(fit, n, 3L)
    expect_equal(attr(sel, "ohss_fitness"), fit(match(sel, arr$samples)))
    expect_gte(attr(sel, "ohss_fitness"), 0.95 * opt$value)
  }
})

# ── HapSelect parity ──────────────────────────────────────────────────────────

test_that("ohss_value equals HapSelect's fitness_haplotype() for every strategy", {
  skip_if_not_installed("HapSelect")
  fx  <- .ohss_fixture(seed = 11L, n_samples = 10L)
  obj <- .hs_obj(fx$lg)
  EM  <- as.matrix(HapSelect:::get_effect_matrix(obj))
  rm  <- HapSelect:::build_haplotype_row_metadata(EM)
  ind <- sort(unique(rm$individual))
  set.seed(3L)
  sets <- replicate(6L, sort(sample(length(ind), 4L)), simplify = FALSE)
  sets <- c(sets, list(seq_along(ind)))                      # + the ceiling
  for (st in c("OHS", "Haploid_OHS", "OPV")) {
    f <- HapSelect:::fitness_haplotype(EM, rm, maximize = TRUE, strategy = st)
    for (s in sets)
      expect_equal(ohss_value(fx$lg, ind[s], strategy = st), f(s), tolerance = 1e-12)
  }
})

test_that("genotype level equals HapSelect's fitness_localGEBV()", {
  skip_if_not_installed("HapSelect")
  fx <- .ohss_fixture(seed = 12L, n_samples = 10L)
  g  <- haploStack:::.collapse_hap_to_geno(fx$lg)
  EM <- t(as.matrix(g[, setdiff(names(g), "Block"), with = FALSE]))
  colnames(EM) <- g$Block
  ind <- rownames(EM)
  set.seed(4L)
  sets <- replicate(6L, sort(sample(length(ind), 4L)), simplify = FALSE)
  for (st in c("no_selfing", "selfing")) {
    f <- HapSelect:::fitness_localGEBV(EM, maximize = TRUE, strategy = st)
    for (s in sets)
      expect_equal(ohss_value(g, ind[s], level = "genotype", strategy = st), f(s),
                   tolerance = 1e-12)
  }
})

test_that("the GA reaches HapSelect's GA optimum on a small table", {
  skip_if_not_installed("HapSelect")
  fx  <- .ohss_fixture(seed = 13L, n_samples = 10L)
  arr <- haploStack:::.ohss_arrays(fx$lg)
  fit <- haploStack:::.ohss_fit_factory(arr, "cross")
  opt <- .exhaustive(fit, arr$n, 3L)
  sel <- ohss_selection(fx$lg, n_parents = 3L, method = "GA",
                        ga = list(max_iter = 100L, run = 25L), seed = 1L)
  expect_equal(attr(sel, "ohss_fitness"), opt$value, tolerance = 1e-12)
  set.seed(1L)
  hs <- suppressMessages(HapSelect::haplotype_parent_selection(
    .hs_obj(fx$lg), strategy = "OHS", n_founders = 3L, popSize = 100L,
    maxiter = 100L, run = 25L, pmutation = 0.6, pcrossover = 0.6,
    maximize = TRUE, monitor = FALSE))
  expect_equal(hs$GA@fitnessValue, opt$value, tolerance = 1e-12)
  expect_equal(attr(sel, "ohss_fitness"), hs$GA@fitnessValue, tolerance = 1e-12)
})

# ── GA engine ─────────────────────────────────────────────────────────────────

test_that("the GA restores the caller's RNG stream and is seed-reproducible", {
  fx <- .ohss_fixture()
  set.seed(99L); before <- runif(1L)
  set.seed(99L)
  a <- ohss_selection(fx$lg, n_parents = 3L, method = "GA",
                      ga = list(max_iter = 30L, run = 10L), seed = 2L)
  after <- runif(1L)
  expect_equal(after, before)
  b <- ohss_selection(fx$lg, n_parents = 3L, method = "GA",
                      ga = list(max_iter = 30L, run = 10L), seed = 2L)
  expect_identical(as.character(a), as.character(b))
  expect_error(ohss_selection(fx$lg, 3L, method = "GA", ga = list(popsize = 10)),
               "unknown 'ga' entry: popsize")
  expect_error(ohss_selection(fx$lg, 3L, ga = list(p_mutation = 2)), "ga\\$p_mutation")
})

# ── the contract: defaults = the standard; truncation is inert by default ─────

test_that("every optional argument at its default is the standard OHS", {
  fx <- .ohss_fixture()
  d  <- ohss_selection(fx$lg, n_parents = 4L)
  e  <- ohss_selection(fx$lg, n_parents = 4L, level = "haplotype", strategy = "OHS",
                       method = "Greedy", ga = NULL, scale = 0, n_selection = -1L)
  expect_identical(d, e)
  expect_equal(attr(d, "ohss_fitness"), ohss_value(fx$lg, d))
  expect_length(d, 4L)
  expect_true(all(attr(d, "ohss_ranking")$kept))
})

test_that("scale only breaks ties at 0.001 and n_selection keeps the top of the ranking", {
  # S2 and S3 tie as the seed (row sums 6, 6); S3 has the larger total GEBV
  # (S2: 4+3+2+2 = 11; S3: 0+0+6+1 = 7) — no: S2 is larger, so the merit term
  # keeps S2 first; make S3's total larger instead.
  lg <- .toy(); lg[2L, S3.2 := 5]                 # S3 total = 11 -> row sum still 6
  lg[1L, S2.2 := 0]                               # S2 total = 4+0+2+2 = 8
  s0 <- ohss_selection(lg, n_parents = 2L)
  expect_equal(as.character(s0), c("S2", "S3"))   # tie -> first (S2) at scale 0
  s1 <- ohss_selection(lg, n_parents = 2L, scale = 0.001)
  expect_setequal(as.character(s1), c("S2", "S3"))
  expect_equal(as.character(s1)[1L], "S3")         # ranking puts S3 first
  # n_selection: three selected, two kept
  s2 <- ohss_selection(lg, n_parents = 3L, n_selection = 2L)
  expect_length(s2, 2L)
  r  <- attr(s2, "ohss_ranking")
  expect_equal(sum(r$kept), 2L)
  expect_equal(as.character(s2), r$Parent[r$kept])
  expect_error(ohss_selection(lg, 3L, n_selection = 1L), "at least 2")
  expect_error(ohss_selection(lg, 3L, scale = 2), "'scale'")
})

# ── pairs mode ────────────────────────────────────────────────────────────────

test_that("the pairs mode is the OHS pair engine labelled OHSS", {
  fx <- .ohss_fixture()
  a <- ohss_pair_selection(fx$lg, "families", top_founders = 4L)
  b <- ohs_pair_selection(fx$lg, "families", top_founders = 4L)
  expect_s3_class(a, "pair_selection")
  expect_equal(attr(a, "scheme"), "OHSS")
  expect_equal(attr(b, "scheme"), "OHS")
  data.table::setattr(a, "scheme", "OHS")
  expect_equal(a, b)
  expect_equal(nrow(a), choose(4L, 2L))
  # genotype level: the pseudo-haplotype table feeds the engine
  g <- haploStack:::.collapse_hap_to_geno(fx$lg)
  c <- ohss_pair_selection(g, "families", top_founders = 4L, level = "genotype")
  expect_equal(nrow(c), choose(4L, 2L))
})

# ── the driver ────────────────────────────────────────────────────────────────

test_that("scheme = 'OHSS' runs under both units and does not move the other schemes", {
  fx <- .ohss_fixture()
  run <- function(scheme, ...)
    run_stacking_simulation(fx$meta, fx$eff, scheme = scheme, replications = 1L,
                            select_cycles = 2L, top_founders = 4L,
                            num_offspring = 2L, metrics = "gebv", seed = 7L,
                            output_dir = NULL, verbose = FALSE, ...)
  r1 <- run("OHSS")
  expect_equal(unique(r1$summary$sel_scheme), "OHSS")
  expect_equal(nrow(r1$summary), 3L)
  expect_true(all(is.finite(r1$summary$mean_F1mean)))
  r2 <- run(c("TS", "OHSS"))
  expect_setequal(unique(r2$summary$sel_scheme), c("TS", "OHSS"))
  r3 <- run("TS")
  expect_equal(r2$summary[sel_scheme == "TS"], r3$summary)
  expect_equal(r2$plans[sel_scheme == "TS"], r3$plans)
  expect_equal(r2$summary[sel_scheme == "OHSS"], r1$summary)
  # pairs unit
  r4 <- run("OHSS", selection_unit = "pairs", pair_budget = "families")
  expect_equal(unique(r4$summary$sel_scheme), "OHSS")
  expect_equal(r4$summary$n_families[-1L], rep(choose(4L, 2L), 2L))
  # options reach the engine; bad ones fail before anything runs
  r5 <- run("OHSS", ohss_strategy = "OPV", ohss_scale = 0.001, ohss_n_selection = 3L)
  expect_equal(r5$summary$n_parents_used[-1L], rep(3L, 2L))
  expect_error(run("OHSS", ohss_strategy = "selfing"), "belongs to level")
  expect_error(run("OHSS", ohss_ga = list(bogus = 1)), "unknown 'ga' entry")
  # the default scheme vector is unchanged (no OHSS)
  expect_false("OHSS" %in% eval(formals(run_stacking_simulation)$scheme))
})
