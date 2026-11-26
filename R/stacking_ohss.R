# =============================================================================
# stacking_ohss.R
#
# The standard OHS-set ("OHSS", 0.8.9, thread #042): HapSelect's parent-
# selection methods reproduced inside haploStack as one isolated scheme beside
# TS / OHS / OCS / GBS. Same objectives, same search design, same defaults as
# HapSelect's haplotype_parent_selection() / local_gebv_parent_selection();
# nothing in R/stacking_ohs.R is touched (the two share only the column parser
# and, in the pairs mode, the pair engine).
#
# Objective (per block, blocks independent; the set's score is the sum):
#   haplotype level (one column per "<Sample>.<copy>")
#     "OHS"          best haplotype of one parent + best haplotype of ANOTHER
#                    parent  (= top-2 of the per-parent best values B[S, b])
#     "Haploid_OHS"  any two distinct haplotype rows of the set
#                    (= top-2 of all haplotype values of S in the block)
#     "OPV"          self-pairs allowed: 2 x the best haplotype of the set
#   genotype level (one column per sample; the value is turned into two equal
#   pseudo-haplotypes G / 2, as HapSelect does for its localGEBV methods)
#     "no_selfing"   max over pairs i != j of (G_i + G_j) / 2  (= the "OHS" rule
#                    on the pseudo-haplotypes)
#     "selfing"      i = j allowed: max over S of G          (= the "OPV" rule)
# These are HapSelect's fitness_haplotype() / fitness_localGEBV(), evaluated in
# closed form (a column-wise top-2) instead of by enumerating pairs; the numbers
# are the same (test-stacking-ohss.R pins the parity).
#
# Search:
#   "Greedy" (default)  seed = the parent with the largest row sum of its best
#                       haplotypes; every later pick = the parent whose addition
#                       gives the largest set fitness (closed form, deterministic)
#   "GA"                HapSelect's design: founder-index chromosomes, its
#                       population / mutation / repair-crossover operators,
#                       GA::ga's linear-rank selection, 5 % elitism and the `run`
#                       flat-iterations stop; re-implemented here (no GA
#                       dependency). The caller's RNG stream is restored.
#
# In-parent truncation (parental mode; owner request 2026-11-25; inert by
# default): `scale` adds scale x the parent's total local GEBV to the fitness
# (search) and to the within-set ranking; `n_selection` keeps the top so many
# of the ranked set for the crossing design. With every optional argument at
# its default the scheme IS the standard OHS: HapSelect's objective, every
# selected parent crossed.
#
# Pairs mode (selection_unit = "pairs"): the standard has no cross-design form,
# so ohss_pair_selection() hands the job to the current pair engine,
# ohs_pair_selection(), exactly as the OHS scheme does — documented as
# haploStack's cross design, not part of the standard.
#
# Functions:
#   ohss_selection()       exported: the parental scheme
#   ohss_pair_selection()  exported: the pairs mode (delegates)
#   ohss_value()           exported: score any parent set (NULL = the ceiling)
#   .ohss_*()              internals (table, arrays, fitness, greedy, GA, args)
# =============================================================================

OHSS_STRATEGIES <- list(haplotype = c("OHS", "Haploid_OHS", "OPV"),
                        genotype  = c("no_selfing", "selfing"))

.ohss_ga_defaults <- function()
  list(pop_size = 100L, max_iter = 500L, run = 50L, p_mutation = 0.6,
       p_crossover = 0.6)


# ---------------------------------------------------------------------------
# Exported — the parental scheme
# ---------------------------------------------------------------------------

#' Standard OHS-set selection of parents (HapSelect's methods in haploStack)
#'
#' Selects \code{n_parents} candidates by the \emph{standard} Optimal Haplotype
#' Selection of Kemper et al. (2012) as implemented in HapSelect — an isolated
#' scheme (\code{"OHSS"}) beside haploStack's own OHS engines
#' (\code{\link{ohs_selection}}), with HapSelect's objectives, search design and
#' defaults. With every optional argument at its default the call runs the
#' exact standard OHS: the objective is HapSelect's \code{"OHS"} fitness and
#' every selected parent goes on to the crossing design.
#'
#' @section Objectives (per block, summed over blocks):
#' At \code{level = "haplotype"} (one column per \code{"<Sample>.<copy>"}):
#' \describe{
#'   \item{\code{"OHS"} (default)}{the best haplotype of one parent plus the
#'     best haplotype of \emph{another} parent — the cross-parent rule, the
#'     only strategy with that constraint.}
#'   \item{\code{"Haploid_OHS"}}{any two distinct haplotypes of the set, both
#'     possibly from one parent (Kemper's "ultimate genotype"; equals the
#'     block-elite limit of \code{\link{ohs_selection}}).}
#'   \item{\code{"OPV"}}{self-pairs allowed: twice the set's best haplotype.}
#' }
#' At \code{level = "genotype"} (one column per sample) the value \code{G} of a
#' sample becomes two equal pseudo-haplotypes \code{G / 2}, as HapSelect does,
#' and the strategies are \code{"no_selfing"} (default; \code{max (G_i + G_j) /
#' 2} over pairs of distinct parents = the \code{"OHS"} rule) and
#' \code{"selfing"} (\code{i = j} allowed = the \code{"OPV"} rule). A
#' haplotype-level table given at this level is first summed per sample. A
#' genotype-level table given at \code{level = "haplotype"} is refused. A
#' missing value never contributes to a block.
#'
#' @section Search:
#' \code{method = "Greedy"} (default) is deterministic and exact in its gains:
#' the first parent is the one with the largest sum of best haplotypes over the
#' blocks; every later pick is the parent whose addition gives the largest set
#' fitness. \code{method = "GA"} is HapSelect's genetic algorithm — founder-index
#' chromosomes, its population, mutation and repair-crossover operators,
#' linear-rank selection, 5 \% elitism and the stop after \code{run} iterations
#' without improvement — re-implemented here without the \pkg{GA} dependency;
#' \code{ga} carries HapSelect's sub-parameters under its defaults
#' (\code{pop_size = 100}, \code{max_iter = 500}, \code{run = 50},
#' \code{p_mutation = 0.6}, \code{p_crossover = 0.6}). The caller's RNG stream
#' is restored on exit, as in the other engines.
#'
#' @section In-parent truncation:
#' Two optional controls, inert by default, add selection power to the standard
#' without changing it: \code{scale} in \code{[0, 1]} (default \code{0};
#' \code{0.001} is the normal non-zero setting) is the weight of a parent's
#' total local GEBV added to the fitness the search maximises
#' (\code{fitness(S) + scale * mean(gebv over S)}) and to the within-set
#' ranking; \code{n_selection} (default \code{-1} = keep every selected parent)
#' keeps the top so many of the ranked set (at least 2) for the crossing
#' design. A parent's rank is its contribution — the fitness lost when it is
#' removed from the set — plus \code{scale} times its total GEBV, ties broken by
#' the GEBV. With \code{scale = 0} and \code{n_selection = -1} the set and its
#' order are the search's own.
#'
#' @param localgebv Local GEBV table: \code{Block} plus one column per
#'   \code{"<Sample>.<copy>"} (haplotype level, the output of
#'   \code{compute_profile_localgebv(level = "haplotype")}) or per sample
#'   (genotype level).
#' @param n_parents Integer number of parents to select. Default \code{8}.
#' @param level \code{"haplotype"} (default) or \code{"genotype"}.
#' @param strategy One of HapSelect's strategy names for the level (see the
#'   section above). \code{NULL} (default) = \code{"OHS"} at the haplotype
#'   level, \code{"no_selfing"} at the genotype level.
#' @param method \code{"Greedy"} (default) or \code{"GA"}.
#' @param ga Named list of GA sub-parameters; missing entries take HapSelect's
#'   defaults (see the section above).
#' @param scale Weight in \code{[0, 1]} of the total-GEBV term. Default \code{0}.
#' @param n_selection Parents kept after the ranking; \code{-1} (default) keeps
#'   all, otherwise an integer of at least 2.
#' @param seed Random seed for the GA. Default \code{42L}.
#' @param verbose Logical; print GA progress every 50 iterations. Default
#'   \code{FALSE}.
#'
#' @return A character vector of selected sample names, with attributes
#'   \code{ohss_fitness} (the set's objective, without the GEBV term),
#'   \code{ohss_level}, \code{ohss_strategy}, \code{ohss_method} and
#'   \code{ohss_ranking} (a \code{data.table}: \code{Parent},
#'   \code{contribution}, \code{gebv}, \code{score}, \code{rank}, \code{kept}).
#'
#' @references Kemper, K. E. et al. (2012) Genetics Selection Evolution 44:4.
#'   HapSelect: \url{https://github.com/wrshf7/HapSelect}.
#' @seealso \code{\link{ohss_value}}, \code{\link{ohss_pair_selection}},
#'   \code{\link{ohs_selection}}, \code{\link{run_stacking_simulation}}
#' @examples
#' lg <- data.frame(Block = c("b1", "b2"),
#'                  S1.1 = c(5, 0), S1.2 = c(1, 0),
#'                  S2.1 = c(4, 2), S2.2 = c(3, 2),
#'                  S3.1 = c(0, 6), S3.2 = c(0, 1))
#' ohss_selection(lg, n_parents = 2)                    # S2, S3 (fitness 12)
#' ohss_value(lg, c("S1", "S2"))                        # 11
#' ohss_value(lg)                                       # the ceiling, 17
#' ohss_value(lg, c("S1", "S2"), strategy = "Haploid_OHS")  # 13
#' @export
ohss_selection <- function(localgebv,
                           n_parents   = 8L,
                           level       = c("haplotype", "genotype"),
                           strategy    = NULL,
                           method      = c("Greedy", "GA"),
                           ga          = NULL,
                           scale       = 0,
                           n_selection = -1L,
                           seed        = 42L,
                           verbose     = FALSE) {
  a   <- .ohss_check_args(level, strategy, method, ga, scale, n_selection,
                          caller = "ohss_selection")
  tab <- .ohss_hap_table(localgebv, a$level, caller = "ohss_selection")
  arr <- .ohss_arrays(tab)
  n   <- length(arr$samples)
  if (!is.numeric(n_parents) || length(n_parents) != 1L || is.na(n_parents) ||
      n_parents < 1)
    stop("ohss_selection: 'n_parents' must be a single positive integer.")
  n_parents <- as.integer(n_parents)

  rule <- .ohss_rule(a$level, a$strategy)
  gebv <- .stk_total_gebv(tab)[arr$samples]
  fit0 <- .ohss_fit_factory(arr, rule)
  fit  <- if (a$scale > 0)
    function(idx) fit0(idx) + a$scale * mean(gebv[idx]) else fit0

  if (n_parents >= n) {
    idx <- seq_len(n)
  } else if (a$method == "Greedy") {
    idx <- .ohss_greedy(arr, rule, n_parents, scale = a$scale, gebv = gebv)
  } else {
    idx <- .ohss_ga(fit, n, n_parents, ga = a$ga, seed = seed,
                    verbose = verbose)
  }

  # Within-set ranking: contribution (fitness lost without the parent) plus
  # the merit term; ties by GEBV.
  k    <- length(idx)
  full <- fit0(idx)
  contrib <- if (k >= 2L)
    vapply(seq_len(k), function(i) full - fit0(idx[-i]), numeric(1L))
  else full
  score <- contrib + a$scale * gebv[idx]
  ord   <- order(-score, -gebv[idx])
  kept  <- rep(TRUE, k)
  if (a$n_selection > 0L && a$n_selection < k)
    kept[ord[(a$n_selection + 1L):k]] <- FALSE
  ranking <- data.table(Parent = arr$samples[idx], contribution = contrib,
                        gebv = unname(gebv[idx]), score = score,
                        rank = match(seq_len(k), ord), kept = kept)

  truncating <- a$scale > 0 || a$n_selection > 0L
  out_idx <- if (truncating) idx[ord][kept[ord]] else idx
  sel <- arr$samples[out_idx]
  attr(sel, "ohss_fitness")  <- fit0(out_idx)
  attr(sel, "ohss_level")    <- a$level
  attr(sel, "ohss_strategy") <- a$strategy
  attr(sel, "ohss_method")   <- a$method
  attr(sel, "ohss_ranking")  <- ranking[order(ranking$rank), ]
  sel
}


#' Score a parent set on the standard OHS objective
#'
#' The fitness HapSelect's \code{fitness_haplotype()} /
#' \code{fitness_localGEBV()} would return for the set, in closed form (see
#' \code{\link{ohss_selection}}). With \code{parents = NULL} every sample of
#' the table is the set: the population ceiling of the objective, which no
#' subset can exceed.
#'
#' @inheritParams ohss_selection
#' @param parents Character vector of sample names, or \code{NULL} for all.
#' @return A single number.
#' @seealso \code{\link{ohss_selection}}
#' @export
ohss_value <- function(localgebv, parents = NULL,
                       level = c("haplotype", "genotype"), strategy = NULL) {
  a   <- .ohss_check_args(level, strategy, "Greedy", NULL, 0, -1L,
                          caller = "ohss_value")
  tab <- .ohss_hap_table(localgebv, a$level, caller = "ohss_value")
  arr <- .ohss_arrays(tab)
  idx <- if (is.null(parents)) seq_along(arr$samples) else {
    idx <- match(unique(as.character(parents)), arr$samples)
    if (anyNA(idx))
      stop("ohss_value: parent(s) not in the table: ",
           paste(unique(as.character(parents))[is.na(idx)], collapse = ", "))
    idx
  }
  .ohss_fit_factory(arr, .ohss_rule(a$level, a$strategy))(idx)
}


#' Standard OHS-set in the pairs mode (haploStack's cross design)
#'
#' The standard OHS is a parental-level method: HapSelect has no cross-design
#' form and the pairs mode of OHSS is \strong{not part of the standard}. Under
#' \code{selection_unit = "pairs"} the scheme hands the job to haploStack's
#' current pair engine, \code{\link{ohs_pair_selection}} — families ranked by
#' their own stacking ceiling under the pair budget, \code{max_use} and
#' \code{overshoot} — exactly as the OHS scheme does, and returns its result
#' labelled \code{"OHSS"}. The in-parent truncation of
#' \code{\link{ohss_selection}} does not apply here. When a cross-design form
#' of OHS lands it is inherited by this mode without a change to OHSS.
#'
#' @inheritParams ohs_pair_selection
#' @param level \code{"haplotype"} (default) or \code{"genotype"}; a
#'   genotype-level table is turned into two equal pseudo-haplotypes per sample
#'   before the pair engine runs (see \code{\link{ohss_selection}}).
#' @return A \code{"pair_selection"} \code{data.table} (see
#'   \code{\link{ohs_pair_selection}}) with \code{attr(, "scheme") = "OHSS"}.
#' @seealso \code{\link{ohss_selection}}, \code{\link{ohs_pair_selection}}
#' @export
ohss_pair_selection <- function(localgebv,
                                pair_budget   = c("families", "parents"),
                                top_founders  = 8L,
                                allow_selfing = FALSE,
                                level         = c("haplotype", "genotype"),
                                ohs_method    = c("GA_pairwise", "Greedy"),
                                elite_ratio   = 1,
                                elite_level   = c("pair", "block"),
                                shortlist_families = NULL,
                                max_use       = Inf,
                                overshoot     = c("skip", "stop"),
                                ploidy        = NULL,
                                pop_size      = 100L,
                                n_generations = 200L,
                                mutation_rate = 0.1,
                                seed          = 42L) {
  level <- match.arg(level)
  tab   <- .ohss_hap_table(localgebv, level, caller = "ohss_pair_selection")
  out <- ohs_pair_selection(tab, pair_budget = pair_budget,
                            top_founders = top_founders,
                            allow_selfing = allow_selfing,
                            ohs_method = ohs_method, elite_ratio = elite_ratio,
                            elite_level = elite_level,
                            shortlist_families = shortlist_families,
                            max_use = max_use, overshoot = overshoot,
                            ploidy = ploidy, pop_size = pop_size,
                            n_generations = n_generations,
                            mutation_rate = mutation_rate, seed = seed)
  data.table::setattr(out, "scheme", "OHSS")
  out
}


# ---------------------------------------------------------------------------
# Internal — arguments
# ---------------------------------------------------------------------------

# Validates and normalises the scheme's arguments (shared with the driver).
# Returns list(level, strategy, method, ga, scale, n_selection).
.ohss_check_args <- function(level, strategy, method, ga, scale, n_selection,
                             caller = "ohss_selection") {
  level  <- match.arg(level, c("haplotype", "genotype"))
  method <- match.arg(method, c("Greedy", "GA"))
  allowed <- OHSS_STRATEGIES[[level]]
  if (is.null(strategy)) strategy <- allowed[1L]
  if (!is.character(strategy) || length(strategy) != 1L ||
      !strategy %in% allowed) {
    other <- setdiff(names(OHSS_STRATEGIES), level)
    hint  <- if (is.character(strategy) && length(strategy) == 1L &&
                 strategy %in% OHSS_STRATEGIES[[other]])
      paste0(" (\"", strategy, "\" belongs to level = \"", other, "\")") else ""
    stop(caller, ": 'strategy' at level = \"", level, "\" must be one of ",
         paste0("\"", allowed, "\"", collapse = ", "), hint, ".", call. = FALSE)
  }
  defaults <- .ohss_ga_defaults()
  if (is.null(ga)) ga <- list()
  if (!is.list(ga) || (length(ga) && is.null(names(ga))))
    stop(caller, ": 'ga' must be a named list.", call. = FALSE)
  bad <- setdiff(names(ga), names(defaults))
  if (length(bad))
    stop(caller, ": unknown 'ga' entr", if (length(bad) > 1L) "ies: " else "y: ",
         paste(bad, collapse = ", "), ". Valid: ",
         paste(names(defaults), collapse = ", "), ".", call. = FALSE)
  ga <- utils::modifyList(defaults, ga)
  for (nm in c("pop_size", "max_iter", "run")) {
    v <- ga[[nm]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 1)
      stop(caller, ": ga$", nm, " must be a single positive integer.",
           call. = FALSE)
    ga[[nm]] <- as.integer(v)
  }
  for (nm in c("p_mutation", "p_crossover")) {
    v <- ga[[nm]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 0 || v > 1)
      stop(caller, ": ga$", nm, " must be a single number in [0, 1].",
           call. = FALSE)
  }
  if (!is.numeric(scale) || length(scale) != 1L || is.na(scale) ||
      scale < 0 || scale > 1)
    stop(caller, ": 'scale' must be a single number in [0, 1].", call. = FALSE)
  if (!is.numeric(n_selection) || length(n_selection) != 1L ||
      is.na(n_selection) || (n_selection != -1 && n_selection < 2))
    stop(caller, ": 'n_selection' must be -1 (keep every selected parent) or ",
         "an integer of at least 2.", call. = FALSE)
  list(level = level, strategy = strategy, method = method, ga = ga,
       scale = as.numeric(scale), n_selection = as.integer(n_selection))
}

# The internal rule a (level, strategy) pair maps onto:
#   "cross"  top-2 of the per-parent best values   (OHS, no_selfing)
#   "rows"   top-2 of all haplotype rows            (Haploid_OHS)
#   "self"   2 x the best value                     (OPV, selfing)
.ohss_rule <- function(level, strategy) {
  switch(strategy,
         OHS = "cross", no_selfing = "cross",
         Haploid_OHS = "rows",
         OPV = "self", selfing = "self",
         stop(".ohss_rule: unknown strategy '", strategy, "'."))
}


# ---------------------------------------------------------------------------
# Internal — the haplotype-level table the engines run on
# ---------------------------------------------------------------------------

# Returns a wide data.table "Block" + "<Sample>.<copy>" columns, whatever the
# level: at "haplotype" the table must already have copy suffixes; at
# "genotype" a per-sample table becomes two pseudo-haplotypes G / 2 (a
# haplotype-level table is first summed per sample).
.ohss_hap_table <- function(localgebv, level, caller = "ohss_selection") {
  dt <- as.data.table(localgebv)
  if (!"Block" %in% names(dt))
    stop(caller, ": 'localgebv' must have a 'Block' column.", call. = FALSE)
  cols <- setdiff(names(dt), "Block")
  if (!length(cols))
    stop(caller, ": 'localgebv' has no sample columns.", call. = FALSE)
  has_idx <- grepl("\\.[0-9]+$", cols)
  if (level == "haplotype") {
    if (!all(has_idx))
      stop(caller, ": level = \"haplotype\" needs one column per haplotype ",
           "copy (\"<Sample>.<copy>\"); the table has one column per sample",
           if (any(has_idx)) " for some samples" else "",
           ". Use level = \"genotype\", or compute_profile_localgebv(level = ",
           "\"haplotype\").", call. = FALSE)
    return(dt)
  }
  # genotype level
  if (any(has_idx)) dt <- .collapse_hap_to_geno(dt)
  cols <- setdiff(names(dt), "Block")
  out  <- data.table(Block = dt$Block)
  for (s in cols) {
    half <- as.numeric(dt[[s]]) / 2
    out[, (paste0(s, ".1")) := half]
    out[, (paste0(s, ".2")) := half]
  }
  out
}

# Per-sample arrays from the haplotype table: B[sample, block] = the best
# haplotype value (-Inf when every copy is missing), A2[sample, block, 1:2] =
# the two best (-Inf padded). Missing values are dropped, never scored.
.ohss_arrays <- function(tab) {
  cols    <- setdiff(names(tab), "Block")
  base    <- sub("\\.[0-9]+$", "", cols)
  samples <- unique(base)
  n  <- length(samples); nb <- nrow(tab)
  B  <- matrix(-Inf, n, nb, dimnames = list(samples, NULL))
  A2 <- array(-Inf, dim = c(n, nb, 2L))
  for (s in seq_len(n)) {
    sc <- cols[base == samples[s]]
    t1 <- rep(-Inf, nb); t2 <- rep(-Inf, nb)
    for (cc in sc) {
      v <- as.numeric(tab[[cc]])
      v[is.na(v)] <- -Inf
      t2 <- pmin(pmax(v, t2), t1)
      t1 <- pmax(t1, v)
    }
    B[s, ] <- t1
    A2[s, , 1L] <- t1
    A2[s, , 2L] <- t2
  }
  list(B = B, A2 = A2, samples = samples, blocks = tab$Block, n = n, nb = nb)
}


# ---------------------------------------------------------------------------
# Internal — fitness in closed form
# ---------------------------------------------------------------------------

# Column-wise top-2 over the rows of a matrix (rows = candidates, cols =
# blocks), by the running update   t2 <- min(max(r, t2), t1); t1 <- max(t1, r).
.ohss_top2 <- function(m) {
  nb <- ncol(m)
  t1 <- rep(-Inf, nb); t2 <- rep(-Inf, nb)
  for (r in seq_len(nrow(m))) {
    v  <- m[r, ]
    t2 <- pmin(pmax(v, t2), t1)
    t1 <- pmax(t1, v)
  }
  list(t1 = t1, t2 = t2)
}

.ohss_finite_sum <- function(x) sum(x[is.finite(x)])

# fit(idx) -> the set objective for the sample indices idx (maximise), the
# number HapSelect's fitness functions return: 0 for a set too small to form
# a pair under the rule.
.ohss_fit_factory <- function(arr, rule) {
  B <- arr$B; A2 <- arr$A2
  switch(rule,
    cross = function(idx) {
      if (length(idx) < 2L) return(0)
      tt <- .ohss_top2(B[idx, , drop = FALSE])
      .ohss_finite_sum(tt$t1) + .ohss_finite_sum(tt$t2)
    },
    rows = function(idx) {
      if (length(idx) < 1L) return(0)
      m <- rbind(matrix(A2[idx, , 1L], nrow = length(idx)),
                 matrix(A2[idx, , 2L], nrow = length(idx)))
      tt <- .ohss_top2(m)
      .ohss_finite_sum(tt$t1) + .ohss_finite_sum(tt$t2)
    },
    self = function(idx) {
      if (length(idx) < 1L) return(0)
      t1 <- .ohss_top2(B[idx, , drop = FALSE])$t1
      2 * .ohss_finite_sum(t1)
    },
    stop(".ohss_fit_factory: unknown rule '", rule, "'."))
}


# ---------------------------------------------------------------------------
# Internal — greedy
# ---------------------------------------------------------------------------

# Seed = the largest row sum of best haplotypes; every later pick = the
# candidate whose addition gives the largest fitness (+ scale x mean GEBV),
# evaluated for every remaining candidate at once from the set's running
# per-block top values. Returns indices in pick order.
.ohss_greedy <- function(arr, rule, n_select, scale = 0, gebv = NULL) {
  B <- arr$B; A2 <- arr$A2; n <- arr$n; nb <- arr$nb
  if (n_select >= n) return(seq_len(n))
  B0 <- B; B0[!is.finite(B0)] <- 0
  selected  <- which.max(rowSums(B0))
  remaining <- setdiff(seq_len(n), selected)
  fin <- function(m) { m[!is.finite(m)] <- 0; m }

  while (length(selected) < n_select) {
    m  <- length(remaining)
    if (rule == "rows") {
      S  <- .ohss_top2(rbind(matrix(A2[selected, , 1L], nrow = length(selected)),
                             matrix(A2[selected, , 2L], nrow = length(selected))))
      T1 <- matrix(rep(S$t1, each = m), m); T2 <- matrix(rep(S$t2, each = m), m)
      c1 <- matrix(A2[remaining, , 1L], m); c2 <- matrix(A2[remaining, , 2L], m)
      top1 <- pmax(T1, c1)
      top2 <- pmax(pmin(T1, c1), pmax(T2, c2))
      f <- rowSums(fin(top1) + fin(top2))
    } else {
      S  <- .ohss_top2(B[selected, , drop = FALSE])
      T1 <- matrix(rep(S$t1, each = m), m)
      C  <- B[remaining, , drop = FALSE]
      if (rule == "cross") {
        T2   <- matrix(rep(S$t2, each = m), m)
        top1 <- pmax(C, T1)
        top2 <- pmin(pmax(C, T2), T1)
        f <- rowSums(fin(top1) + fin(top2))
      } else {                                   # self
        f <- 2 * rowSums(fin(pmax(C, T1)))
      }
    }
    if (scale > 0) {
      k <- length(selected)
      f <- f + scale * (sum(gebv[selected]) + gebv[remaining]) / (k + 1L)
    }
    best      <- remaining[which.max(f)]
    selected  <- c(selected, best)
    remaining <- setdiff(remaining, best)
  }
  selected
}


# ---------------------------------------------------------------------------
# Internal — the genetic algorithm (HapSelect's design)
# ---------------------------------------------------------------------------

# HapSelect runs GA::ga(type = "real-valued") on founder-index chromosomes with
# its own population / mutation / crossover operators; GA::ga supplies
# linear-rank selection (gareal_lsSelection), elitism = max(1, round(0.05 *
# popSize)) and the stop when the best fitness has not improved for `run`
# iterations. The same loop, written out here; `fit` is evaluated on the
# chromosome as a set of indices. The caller's RNG stream is restored.
.ohss_ga <- function(fit, n, n_select, ga = .ohss_ga_defaults(), seed = 42L,
                     verbose = FALSE) {
  if (n_select >= n) return(seq_len(n))
  pop_size <- ga$pop_size; max_iter <- ga$max_iter; run_stop <- ga$run
  p_mut <- ga$p_mutation; p_cx <- ga$p_crossover
  elitism <- max(1L, as.integer(round(pop_size * 0.05)))
  eps <- sqrt(.Machine$double.eps)

  old_seed <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv()) else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(list = ".Random.seed", envir = globalenv())
    } else assign(".Random.seed", old_seed, envir = globalenv())
  }, add = TRUE)
  if (!is.null(seed)) set.seed(seed)

  # custom_population
  Pop <- t(replicate(pop_size, sample(seq_len(n), n_select, replace = FALSE)))
  if (n_select == 1L) Pop <- matrix(Pop, ncol = 1L)
  Fitness <- rep(NA_real_, pop_size)
  best_hist <- numeric(0)
  run_count <- 1L

  # custom_mutation (one chromosome)
  mutate <- function(sol) {
    pos <- sample(seq_along(sol), 1L)
    available <- setdiff(seq_len(n), sol)
    if (length(available) > 0L) sol[pos] <- sample(available, 1L)
    sol
  }
  # custom_crossover (two parents -> two repaired children + their fitness)
  repair <- function(child) {
    child <- unique(child)
    if (length(child) > n_select) child <- sample(child, n_select)
    if (length(child) < n_select) {
      available <- setdiff(seq_len(n), child)
      child <- c(child, sample(available, n_select - length(child)))
    }
    child
  }
  crossover <- function(p1, p2) {
    take1 <- sample(seq_along(p1), ceiling(length(p1) / 2))
    take2 <- sample(seq_along(p2), ceiling(length(p2) / 2))
    child1 <- repair(unique(c(p1[take1], p2)))
    child2 <- repair(unique(c(p2[take2], p1)))
    children <- rbind(child1, child2)
    list(children = children, fitness = apply(children, 1L, fit))
  }
  # gareal_lsSelection (linear-rank scaling, then sampling with replacement)
  ls_select <- function(f) {
    fmin <- min(f, na.rm = TRUE)
    if (fmin < 0) { f <- f - fmin; fmin <- min(f, na.rm = TRUE) }
    fave <- mean(f, na.rm = TRUE); fmax <- max(f, na.rm = TRUE)
    sfactor <- 2
    if (fmin > (sfactor * fave - fmax) / (sfactor - 1)) {
      delta <- fmax - fave
      a <- (sfactor - 1) * fave / delta
      b <- fave * (fmax - sfactor * fave) / delta
    } else {
      delta <- fave - fmin
      a <- fave / delta
      b <- -1 * fmin * fave / delta
    }
    fscaled <- a * f + b
    prob <- abs(fscaled) / sum(abs(fscaled), na.rm = TRUE)
    prob[is.na(prob)] <- eps
    prob <- pmin(pmax(0, prob / sum(prob)), 1)
    sample(seq_len(pop_size), size = pop_size, prob = prob, replace = TRUE)
  }

  for (iter in seq_len(max_iter)) {
    for (i in seq_len(pop_size)) if (is.na(Fitness[i])) Fitness[i] <- fit(Pop[i, ])
    best_hist <- c(best_hist, max(Fitness, na.rm = TRUE))
    if (verbose && iter %% 50L == 0L)
      message("  OHSS-GA iter ", iter, " — best fitness = ",
              format(best_hist[iter], digits = 6L))
    if (iter > 1L)
      run_count <- sum(rev(best_hist) >= (max(best_hist, na.rm = TRUE) - eps))
    if (run_count >= run_stop) break
    if (iter == max_iter) break

    ord <- order(Fitness, decreasing = TRUE)
    PopSorted <- Pop[ord, , drop = FALSE]
    FitnessSorted <- Fitness[ord]

    sel <- ls_select(Fitness)
    Pop <- Pop[sel, , drop = FALSE]; Fitness <- Fitness[sel]

    if (p_cx > 0) {
      nmating <- floor(pop_size / 2)
      mating  <- matrix(sample(seq_len(2 * nmating), size = 2 * nmating), ncol = 2L)
      for (i in seq_len(nmating)) {
        if (p_cx > runif(1L)) {
          parents <- mating[i, ]
          cx <- crossover(Pop[parents[1L], ], Pop[parents[2L], ])
          Pop[parents, ] <- cx$children
          Fitness[parents] <- cx$fitness
        }
      }
    }
    if (p_mut > 0) {
      for (i in seq_len(pop_size)) {
        if (p_mut > runif(1L)) {
          Pop[i, ] <- mutate(Pop[i, ])
          Fitness[i] <- NA_real_
        }
      }
    }
    if (elitism > 0L) {
      ord <- order(Fitness, na.last = TRUE)
      u   <- which(!duplicated(PopSorted, MARGIN = 1L))
      ne  <- min(elitism, length(u))
      Pop[ord[seq_len(ne)], ] <- PopSorted[u[seq_len(ne)], , drop = FALSE]
      Fitness[ord[seq_len(ne)]] <- FitnessSorted[u[seq_len(ne)]]
    }
  }
  for (i in seq_len(pop_size)) if (is.na(Fitness[i])) Fitness[i] <- fit(Pop[i, ])
  best <- Pop[which.max(Fitness), ]
  sort(as.integer(best))
}
