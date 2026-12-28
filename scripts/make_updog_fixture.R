#!/usr/bin/env Rscript
# Writes tests/fixtures/updog_reference.json: values computed by updog that
# tests/test_call.py compares the model of madcats call against, so that the
# tests run without R.
#
# Usage (from the repository root, with updog installed):
#   Rscript scripts/make_updog_fixture.R
#
# updog (Gerard et al. 2018) implements the same two-allele read model as
# madcats call and two of the same genotype priors, so its numbers are an
# independent check.  The fixture holds updog's numbers for each:
#   read_model  the beta-binomial log-probability of read counts for every
#               dosage, with a sequencing error, an allelic bias and an
#               overdispersion (updog's dbetabinom at xi_fun).
#   bb_prior    the beta-binomial genotype distribution (updog's model "bb"),
#               which is the prior of madcats call at an inbreeding F of 0 or
#               more.
#   hw_markers  complete updog fits (flexdog_full, model "hw") of simulated
#               read counts with the sequencing error, the bias and the
#               overdispersion held fixed.  madcats call must give the same
#               posteriors at the same read model with its F held at 0.
# updog's bias is that of the alternate allele against the reference allele:
# with bias h a reference share p of the reads becomes p / (h (1 - p) + p).
# The committed JSON was made with the updog version recorded inside it.

suppressMessages(library(updog))

# madcats call gives the overdispersion as the sum of the two beta-binomial
# shape parameters; updog as rho = 1 / (that sum + 1).
updog_overdispersion <- function(overdispersion) 1 / (overdispersion + 1)

read_case <- function(ploidy, reference_reads, depth, sequencing_error, overdispersion, bias) {
  list(ploidy = ploidy, reference_reads = reference_reads, depth = depth, sequencing_error = sequencing_error,
       overdispersion = overdispersion, bias = bias)
}
read_cases <- list(
  read_case(2L, 7L,   20L,   0.002,  50,  1),
  read_case(2L, 0L,   35L,   0.01,   9,   1),
  read_case(4L, 31L,  40L,   0.002,  50,  1),
  read_case(4L, 1L,   12L,   0.0005, 200, 1),
  read_case(6L, 60L,  180L,  0.005,  30,  1),
  read_case(8L, 900L, 2400L, 0.003,  100, 1),
  read_case(3L, 5L,   5L,    0.002,  40,  1),
  read_case(2L, 7L,   20L,   0.002,  50,  0.5),
  read_case(2L, 34L,  35L,   0.01,   9,   3),
  read_case(4L, 31L,  40L,   0.002,  50,  1.8),
  read_case(6L, 60L,  180L,  0.005,  30,  0.4),
  read_case(8L, 900L, 2400L, 0.003,  100, 1.3)
)
read_model <- lapply(read_cases, function(case) {
  reference_share <- (0:case$ploidy) / case$ploidy
  expected <- updog:::xi_fun(p = reference_share, eps = case$sequencing_error, h = case$bias)
  case$log_probability_by_reference_dosage <- vapply(expected, function(share) {
    dbetabinom(x = case$reference_reads, size = case$depth, mu = share,
               rho = updog_overdispersion(case$overdispersion), log = TRUE)
  }, 0)
  case
})

prior_cases <- list(
  list(ploidy = 2L, reference_frequency = 0.3,  inbreeding = 0.25),
  list(ploidy = 4L, reference_frequency = 0.5,  inbreeding = 0.1),
  list(ploidy = 4L, reference_frequency = 0.05, inbreeding = 0.9),
  list(ploidy = 6L, reference_frequency = 0.7,  inbreeding = 0.5),
  list(ploidy = 8L, reference_frequency = 0.2,  inbreeding = 0.02)
)
bb_prior <- lapply(prior_cases, function(case) {
  case$probability_by_reference_dosage <- vapply(0:case$ploidy, function(dosage) {
    dbetabinom(x = dosage, size = case$ploidy, mu = case$reference_frequency, rho = case$inbreeding, log = FALSE)
  }, 0)
  case
})

# Simulated read counts of the reference allele at random-mating proportions.
set.seed(20261211)
simulate <- function(ploidy, samples, reference_frequency, overdispersion, sequencing_error, bias = 1) {
  dosages <- rbinom(samples, ploidy, reference_frequency)
  depth <- sample(8:90, samples, replace = TRUE)
  expected <- updog:::xi_fun(p = dosages / ploidy, eps = sequencing_error, h = bias)
  list(ploidy = ploidy, overdispersion = overdispersion, sequencing_error = sequencing_error, bias = bias,
       reference_reads = rbetabinom(samples, depth, expected, updog_overdispersion(overdispersion)),
       depth = depth)
}
# The markers with a bias are simulated last so that the others keep their random draws.
marker_sets <- list(
  diploid = simulate(2L, 60, 0.35, 60, 0.002),
  tetraploid = simulate(4L, 80, 0.6, 40, 0.005),
  tetraploid_rare_allele = simulate(4L, 80, 0.95, 40, 0.005),
  hexaploid = simulate(6L, 80, 0.45, 80, 0.002),
  octoploid = simulate(8L, 90, 0.3, 100, 0.001),
  diploid_bias_2 = simulate(2L, 60, 0.5, 60, 0.002, bias = 2),
  tetraploid_bias_0.6 = simulate(4L, 80, 0.4, 40, 0.005, bias = 0.6),
  hexaploid_bias_1.7 = simulate(6L, 80, 0.55, 80, 0.002, bias = 1.7)
)
hw_markers <- lapply(names(marker_sets), function(name) {
  data <- marker_sets[[name]]
  fit <- flexdog_full(refvec = data$reference_reads, sizevec = data$depth, ploidy = data$ploidy,
                      model = "hw", verbose = FALSE, seq = data$sequencing_error, bias = data$bias,
                      od = updog_overdispersion(data$overdispersion),
                      update_bias = FALSE, update_seq = FALSE, update_od = FALSE, itermax = 20000, tol = 1e-13)
  c(list(name = name), data, list(
    reference_frequency = fit$par$alpha,
    reference_dosages = as.vector(fit$geno),
    posteriors = lapply(seq_len(nrow(fit$postmat)), function(row) as.vector(fit$postmat[row, ])),
    max_posterior = as.vector(fit$maxpostprob),
    proportion_misgenotyped = fit$prop_mis))
})

# Minimal JSON writer, so the script needs no package beyond updog.
to_json <- function(value) {
  if (is.list(value)) {
    if (is.null(names(value))) {
      return(paste0("[", paste(vapply(value, to_json, ""), collapse = ","), "]"))
    }
    fields <- vapply(names(value), function(name) {
      paste0("\"", name, "\":", to_json(value[[name]]))
    }, "")
    return(paste0("{", paste(fields, collapse = ","), "}"))
  }
  if (is.character(value)) {
    text <- paste0("\"", value, "\"")
  } else {
    text <- ifelse(is.na(value), "null", sprintf("%.17g", value))
  }
  if (length(value) == 1) text else paste0("[", paste(text, collapse = ","), "]")
}

fixture <- list(
  updog_version = as.character(packageVersion("updog")),
  read_model = read_model,
  bb_prior = bb_prior,
  hw_markers = hw_markers
)
writeLines(to_json(fixture), "tests/fixtures/updog_reference.json")
cat("Wrote tests/fixtures/updog_reference.json\n")
