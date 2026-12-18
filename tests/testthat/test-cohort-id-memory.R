# Cohort ids of the cohort output (FINNverse/FINN#83).
#
# torch_tensor() of an R integer array with dtype = torch_int32() did not copy the
# data: the id tensor read the memory of a temporary R array, and once the garbage
# collector freed that array and R reused the memory, the ids changed under a
# running simulation (duplicated and out-of-range ids, cohorts with id 0 dropped
# from the cohort table). It showed in single-site runs, whose small id arrays sit
# in memory R reuses quickly. id_tensor() builds the ids in memory the tensor owns.

test_that("id_tensor() keeps its ids after R frees and reuses the memory they came from", {
  skip_if_no_torch()
  n <- 40L
  for (r in 1:20) {
    ids <- FINN:::id_tensor(seq_len(n), dim = c(1L, 1L, n), device = "cpu")
    gc(verbose = FALSE)
    junk <- lapply(1:200, function(i) sample.int(1e6, n))   # refill the freed small-vector pages
    expect_identical(as.integer(torch::as_array(ids)), seq_len(n))
    expect_true(ids$dtype == torch::torch_int32())
  }
})

test_that("single-site cohort output: unique ids, all living stems, no row in the year a cohort dies out", {
  skip_if_no_torch()
  toy <- fit_toy_finn()
  m <- toy$model; Nsp <- toy$Nsp
  s1 <- min(toy$env$siteID)
  # one site, all trees on one patch
  it <- data.table::copy(FINN::fia_init_trees[siteID == s1])[, patchID := 1L]
  env <- toy$env[siteID == s1 & year <= 10]
  init <- makeInitCohorts(it, Nspecies = Nsp)
  n_init <- init$trees$shape[3]
  for (s in 1:3) {
    FINN.seed(s)
    sim <- simulateForest(m, env = env, patches = 1L, patch_size = 0.06,
                          init_cohort = init, return_cohorts = TRUE)
    co <- sim$wide$cohort
    st <- sim$wide$site[, .(trees = sum(trees), reg = sum(reg)), keyby = year]
    by_year <- co[, .(n = sum(trees), dup = anyDuplicated(cohortID) > 0,
                      lo = min(cohortID), hi = max(cohortID)), keyby = year]
    expect_false(any(by_year$dup))
    expect_true(all(by_year$lo >= 1L))
    # the id counter: n_init initial ids, then Nsp new ids per patch and step
    expect_true(all(by_year$hi <= n_init + by_year$year * Nsp))
    expect_equal(by_year$n, st[year %in% by_year$year]$trees)
    # documented: the table holds the living stand at the end of each step,
    # so the losses are the stem balance of the site table, not row differences
    expect_true(all(co$trees >= 0.5))
    N <- c(sum(as.numeric(torch::as_array(init$trees))), st$trees)
    expect_true(all(N[-length(N)] + st$reg - N[-1] >= -1e-6))
  }
})
