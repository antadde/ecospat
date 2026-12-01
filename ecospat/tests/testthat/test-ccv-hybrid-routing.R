# Fixed calibration presence counts: SDM needs 8, ESM needs 4. Each run
# calibrates on 20 sites, so absence counts cannot change these decisions.
ccv.routing.cases <- list(
  all.sdm = list(counts = c(species.z = 8, species.a = 10),
    sdm = c("species.z", "species.a"), esm = NULL, excluded = character()),
  all.esm = list(counts = c(species.z = 4, species.a = 6),
    sdm = character(), esm = c("species.z", "species.a"), excluded = character()),
  mixed.one.esm = list(counts = c(species.z = 8, species.a = 4),
    sdm = "species.z", esm = "species.a", excluded = character()),
  mixed.two.esm = list(counts = c(species.z = 8, species.m = 6, species.a = 4),
    sdm = "species.z", esm = c("species.m", "species.a"), excluded = character()),
  one.rejected = list(counts = c(species.z = 8, species.a = 1),
    sdm = "species.z", esm = NULL, excluded = "species.a"),
  none.eligible = list(counts = c(species.z = 1, species.a = 3),
    sdm = character(), esm = character(), excluded = c("species.z", "species.a")),
  single.sdm = list(counts = c(species.z = 8),
    sdm = "species.z", esm = NULL, excluded = character()),
  single.esm = list(counts = c(species.z = 4),
    sdm = character(), esm = "species.z", excluded = character()),
  single.rejected = list(counts = c(species.z = 1),
    sdm = character(), esm = NULL, excluded = "species.z")
)

# Execute the production hybrid routing prefix, ending before result allocation
# and fitting. This isolates hybrid routing from fitting and single-species assembly.
ccv.routing.prefix <- function() {
  expressions <- as.list(body(ecospat:::ecospat.CCV.modeling))[-1]
  hybrid <- Filter(function(expr) is.call(expr) && identical(expr[[1]], quote(`if`)) &&
    identical(expr[[2]], quote(ESM == "YES")), expressions)
  stopifnot(length(hybrid) == 1L)
  statements <- as.list(hybrid[[1]][[3]])[-1]
  allocation <- which(vapply(statements, function(expr) is.call(expr) &&
    identical(expr[[1]], quote(`<-`)) &&
    identical(expr[[2]], quote(speciesData.calibration)), logical(1)))
  stopifnot(length(allocation) == 1L)
  as.call(c(quote(`{`), statements[seq_len(allocation - 1L)]))
}

for (scenario in names(ccv.routing.cases)) local({
  label <- scenario
  fixture <- ccv.routing.cases[[label]]
  test_that(paste("CCV hybrid routing preserves identities for", label), {
    species <- names(fixture$counts)
    counts <- matrix(rep(fixture$counts, 2), ncol = 2,
      dimnames = list(species, c("run1", "run2")))
    partitions <- cbind(rep(c(TRUE, FALSE), each = 20), rep(c(FALSE, TRUE), each = 20))
    env <- list2env(list(SpRunMatrix = counts, AbsRunMatrix = 20 - counts, DataSplitTable = partitions,
      minNbPredictors = 2, NbPredictors = 4), parent = asNamespace("ecospat"))
    set.seed(123)
    rng <- .Random.seed
    messages <- character()
    withCallingHandlers(eval(ccv.routing.prefix(), env), message = function(condition) {
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleMessage")
    })
    expect_identical(env$sp.names.bm.ok, fixture$sdm)
    expect_identical(env$sp.names.esm.ok, fixture$esm)
    expect_identical(env$sp.names.ok, sort(c(fixture$sdm, fixture$esm)))
    expect_identical(env$sp.names.all, species)
    expect_identical(env$sp.names.bm.droped, setdiff(species, fixture$sdm))
    expect_identical(setdiff(species, env$sp.names.ok), fixture$excluded)
    expect_length(intersect(env$sp.names.bm.ok, env$sp.names.esm.ok), 0)
    expect_length(intersect(fixture$excluded, env$sp.names.ok), 0)
    expect_identical(env$SpRunMatrix, counts)
    expect_identical(env$DataSplitTable, partitions)
    expect_identical(.Random.seed, rng)
    expected <- character()
    if(length(fixture$sdm)) expected <- c(expected, paste0(
      "The following species will be run with native SDM models: ",
      paste(fixture$sdm, collapse=", "), "\n"))
    if(length(fixture$esm)) expected <- c(expected, paste0(
      "The following species will be run with ESM models: ",
      paste(fixture$esm, collapse=", "), "\n"))
    if(length(fixture$excluded)) expected <- c(expected, paste0(
      "The following species will not be modelled due to insufficient calibration data: ",
      paste(fixture$excluded, collapse=", "), "\n"))
    expect_identical(messages, expected)
  })
})

# SDM-only and ESM-only routes report actual exclusions, including rare absences.
test_that("CCV single-type routes omit empty exclusion messages", {
  expressions <- as.list(body(ecospat:::ecospat.CCV.modeling))[-1]
  for(mode in c("NO", "ALL")) for(excluded in c(FALSE, TRUE)) {
    branch <- Filter(function(expr) is.call(expr) && identical(expr[[1]], quote(`if`)) &&
      identical(expr[[2]], substitute(ESM == value, list(value = mode))), expressions)
    statements <- as.list(branch[[1]][[3]])[-1]
    allocation <- which(vapply(statements, function(expr) is.call(expr) &&
      identical(expr[[1]], quote(`<-`)) &&
      identical(expr[[2]], quote(speciesData.calibration)), logical(1)))
    prefix <- as.call(c(quote(`{`), statements[seq_len(allocation - 1L)]))
    counts <- matrix(c(8, if(excluded) 19 else 10), ncol=1,
      dimnames=list(c("common", "other"), "run1"))
    env <- list2env(list(SpRunMatrix=counts, AbsRunMatrix=20-counts,
      minNbPredictors=2, NbPredictors=4), parent=asNamespace("ecospat"))
    messages <- character()
    withCallingHandlers(eval(prefix, env), message=function(condition) {
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleMessage")
    })
    expected <- if(excluded) paste0(
      "The following species will not be modelled due to insufficient calibration data: other\n") else character()
    expect_identical(messages, expected)
    expect_identical(env$sp.names.ok, if(excluded) "common" else c("common", "other"))
  }
})
