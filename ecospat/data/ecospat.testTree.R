ecospat.testTree <- local({
  archive <- new.env(parent = emptyenv())
  load("ecospat_test_tree.rda", envir = archive)
  get("ecospat_test_tree", envir = archive)
})
