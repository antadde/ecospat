# User-controlled persistence shared by tests formerly reading automatic archives.
ccv.test.roundtrip <- function(object) {
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(object, path)
  readRDS(path)
}
