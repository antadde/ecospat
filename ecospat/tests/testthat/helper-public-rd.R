# Source help when available; compiled help in an installed package.

ecospat.test.rd <- function(topic) {
  path <- system.file("man",paste0(topic,".Rd"),package="ecospat")
  if (nzchar(path)) tools::parse_Rd(path) else tools::Rd_db("ecospat")[[paste0(topic,".Rd")]]
}

ecospat.expect.shared.help <- function(legacy, canonical) {
  rd <- ecospat.test.rd(canonical)
  expect_s3_class(rd, "Rd")
  tag <- function(name) Filter(function(x) identical(attr(x, "Rd_tag"), name), rd)
  aliases <- vapply(tag("\\alias"), function(x) paste(unlist(x), collapse = ""), "")
  expect_identical(paste(unlist(tag("\\name")), collapse = ""), canonical)
  expected <- c(canonical, legacy)
  expect_identical(aliases, expected)
  usage <- parse(text = paste(unlist(tag("\\usage")), collapse = ""), keep.source = FALSE)
  expect_length(usage, length(expected))
  expect_identical(vapply(usage, function(x) as.character(x[[1L]]), ""), expected)

  legacy_function <- getExportedValue("ecospat", legacy)
  expect_identical(getExportedValue("ecospat", canonical), legacy_function)
  for (call in usage) {
    args <- as.list(call)[-1L]
    arg_names <- names(args)
    if (is.null(arg_names)) arg_names <- rep("", length(args))
    for (i in which(!nzchar(arg_names))) {
      arg_names[i] <- as.character(args[[i]])
      args[i] <- alist(arg = )
    }
    names(args) <- arg_names
    expect_identical(as.pairlist(args), formals(legacy_function))
  }
  invisible(rd)
}
