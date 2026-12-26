ecospat_test_data <- local({
  # Use the same collation and table options as utils::data() for .txt files.
  collation <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", collation))
  Sys.setlocale("LC_COLLATE", "C")
  utils::read.table("ecospat.testData.txt", header = TRUE, as.is = FALSE)
})
