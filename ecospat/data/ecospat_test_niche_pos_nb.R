ecospat_test_niche_pos_nb <- local({
  # Use the same collation and table options as utils::data() for .txt files.
  collation <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", collation))
  Sys.setlocale("LC_COLLATE", "C")
  utils::read.table("ecospat.testNichePOSNB.txt", header = TRUE, as.is = FALSE)
})
