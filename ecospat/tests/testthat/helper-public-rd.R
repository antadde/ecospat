# Source help when available; compiled help in an installed package.

ecospat.test.rd <- function(topic) {
  path <- system.file("man",paste0(topic,".Rd"),package="ecospat")
  if (nzchar(path)) tools::parse_Rd(path) else tools::Rd_db("ecospat")[[paste0(topic,".Rd")]]
}
