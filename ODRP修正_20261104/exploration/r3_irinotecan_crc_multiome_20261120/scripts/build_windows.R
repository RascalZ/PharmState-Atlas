stopifnot(dir.exists("packages"),file.exists("TFMPvalue_0.0.9.tar.gz"))
lib <- normalizePath("packages",winslash="/")
Sys.setenv(PATH=paste("C:/rtools44/usr/bin","C:/rtools44/x86_64-w64-mingw32.static.posix/bin",
                      Sys.getenv("PATH"),sep=.Platform$path.sep))
.libPaths(c(lib,.libPaths()))
install.packages("TFMPvalue_0.0.9.tar.gz",lib=lib,repos=NULL,type="source")
stopifnot(requireNamespace("TFMPvalue",quietly=TRUE))
cat("TFMPvalue",as.character(packageVersion("TFMPvalue")),"\n")
