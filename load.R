# source("/path/to/growthpredict-r/load.R") from any folder. Base R and a C compiler only.
GP_HOME <- local({
  f <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
  normalizePath(if (length(f)) dirname(f[[length(f)]]) else ".")
})
GP_VERSION <- "0.3.1"
for (f in c("engine", "models", "objective", "fit", "metrics", "run", "rt", "plots"))
  source(file.path(GP_HOME, "R", paste0(f, ".R")))
rm(f)
