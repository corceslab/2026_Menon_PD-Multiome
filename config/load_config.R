## config/load_config.R -- read config/paths.env into the R session.
## Each key becomes a global character variable (e.g. PDM_FINAL) and an environment variable,
## so system() calls see the same paths. Keys already set in the environment are kept.
## Usage at the top of a script (the header every script in this repo carries):
##   source(file.path(PDM_REPO, "config", "load_config.R"))
local({
  repo <- get0("PDM_REPO", envir = globalenv(), ifnotfound = Sys.getenv("PDM_REPO", getwd()))
  env_file <- file.path(repo, "config", "paths.env")
  if (!file.exists(env_file)) stop("config/paths.env not found under PDM_REPO=", repo,
                                   " -- set PDM_REPO to the repository root")
  expand <- function(v) {
    # bash-style ${KEY} and ${KEY:-default}; defaults may themselves contain ${...}
    ch <- strsplit(v, "")[[1]]; out <- ""; i <- 1; n <- length(ch)
    while (i <= n) {
      if (i < n && ch[i] == "$" && ch[i + 1] == "{") {
        depth <- 1; j <- i + 2
        while (j <= n && depth > 0) { if (ch[j] == "{") depth <- depth + 1 else if (ch[j] == "}") depth <- depth - 1; j <- j + 1 }
        body <- paste(ch[(i + 2):(j - 2)], collapse = "")
        key <- sub(":-.*$", "", body); def <- if (grepl(":-", body, fixed = TRUE)) sub("^[^:]*:-", "", body) else ""
        val <- Sys.getenv(key, unset = ""); if (!nzchar(val)) val <- expand(def)
        out <- paste0(out, val); i <- j
      } else { out <- paste0(out, ch[i]); i <- i + 1 }
    }
    out
  }
  for (ln in readLines(env_file, warn = FALSE)) {
    ln <- trimws(ln)
    if (!nzchar(ln) || startsWith(ln, "#") || !grepl("=", ln, fixed = TRUE)) next
    key <- sub("=.*$", "", ln); val <- expand(sub("^[^=]*=", "", ln))
    val <- gsub('^"|"$', "", val)
    do.call(Sys.setenv, stats::setNames(list(val), key))
    assign(key, val, envir = globalenv())
  }
  assign("PDM_REPO", normalizePath(repo), envir = globalenv())
})
