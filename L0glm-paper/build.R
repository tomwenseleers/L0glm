# Build script for the L0glm Journal of Statistical Software manuscript
# Usage: Rscript build.R

old_wd <- getwd()
on.exit(setwd(old_wd), add = TRUE)

script_dir <- tryCatch(
  dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))),
  error = function(e) "."
)
setwd(script_dir)

knitr::knit("L0glm.Rnw", output = "L0glm.tex", encoding = "UTF-8")

# jss.cls natively defines Schunk/Sinput/Soutput; drop redundant Sweave package if injected
tex_lines <- readLines("L0glm.tex", warn = FALSE, encoding = "UTF-8")
tex_lines <- tex_lines[!grepl("^\\\\usepackage\\{Sweave\\}", tex_lines)]
writeLines(tex_lines, "L0glm.tex", useBytes = TRUE)
if (file.exists("Sweave.sty")) unlink("Sweave.sty")

# Prefer TinyTeX if present, otherwise fall back to PATH
tinytex_bin <- file.path(Sys.getenv("APPDATA"), "TinyTeX", "bin", "windows")
pdflatex <- if (dir.exists(tinytex_bin) && file.exists(file.path(tinytex_bin, "pdflatex.exe"))) {
  file.path(tinytex_bin, "pdflatex.exe")
} else {
  Sys.which("pdflatex")
}
bibtex <- if (dir.exists(tinytex_bin) && file.exists(file.path(tinytex_bin, "bibtex.exe"))) {
  file.path(tinytex_bin, "bibtex.exe")
} else {
  Sys.which("bibtex")
}

run_cmd <- function(cmd, args) {
  status <- system2(cmd, args = args)
  if (!identical(status, 0L)) stop(sprintf("%s failed with exit code %d", basename(cmd), status))
}

run_cmd(pdflatex, c("-interaction=nonstopmode", "-halt-on-error", "L0glm.tex"))
run_cmd(bibtex, "L0glm")
run_cmd(pdflatex, c("-interaction=nonstopmode", "-halt-on-error", "L0glm.tex"))
run_cmd(pdflatex, c("-interaction=nonstopmode", "-halt-on-error", "L0glm.tex"))
if (any(grepl("Rerun to get cross-references right", readLines("L0glm.log", warn = FALSE)))) {
  run_cmd(pdflatex, c("-interaction=nonstopmode", "-halt-on-error", "L0glm.tex"))
}
message("Built L0glm.pdf successfully.")
