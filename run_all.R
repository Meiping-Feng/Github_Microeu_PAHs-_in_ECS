# Reproduce every figure (figures/) and every reported number (results/) from data/.
# Run from anywhere inside the repository:  Rscript run_all.R
# Figs. S2 and S3 are drawn afterwards with:  python Code/plot_FigS2_S3.py
# Knitting needs pandoc (bundled with RStudio; outside RStudio set RSTUDIO_PANDOC).

steps <- c("Code/Analysis_MainText.Rmd", "Code/Fig6_NCM.R",
           "Code/Fig7_CommunityAssembly.R", "Code/SI_analyses.R",
           "Code/SI_covariates.R", "Code/SI_sensitivity.R", "Code/SI_assembly_checks.R")
for (s in steps) {
  message("==> ", s)
  f <- here::here(s)
  if (grepl("\\.Rmd$", s)) rmarkdown::render(f, envir = new.env(), quiet = TRUE)
  else source(f, local = new.env(), encoding = "UTF-8")
}
message("done: figures/ and results/ updated")
