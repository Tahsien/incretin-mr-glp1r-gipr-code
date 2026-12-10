# Install everything the pipeline needs (run once).
options(repos = c(CRAN = "https://cloud.r-project.org",
                  MRCIEU = "https://mrcieu.r-universe.dev"))

cran <- c("data.table", "dplyr", "ggplot2", "coloc", "MendelianRandomization",
          "remotes", "readr", "tidyr", "openxlsx", "R.utils")  # R.utils: fread of .gz
need <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(need)) install.packages(need)

# MRC IEU packages come from their R-universe
for (p in c("ieugwasr", "TwoSampleMR")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

# Check the OpenGWAS token is visible
if (!nzchar(Sys.getenv("OPENGWAS_JWT"))) {
  stop("OPENGWAS_JWT is not set. Get a free token at https://api.opengwas.io, ",
       "add OPENGWAS_JWT=<token> to ~/.Renviron, then restart R.")
}
message("Token found. User: ", tryCatch(ieugwasr::user()$user$uid,
                                         error = function(e) "check failed"))
message("Setup complete.")
