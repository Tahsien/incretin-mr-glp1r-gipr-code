# Software environment (as run, 7–8 Nov 2026)

- **Python 3.13.18:** see `requirements.txt` (numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, pysam 0.24.1, matplotlib 3.11.2)
- **R 4.3.3:** MendelianRandomization 0.10.0, coloc 5.2.3, susieR 0.14.2, data.table 1.18.6.1
- **Discovery run (7 Nov 2026):** R scripts in `discovery/R/` (see `discovery/README_original.md` for that run's setup)
- **Seed:** 20261107 throughout
- **Data access:** public Google Cloud buckets (FinnGen R12/R13, gnomAD, GTEx) by remote tabix; openFDA through a web browser

Install R packages: `install.packages(c("MendelianRandomization","coloc","susieR","data.table"))` (system libraries libgmp-dev, libcurl, libssl, libxml2 needed).
Then run `bash setup_paths.sh` to link this repository's data to the paths the scripts expect.
