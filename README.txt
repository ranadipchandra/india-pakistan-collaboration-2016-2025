India–Pakistan research collaboration, 2016–2025: R project
===========================================================

Contents
  R/analysis.R        all indicators, tables (output/tables) and figures (output/figures)
  R/saudi_records.R   author-level check of the Saudi-linked articles (Section 6.2)
  data/wos/           WoS "Analyze Results" exports (counts by year; only 2016–2025 are used)
  data/wos_2016/      WoS "Analyze Results" exports, 2016–2025 (sets without group authors,
                      research areas, second Tier 2 journal set, international shares)
  output/             tables and figures as produced for the manuscript

1. Install R (4.1 or later) and, if you like, RStudio.

2. Install the packages once (in the R console):
   install.packages(c("ggplot2", "dplyr", "tidyr", "readr", "scales", "patchwork",
                      "ggrepel", "ragg", "systemfonts", "purrr", "stringr"))

3. Run the analysis. The working directory must be this folder.
   RStudio:      File > Open Project... is not needed. Use Session > Set Working Directory >
                 Choose Directory... and pick this folder, then open R/analysis.R and click Source.
   R console:    setwd("C:/path/to/India_Pakistan_R_project"); source("R/analysis.R")
   Command line: cd to this folder, then  Rscript R/analysis.R

   It takes under a minute. Tables are rewritten in output/tables and figures in
   output/figures (PNG at 600 dpi, and PDF where R has Cairo support).

4. Optional: the Saudi-linked records check needs the full WoS records, which are not
   included because Clarivate's terms do not allow redistributing them. Put your own
   exports SA_records_1.txt ... SA_records_4.txt in data/sa_records/ and run
   source("R/saudi_records.R").

Full Tier 2 records (data/t2_records/) are likewise not included. analysis.R then reads
the classification of the Tier 2 India-Pakistan articles from data/derived/ (accession
numbers only), together with the classification of the Saudi-linked articles made by
R/saudi_records.R (no record identifiers). The output/ folder can be deleted: running
analysis.R recreates every table and figure in it.
