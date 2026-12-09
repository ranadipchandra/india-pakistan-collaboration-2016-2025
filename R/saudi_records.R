# Who holds the Saudi addresses on India-Pakistan articles? (Section 7.2)
# Input : data/sa_records/SA_records_*.txt, WoS full records (tab-delimited) for
#         (India-Pakistan articles 2016-2025 AND CU="SAUDI ARABIA") NOT group authors.
#         Full records are not redistributed (Clarivate terms); only counts are written.
# Output: output/tables/saudi_link_classification.csv and saudi_link_summary.csv
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr); library(purrr); library(stringr) })
if (!dir.exists("data/sa_records")) stop("Put your SA_records_*.txt files in data/sa_records/ and run from the project folder")

files <- list.files("data/sa_records", pattern = "^SA_records_\\d+\\.txt$", full.names = TRUE)
recs <- map_dfr(files, ~ read_tsv(.x, quote = "", col_types = cols(.default = "c"), na = character(),
                                  locale = locale(encoding = "UTF-8"), show_col_types = FALSE)) |>
  distinct(UT, .keep_all = TRUE) |>
  mutate(year = pmin(as.integer(PY), 2025L),       # PY 2026 = early-access 2025 articles
         period = if_else(year <= 2019, "2016-2019", "2020-2025"),
         retracted = str_detect(DT, "Retracted"))
cat("Records:", nrow(recs), "\n")

country_of <- function(addr) {
  last <- str_trim(str_split_i(str_remove(str_trim(addr), "[.;\\s]+$"), ",", -1))
  if_else(str_detect(last, "USA$"), "USA", last)
}
classify <- function(c1, af, rp) {
  blocks <- str_match_all(c1, "\\[([^\\]]+)\\]\\s*([^\\[]+)")[[1]]
  ac <- list()
  for (i in seq_len(nrow(blocks))) {
    cty <- country_of(blocks[i, 3])
    for (n in str_trim(str_split(blocks[i, 2], ";")[[1]])) ac[[n]] <- union(ac[[n]], cty)
  }
  has <- function(k) names(ac)[map_lgl(ac, ~ k %in% .x)]
  sa <- has("Saudi Arabia"); ind <- has("India"); pak <- has("Pakistan")
  dual <- sa[map_lgl(ac[sa], ~ any(c("India", "Pakistan") %in% .x))]
  type <- if (length(sa) == 0) "unattributed" else if (setequal(dual, sa)) "dual affiliation only" else
          if (length(dual) == 0) "Saudi-based co-author only" else "both"
  first <- str_trim(str_split_i(af, ";", 1)); fc <- ac[[first]]
  first_cat <- if (is.null(fc)) "not matched" else if ("Saudi Arabia" %in% fc && any(c("India", "Pakistan") %in% fc)) "dual Saudi and India/Pakistan" else
               if ("Saudi Arabia" %in% fc) "Saudi Arabia" else if ("India" %in% fc) "India" else if ("Pakistan" %in% fc) "Pakistan" else "other country"
  rp_parts <- str_split(rp, "\\.;")[[1]]
  rp_c <- country_of(str_split_i(rp_parts[str_detect(rp_parts, "corresponding author")], "\\(corresponding author\\),", -1))
  tibble(saudi_type = type,
         india_only_via_saudi = length(ind) > 0 && all(ind %in% sa),
         pakistan_only_via_saudi = length(pak) > 0 && all(pak %in% sa),
         one_person_india_pakistan = any(map_lgl(ac, ~ all(c("India", "Pakistan") %in% .x))),
         saudi_author_third_country = any(map_lgl(ac[sa], ~ any(!(.x %in% c("Saudi Arabia", "India", "Pakistan"))))),
         first_author = first_cat, corresponding_saudi = "Saudi Arabia" %in% rp_c)
}
cl <- bind_cols(recs |> select(UT, year, period, retracted),
                pmap_dfr(list(recs$C1, recs$AF, recs$RP), classify))
write_csv(cl |> select(-UT), "output/tables/saudi_link_classification.csv")
dir.create("data/derived", showWarnings = FALSE); write_csv(cl |> select(-UT), "data/derived/saudi_link_classification.csv")   # no identifiers

summ <- bind_rows(
  cl |> count(period, what = "Saudi address held by", value = saudi_type),
  cl |> count(period, what = "First author", value = first_author),
  cl |> group_by(period) |> summarise(n = sum(corresponding_saudi), .groups = "drop") |> mutate(what = "Corresponding author in Saudi Arabia", value = "yes"),
  cl |> group_by(period) |> summarise(n = sum(india_only_via_saudi), .groups = "drop") |> mutate(what = "India present only through a Saudi-affiliated author", value = "yes"),
  cl |> group_by(period) |> summarise(n = sum(pakistan_only_via_saudi), .groups = "drop") |> mutate(what = "Pakistan present only through a Saudi-affiliated author", value = "yes"),
  cl |> group_by(period) |> summarise(n = sum(one_person_india_pakistan), .groups = "drop") |> mutate(what = "One author with both Indian and Pakistani addresses", value = "yes"),
  cl |> group_by(period) |> summarise(n = sum(saudi_author_third_country), .groups = "drop") |> mutate(what = "A Saudi-address author also lists a third country", value = "yes")) |>
  left_join(count(cl, period, name = "records"), by = "period") |> mutate(pct = round(100 * n / records, 1)) |>
  select(what, value, period, n, pct) |> arrange(what, value, period)
write_csv(summ, "output/tables/saudi_link_summary.csv"); write_csv(summ, "data/derived/saudi_link_summary.csv")
print(summ, n = 60)
cat("\nRetracted by type:\n"); print(cl |> count(saudi_type, retracted) |> pivot_wider(names_from = retracted, values_from = n, values_fill = 0))
