# =============================================================================
# Cross-border research collaboration between India and Pakistan, 2016-2025
# Analysis script: computes all indicators, tables and figures for Section 6.
#
# Input : data/wos/*.txt        Web of Science "Analyze Results" exports
#                               (Publication Years tables), one per query;
#                               only the years 2016-2025 are used
#         data/wos/T1_WORLD_byyear.tsv  world totals for Tier 1, retrieved
#                               year by year (WoS caps result sets at 22,499,999)
#         data/wos_2016/*.txt   exports for 2016-2025: sets without group-author
#                               (consortium) articles, research areas, second
#                               Tier 2 journal set, internationally co-authored
#                               articles, retractions
#         data/t2_records/*.txt full records of the India-Pakistan Tier 2
#                               articles (tab-delimited WoS export)
#         data/derived/*.csv   classifications made from full records that are not
#                               redistributed (Tier 2 articles; Saudi-linked articles,
#                               from R/saudi_records.R), without record identifiers
#                               except WoS accession numbers
# Output: output/tables/*.csv  and  output/figures/*.png / *.pdf
#
# Run from the project folder (the folder that contains R/, data/ and output/):
#   Rscript R/analysis.R        or, in RStudio, open the folder and source this file
# Requires: ggplot2, dplyr, tidyr, readr, scales, patchwork, ggrepel, ragg, systemfonts
# If data/t2_records/ is absent (full WoS records are not redistributed), the
# Tier 2 record classification is read from data/derived instead.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(scales); library(patchwork); library(ggrepel)
})

dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

YEARS    <- 2016:2025
PARTNERS <- c(PAKISTAN = "Pakistan", USA = "USA", SAUDI_ARABIA = "Saudi Arabia",
              CHINA = "China", ENGLAND = "England", SOUTH_KOREA = "South Korea")
TIERS    <- c(T1 = "Tier 1: Overall", T2 = "Tier 2: High-impact", T3 = "Tier 3: High-funded")
# P1 ends with the crises of 2019 (Pulwama-Balakot, Article 370); P2 and P3 follow them
PERIODS  <- tibble(year = YEARS,
                   period = rep(c("P1 2016-19", "P2 2020-22", "P3 2023-25"), times = c(4, 3, 3)))
BASE     <- 2016:2018                           # baseline years of the relative index
GAP      <- 6.5                                 # years between period midpoints (2017.5 to 2024)

# ---- 1. Read WoS "Analyze Results" exports ---------------------------------
read_years <- function(file) {
  path <- file.path("data/wos", file)
  if (!file.exists(path)) stop("Missing file: ", path)
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  lines <- sub("^﻿", "", lines)
  parts <- strsplit(lines, "\t")
  rows  <- Filter(function(p) length(p) >= 2 && grepl("^\\d{4}$", trimws(p[1])), parts)
  out <- tibble(year = as.integer(sapply(rows, `[`, 1)),
                n    = as.numeric(sapply(rows, `[`, 2)))
  # years with no records are absent from the export: record them as zero
  tibble(year = YEARS) |> left_join(out, by = "year") |> mutate(n = coalesce(n, 0))
}

# exports in data/wos_2016 (2016-2025; years without records recorded as zero)
read_2016 <- function(file) {
  path <- file.path("data/wos_2016", file)
  if (!file.exists(path)) stop("Missing file: ", path)
  lines <- sub("^﻿", "", readLines(path, encoding = "UTF-8", warn = FALSE))
  rows <- Filter(function(p) length(p) >= 2 && grepl("^\\d{4}$", trimws(p[1])), strsplit(lines, "\t"))
  tibble(year = YEARS) |>
    left_join(tibble(year = as.integer(sapply(rows, `[`, 1)), n = as.numeric(sapply(rows, `[`, 2))), by = "year") |>
    mutate(n = coalesce(n, 0))
}

counts <- list()
for (t in names(TIERS)) {
  world <- if (t == "T1") read_years("T1_WORLD_byyear.tsv") else read_years(paste0(t, "_WORLD.txt"))
  india <- read_years(paste0(t, "_INDIA.txt"))
  for (k in names(PARTNERS)) {
    counts[[paste(t, k)]] <- tibble(
      tier = t, partner = PARTNERS[[k]], year = YEARS,
      W = world$n, P_I = india$n,
      P_j  = read_years(paste0(t, "_", k, ".txt"))$n,
      C_Ij = read_years(paste0(t, "_INDIA_", k, ".txt"))$n)
  }
}
counts <- bind_rows(counts)

# ---- 2. Indicators (Section 5.4) -------------------------------------------
ind <- counts |>
  mutate(S   = 100 * C_Ij / P_I,                # Eq. (1) collaboration share, %
         RIC = (C_Ij / P_I) / (P_j / W)) |>     # Eq. (2) relative intensity
  left_join(PERIODS, by = "year")
write_csv(ind, "output/tables/indicators_by_tier_partner_year.csv")

trend <- function(y, x) {                       # Eq. (4) OLS on calendar year
  m  <- lm(y ~ x); ci <- confint(m)["x", ]
  c(slope = unname(coef(m)["x"]), lo = ci[[1]], hi = ci[[2]], r2 = summary(m)$r.squared)
}

summ <- ind |>
  group_by(tier, partner) |>
  summarise(
    S_P1  = mean(S[period == "P1 2016-19"]),  S_P3 = mean(S[period == "P3 2023-25"]),
    CAGR  = 100 * ((S_P3 / S_P1)^(1 / GAP) - 1),                       # Eq. (3)
    RIC_P1 = mean(RIC[period == "P1 2016-19"]), RIC_P2 = mean(RIC[period == "P2 2020-22"]),
    RIC_P3 = mean(RIC[period == "P3 2023-25"]),
    S_slope = trend(S, year)[["slope"]],  S_lo = trend(S, year)[["lo"]],
    S_hi    = trend(S, year)[["hi"]],     S_r2 = trend(S, year)[["r2"]],
    R_slope = trend(RIC, year)[["slope"]], R_lo = trend(RIC, year)[["lo"]],
    R_hi    = trend(RIC, year)[["hi"]],    R_r2 = trend(RIC, year)[["r2"]],
    .groups = "drop") |>
  mutate(partner = factor(partner, levels = PARTNERS)) |>
  arrange(tier, partner)
write_csv(summ, "output/tables/summary_by_tier_partner.csv")

# Table 5: share and RIC by period
tab5 <- summ |>
  transmute(Tier = TIERS[tier], Partner = partner,
            `Share 2016-19 (%)` = round(S_P1, 2), `Share 2023-25 (%)` = round(S_P3, 2),
            `CAGR (%)` = round(CAGR, 1),
            `RIC P1` = round(RIC_P1, 2), `RIC P2` = round(RIC_P2, 2), `RIC P3` = round(RIC_P3, 2))
write_csv(tab5, "output/tables/Table5_share_RIC_by_period.csv")

# Table 6: linear trends for India-Pakistan collaboration
fmt_ci <- function(b, lo, hi, d = 3) sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), b, lo, hi)
tab6 <- summ |> filter(partner == "Pakistan") |>
  transmute(Tier = TIERS[tier],
            `Share: slope, pp/yr (95% CI)` = fmt_ci(S_slope, S_lo, S_hi),
            `Share: R2` = round(S_r2, 2),
            `RIC: slope/yr (95% CI)` = fmt_ci(R_slope, R_lo, R_hi),
            `RIC: R2` = round(R_r2, 2))
write_csv(tab6, "output/tables/Table6_IndiaPakistan_trends.csv")

# ---- 3. Pakistan relative to India's other partners (H4) --------------------
rel <- ind |>
  group_by(tier, partner) |>
  mutate(idx = RIC / mean(RIC[year %in% BASE])) |>             # indexed to 2016-18
  group_by(tier, year) |>
  summarise(pak    = idx[partner == "Pakistan"],
            others = median(idx[partner != "Pakistan"]),
            rel    = pak / others, .groups = "drop")
write_csv(rel, "output/tables/pakistan_relative_to_other_partners.csv")

# Tier 3 versus Tier 1 relative intensity (H3)
t3t1 <- summ |> select(tier, partner, starts_with("RIC_P")) |>
  pivot_longer(starts_with("RIC_P"), names_to = "period", values_to = "RIC") |>
  pivot_wider(names_from = tier, values_from = RIC) |>
  mutate(ratio_T3_T1 = T3 / T1, period = sub("RIC_", "", period))
write_csv(t3t1, "output/tables/tier3_vs_tier1_RIC.csv")

# ---- 4. Composition of India-Pakistan articles -------------------------------
ipc <- tibble(year = YEARS,
              total   = read_years("T1_INDIA_PAKISTAN.txt")$n,
              group   = read_years("T1_IP_GROUP.txt")$n,
              physics = read_years("T1_IP_PHYSICS.txt")$n,
              saudi   = read_years("T1_IP_SAUDI.txt")$n,
              china   = read_years("T1_IP_CHINA.txt")$n,
              retracted = read_years("T1_IP_RETRACTED.txt")$n) |>
  mutate(other_group = group - physics, no_group = total - group,
         pct_saudi = 100 * saudi / total, pct_china = 100 * china / total) |>
  left_join(PERIODS, by = "year")
write_csv(ipc, "output/tables/tier1_IndiaPakistan_composition_by_year.csv")

# Tier 2: classify the 189 India-Pakistan articles from full records
read_wos_records <- function(f) {
  x <- readr::read_tsv(f, quote = "", col_types = readr::cols(.default = "c"),
                       progress = FALSE, show_col_types = FALSE, na = character())
  names(x) <- trimws(sub("^\ufeff", "", names(x)))
  x[, c("UT", "PY", "AU", "C1", "SO", "TI")]
}
t2_files <- list.files("data/t2_records", full.names = TRUE)
if (length(t2_files) == 0) {
  message("data/t2_records not found: using data/derived/tier2_IndiaPakistan_records_classified.csv")
  recs <- read_csv("data/derived/tier2_IndiaPakistan_records_classified.csv", show_col_types = FALSE)
} else {
recs <- bind_rows(lapply(t2_files, read_wos_records)) |>
  distinct(UT, .keep_all = TRUE)
country_of <- function(a) {
  c <- trimws(sub("\\.$", "", tail(strsplit(a, ",")[[1]], 1)))
  if (grepl("USA$", c)) "USA" else c
}
recs <- recs |>
  rowwise() |>
  mutate(n_auth = length(strsplit(AU, ";")[[1]]),
         n_cty  = length(unique(vapply(
           Filter(nzchar, trimws(strsplit(gsub("\\[[^]]*\\]", "", C1), ";")[[1]])),
           country_of, character(1))))) |>
  ungroup() |>
  mutate(year = as.integer(PY),
         type = case_when(n_cty == 2 ~ "India and Pakistan only",
                          n_auth > 100 | n_cty > 10 ~ "Consortium (>100 authors or >10 countries)",
                          TRUE ~ "Small multi-country (3-10 countries, <=100 authors)")) |>
  left_join(PERIODS, by = "year")
stopifnot(nrow(recs) == 189)
recs <- recs |> mutate(gbd = grepl("Global Burden|GBD", TI, ignore.case = TRUE))
write_csv(select(recs, UT, year, period, SO, n_auth, n_cty, type, gbd), "output/tables/tier2_IndiaPakistan_records_classified.csv")
}
recs <- recs |> mutate(year = as.integer(year)) |> filter(year %in% YEARS) |>
  select(-any_of("period")) |> left_join(PERIODS, by = "year")

# Table 7: composition by period
tab7_t1 <- ipc |> group_by(period) |>
  summarise(Articles = sum(total), `Physics consortia` = sum(physics),
            `Other group-author` = sum(other_group), `No group author` = sum(no_group),
            `With Saudi Arabia (%)` = round(100 * sum(saudi) / sum(total), 1),
            `With China (%)` = round(100 * sum(china) / sum(total), 1),
            Retracted = sum(retracted), .groups = "drop")
tab7_t2 <- recs |> count(period, type) |>
  pivot_wider(names_from = type, values_from = n, values_fill = 0)
for (col in c("India and Pakistan only", "Small multi-country (3-10 countries, <=100 authors)",
              "Consortium (>100 authors or >10 countries)"))
  if (!col %in% names(tab7_t2)) tab7_t2[[col]] <- 0L
tab7_t2 <- tab7_t2 |>
  transmute(period, `Tier 2 articles` = `India and Pakistan only` +
              `Small multi-country (3-10 countries, <=100 authors)` +
              `Consortium (>100 authors or >10 countries)`,
            `Tier 2: India-Pakistan only` = `India and Pakistan only`,
            `Tier 2: small multi-country` = `Small multi-country (3-10 countries, <=100 authors)`,
            `Tier 2: consortium` = `Consortium (>100 authors or >10 countries)`)
tab7 <- left_join(tab7_t1, tab7_t2, by = "period")
write_csv(tab7, "output/tables/Table7_IndiaPakistan_composition_by_period.csv")


# ---- 4b. Collaboration without consortium articles (Section 6.6; Tables 8-9; Figure 6) ----
# Every set is "<base> NOT <all group authors>" (Appendix B), for Tier 1 and Tier 3:
# India-partner co-authorships, India's total and Pakistan's total. The other
# partners' totals and the world totals are not adjusted (their consortium shares
# are small). Tier 2 keeps the India-Pakistan articles not classified as
# consortium articles at record level, with all totals unadjusted.
pfile <- c(Pakistan = "INDIA_PAKISTAN", USA = "INDIA_USA", "Saudi Arabia" = "INDIA_SAUDI_ARABIA",
           China = "INDIA_CHINA", England = "INDIA_ENGLAND", "South Korea" = "INDIA_SOUTH_KOREA")
ng <- bind_rows(lapply(c("T1", "T3"), function(t) bind_rows(lapply(names(pfile), function(p)
  read_2016(paste0(t, "_", pfile[p], "_NOGP.txt")) |> transmute(tier = t, partner = p, year, C_ng = n)))))
ng_PI <- bind_rows(lapply(c("T1", "T3"), function(t) read_2016(paste0(t, "_INDIA_NOGP.txt")) |> transmute(tier = t, year, PI_ng = n)))
ng_PJ <- bind_rows(lapply(c("T1", "T3"), function(t) read_2016(paste0(t, "_PAKISTAN_NOGP.txt")) |> transmute(tier = t, partner = "Pakistan", year, PJ_ng = n)))
xng <- ind |> filter(tier %in% c("T1", "T3")) |>
  left_join(ng, by = c("tier", "partner", "year")) |> left_join(ng_PI, by = c("tier", "year")) |>
  left_join(ng_PJ, by = c("tier", "partner", "year")) |>
  mutate(PJ_ng = coalesce(PJ_ng, P_j),
         cons_share = 100 * (C_Ij - C_ng) / C_Ij,
         E_ng = PI_ng * PJ_ng / W,
         RIC_ng = C_ng / E_ng)
write_csv(xng, "output/tables/consortium_free_all_partners_2016_2025.csv")
x16 <- xng                                       # used in Section 4e

# India-Pakistan series, all articles and without consortia; lower bound (Tier 1)
# also without the articles that have a Saudi address
sa_year <- read_csv("data/derived/saudi_link_classification.csv", show_col_types = FALSE) |> count(year, name = "saudi_ng")
t2_nc <- recs |> filter(type != "Consortium (>100 authors or >10 countries)") |> count(year, name = "t2_noncons")
ip_s <- ind |> filter(partner == "Pakistan") |>
  left_join(select(filter(xng, partner == "Pakistan"), tier, year, C_ng, E_ng), by = c("tier", "year")) |>
  left_join(t2_nc, by = "year") |> left_join(sa_year, by = "year") |>
  mutate(E      = P_I * P_j / W,                                   # expected co-authorships
         C_adj  = if_else(tier == "T2", as.numeric(coalesce(t2_noncons, 0L)), C_ng),
         E_adj  = if_else(tier == "T2", E, E_ng),
         RIC_adj = C_adj / E_adj,
         C_lb   = if_else(tier == "T1", C_ng - saudi_ng, NA_real_),
         RIC_lb = C_lb / E_adj) |>
  select(-C_ng, -E_ng)
write_csv(ip_s, "output/tables/sensitivity_IndiaPakistan_by_year.csv")

# Table 8 (manuscript): pooled RIC by period (observed / expected), exact Poisson 95% CIs
pois_ci <- function(x) poisson.test(round(x))$conf.int
tab9 <- ip_s |> group_by(tier, period) |>
  summarise(O = sum(C_Ij), Oa = sum(C_adj), E = sum(E), Ea = sum(E_adj), .groups = "drop") |>
  rowwise() |>
  mutate(R = O / E, R_lo = pois_ci(O)[1] / E, R_hi = pois_ci(O)[2] / E,
         Ra = Oa / Ea, Ra_lo = pois_ci(Oa)[1] / Ea, Ra_hi = pois_ci(Oa)[2] / Ea) |> ungroup()
d2 <- function(x) sprintf("%.2f", x)
tab9_out <- tab9 |> transmute(Tier = TIERS[tier], Period = period,
  `Articles` = O, `RIC, all articles (95% CI)` = sprintf("%s (%s to %s)", d2(R), d2(R_lo), d2(R_hi)),
  `Articles without consortia` = Oa,
  `RIC without consortia (95% CI)` = sprintf("%s (%s to %s)", d2(Ra), d2(Ra_lo), d2(Ra_hi)))
write_csv(tab9_out, "output/tables/Table9_sensitivity_by_period.csv")
lb_p <- ip_s |> filter(tier == "T1") |> group_by(period) |>
  summarise(lb_min = min(RIC_lb), lb_max = max(RIC_lb), RIC_lb = sum(C_lb) / sum(E_adj), .groups = "drop")
write_csv(lb_p, "output/tables/lower_bound_without_saudi.csv")

# Table 9 (manuscript): consortium shares and RIC without consortia for every partner
tab9b <- xng |> group_by(tier, partner) |>
  summarise(share_P1 = 100 * sum(C_Ij[year <= 2019] - C_ng[year <= 2019]) / sum(C_Ij[year <= 2019]),
            share_P3 = 100 * sum(C_Ij[year >= 2023] - C_ng[year >= 2023]) / sum(C_Ij[year >= 2023]),
            g_all = mean(RIC[year >= 2023]) / mean(RIC[year <= 2019]),
            g_ng  = mean(RIC_ng[year >= 2023]) / mean(RIC_ng[year <= 2019]),
            R_ng_P1 = mean(RIC_ng[year <= 2019]), R_ng_P3 = mean(RIC_ng[year >= 2023]), .groups = "drop")
tab9b_out <- tab9b |> arrange(tier, desc(g_ng)) |>
  transmute(Tier = TIERS[tier], Partner = partner,
            `Consortium share 2016-19 (%)` = sprintf("%.1f", share_P1), `Consortium share 2023-25 (%)` = sprintf("%.1f", share_P3),
            `RIC growth, all articles` = sprintf("%.2f", g_all),
            `RIC without consortia 2016-19` = sprintf("%.2f", R_ng_P1), `RIC without consortia 2023-25` = sprintf("%.2f", R_ng_P3),
            `RIC growth without consortia` = sprintf("%.2f", g_ng))
write_csv(tab9b_out, "output/tables/Table9b_consortium_free_partners_2016_2025.csv")

# Relative index: Pakistan relative to the median of the other partners, all articles
# and without consortia (every partner counted without consortia), with and without
# China in the median; each partner indexed to its 2016-18 mean
idx_all <- ind |> filter(tier %in% c("T1", "T3")) |> group_by(tier, partner) |>
  mutate(idx = RIC / mean(RIC[year %in% BASE])) |> ungroup()
idx_ng <- xng |> group_by(tier, partner) |>
  mutate(idx = RIC_ng / mean(RIC_ng[year %in% BASE])) |> ungroup()
rel_of <- function(d, suffix) d |> group_by(tier, year) |>
  summarise(r = idx[partner == "Pakistan"] / median(idx[partner != "Pakistan"]),
            r_noCN = idx[partner == "Pakistan"] / median(idx[!partner %in% c("Pakistan", "China")]), .groups = "drop") |>
  rename_with(~ paste0(.x, suffix), c(r, r_noCN))
rel_s <- left_join(rel_of(idx_all, "_all"), rel_of(idx_ng, "_ng"), by = c("tier", "year")) |>
  rename(rel = r_all, rel_noCN = r_noCN_all, rel_adj = r_ng, rel_adj_noCN = r_noCN_ng)
write_csv(rel_s, "output/tables/relative_index_sensitivity.csv")

# Placebo check: each partner's index relative to the median of the other five; how
# often does another partner-year fall as much as Pakistan did in 2017 and 2020?
placebo_of <- function(d, series) {
  plc <- d |> group_by(tier, year) |>
    group_modify(function(x, k) tibble(partner = x$partner,
                                       r = sapply(seq_len(nrow(x)), function(i) x$idx[i] / median(x$idx[-i])))) |>
    ungroup() |> arrange(tier, partner, year) |> group_by(tier, partner) |>
    mutate(dlog = log(r) - log(lag(r))) |> ungroup()
  ref <- plc |> filter(!(partner == "Pakistan" & year %in% c(2017, 2020)), !is.na(dlog))
  plc |> filter(partner == "Pakistan", year %in% c(2017, 2020)) |> rowwise() |>
    mutate(series = series, pct = 100 * (exp(dlog) - 1),
           ref_n = sum(ref$tier == tier), n_as_large = sum(ref$dlog[ref$tier == tier] <= dlog)) |> ungroup()
}
placebo <- bind_rows(placebo_of(idx_all, "All articles"), placebo_of(idx_ng, "Without consortia"))
write_csv(placebo, "output/tables/placebo_check.csv")
print(placebo)

# Pakistan's own output (context, Section 6.2) and Tier 3 / Tier 1 ratio without consortia
pak_out <- ind |> filter(tier == "T1", partner == "Pakistan") |> select(year, P_j)
write_csv(pak_out, "output/tables/pakistan_output_T1.csv")
ratio_adj <- tab9 |> filter(tier != "T2") |> select(tier, period, Ra) |>
  pivot_wider(names_from = tier, values_from = Ra) |> mutate(ratio_T3_T1_adj = T3 / T1)
write_csv(ratio_adj, "output/tables/tier3_vs_tier1_RIC_without_consortia.csv")

# Group-author articles of India-Pakistan collaboration in Tier 3 and the physics consortia
t3_phys <- sum(read_2016("T3_IP_PHYSGP.txt")$n); t3_gp <- sum(read_2016("T3_IP_ALLGP.txt")$n)
t1_phys <- sum(read_years("T1_IP_PHYSICS.txt")$n); t1_gp <- sum(read_years("T1_IP_GROUP.txt")$n)
cat(sprintf("Group-author India-Pakistan articles 2016-2025: Tier 1 %d (physics %d); Tier 3 %d (physics %d)\n",
            t1_gp, t1_phys, t3_gp, t3_phys))


# ---- 4d. Retractions with a Saudi address (Sections 6.2, 7.2) ----------------
# Articles only (DT=Article AND DT=Retracted Publication), 2016-2025
ret_sa <- read_2016("T1_IP_RETRACTED_SAUDI.txt")
ret_all <- ipc |> summarise(r = sum(retracted), n = sum(total), s = sum(saudi))
rs <- sum(ret_sa$n); ro <- ret_all$r - rs; ns <- ret_all$s; no <- ret_all$n - ret_all$s
rr <- poisson.test(c(rs, ro), c(ns, no))
ret_saudi <- tibble(retracted_all = ret_all$r, retracted_saudi = rs, articles_saudi = ns, articles_other = no,
                    rate_saudi_pct = 100 * rs / ns, rate_other_pct = 100 * ro / no,
                    rate_ratio = unname(rr$estimate), rr_lo = rr$conf.int[1], rr_hi = rr$conf.int[2], p = rr$p.value)
write_csv(ret_saudi, "output/tables/retractions_saudi_vs_other.csv")
print(ret_saudi)


# ---- 4e. Research areas of India-Pakistan articles without consortia (Section 6.6) ----
# Analyze Results > Research Areas for (India-Pakistan 2016-2025 AND PY=period) NOT group
# authors. An article can carry several research areas, so shares add up to more than 100%.
T3_AREAS <- c("Engineering", "Computer Science", "Materials Science", "Energy Fuels", "Telecommunications",
  "Automation Control Systems", "Instruments Instrumentation", "Construction Building Technology", "Transportation",
  "Robotics", "Metallurgy Metallurgical Engineering", "Mechanics", "Thermodynamics", "Nuclear Science Technology",
  "Remote Sensing", "Biochemistry Molecular Biology", "Cell Biology", "Genetics Heredity", "Microbiology",
  "Biotechnology Applied Microbiology", "Plant Sciences", "Zoology", "Biophysics", "Immunology", "Evolutionary Biology",
  "Developmental Biology", "Marine Freshwater Biology", "Entomology", "Mycology", "Parasitology", "Virology", "Physics",
  "Astronomy Astrophysics", "Optics")
read_su <- function(f, per) {
  lines <- sub("^﻿", "", readLines(file.path("data/wos_2016", f), encoding = "UTF-8", warn = FALSE))
  tot <- as.numeric(gsub(",", "", sub(".*% of ([0-9,]+).*", "\\1", lines[1])))
  rows <- Filter(function(p) length(p) >= 2 && grepl("^[0-9]+$", trimws(p[2])), strsplit(lines[-1], "\t"))
  tibble(period = per, area = trimws(sapply(rows, `[`, 1)), n = as.numeric(sapply(rows, `[`, 2)), records = tot)
}
su <- bind_rows(read_su("IP_SU_2016_2019.txt", "2016-2019"), read_su("IP_SU_2020_2022.txt", "2020-2022"),
                read_su("IP_SU_2023_2025.txt", "2023-2025")) |>
  mutate(tier3 = area %in% T3_AREAS, pct = 100 * n / records)
su_wide <- su |> select(area, tier3, period, n, pct) |>
  pivot_wider(names_from = period, values_from = c(n, pct), values_fill = 0) |>
  mutate(increase = `n_2023-2025` - `n_2016-2019`) |> arrange(desc(`n_2023-2025`))
write_csv(su_wide, "output/tables/research_areas_IndiaPakistan_no_consortia.csv")
# share of articles in at least one Tier 3 area, from the consortium-free Tier 1 and Tier 3 exports
t13 <- x16 |> filter(partner == "Pakistan") |> select(tier, year, C_ng) |> pivot_wider(names_from = tier, values_from = C_ng) |>
  left_join(x16 |> filter(partner == "Pakistan") |> distinct(tier, year, PI_ng) |> pivot_wider(names_from = tier, values_from = PI_ng, names_prefix = "IN_"), by = "year") |>
  mutate(period = case_when(year <= 2019 ~ "2016-2019", year <= 2022 ~ "2020-2022", TRUE ~ "2023-2025")) |>
  group_by(period) |> summarise(ip_t1 = sum(T1), ip_t3 = sum(T3), in_t1 = sum(IN_T1), in_t3 = sum(IN_T3), .groups = "drop") |>
  mutate(ip_t3_share = 100 * ip_t3 / ip_t1, india_t3_share = 100 * in_t3 / in_t1)
write_csv(t13, "output/tables/tier3_share_IndiaPakistan_vs_India_no_consortia.csv")
print(t13)
print(su_wide |> slice_max(increase, n = 12) |> select(area, tier3, increase, starts_with("pct")) |> mutate(across(starts_with("pct"), ~round(.x, 1))))
print(su |> group_by(period) |> summarise(records = first(records)))

# ---- 4f. Tier 2 with a second journal set: SJR 2022 ranks 51-100 (Section 6.3) ----
read_y16 <- function(f) {
  lines <- sub("^\ufeff", "", readLines(file.path("data/wos_2016", f), encoding = "UTF-8", warn = FALSE))
  rows <- Filter(function(p) length(p) >= 2 && grepl("^\\d{4}$", trimws(p[1])), strsplit(lines, "\t"))
  tibble(year = 2016:2025) |>
    left_join(tibble(year = as.integer(sapply(rows, `[`, 1)), n = as.numeric(sapply(rows, `[`, 2))), by = "year") |>
    mutate(n = coalesce(n, 0))
}
pooled_ric <- function(W, I, P, C, set) {
  tibble(year = 2016:2025, W, I, P, C) |>
    mutate(period = case_when(year <= 2019 ~ "2016-2019", year <= 2022 ~ "2020-2022", TRUE ~ "2023-2025")) |>
    (\(d) bind_rows(d, mutate(d, period = "2016-2025")))() |>
    group_by(period) |>
    summarise(world = sum(W), india = sum(I), pakistan = sum(P), india_pakistan = sum(C),
              exp = sum(I * P / W), .groups = "drop") |>
    mutate(set = set, share_of_India = round(100 * india_pakistan / india, 1),
           share_of_Pakistan = round(100 * india_pakistan / pakistan, 1),
           RIC = round(india_pakistan / exp, 1),
           CI_low  = round(qchisq(0.025, 2 * india_pakistan) / 2 / exp, 1),
           CI_high = round(qchisq(0.975, 2 * (india_pakistan + 1)) / 2 / exp, 1)) |>
    select(set, period, world, india, pakistan, india_pakistan, share_of_India, share_of_Pakistan, RIC, CI_low, CI_high)
}
t2_16 <- function(k) filter(read_years(paste0("T2_", k, ".txt")), year >= 2016)$n
t2b <- bind_rows(
  pooled_ric(read_y16("T2B_WORLD.txt")$n, read_y16("T2B_INDIA.txt")$n, read_y16("T2B_PAKISTAN.txt")$n,
             read_y16("T2B_INDIA_PAKISTAN.txt")$n, "Top 51-100 (new)"),
  pooled_ric(t2_16("WORLD"), t2_16("INDIA"), t2_16("PAKISTAN"), t2_16("INDIA_PAKISTAN"), "Top 50 (Table A1)"))
write_csv(t2b, "output/tables/tier2_second_journal_set.csv")
print(t2b, width = Inf)

# ---- 4g. Shares of internationally co-authored articles, 2016-2025 (Section 6.6) ----
intl <- tibble(year = 2016:2025,
               IN_ALL = read_y16("IN_ALL.txt")$n, IN_INTL = read_y16("IN_INTL.txt")$n,
               PK_ALL = read_y16("PK_ALL.txt")$n, PK_INTL = read_y16("PK_INTL.txt")$n,
               IP = filter(read_years("T1_INDIA_PAKISTAN.txt"), year >= 2016)$n,
               IP_nogp = read_y16("T1_INDIA_PAKISTAN_NOGP.txt")$n) |>
  mutate(India_pct_intl = round(100 * IN_INTL / IN_ALL, 1), Pakistan_pct_intl = round(100 * PK_INTL / PK_ALL, 1),
         IP_pct_India_intl = round(100 * IP / IN_INTL, 1), IP_pct_Pakistan_intl = round(100 * IP / PK_INTL, 1))
write_csv(intl, "output/tables/international_shares_2016_2025.csv")
intl_p <- intl |>
  mutate(period = case_when(year <= 2019 ~ "2016-2019", year <= 2022 ~ "2020-2022", TRUE ~ "2023-2025")) |>
  group_by(period) |>
  summarise(across(c(IN_ALL, IN_INTL, PK_ALL, PK_INTL, IP, IP_nogp), sum), .groups = "drop") |>
  transmute(period, India_pct_intl = 100 * IN_INTL / IN_ALL, Pakistan_pct_intl = 100 * PK_INTL / PK_ALL,
            IP_pct_India_intl = 100 * IP / IN_INTL, IP_pct_Pakistan_intl = 100 * IP / PK_INTL,
            IPnogp_pct_India_intl = 100 * IP_nogp / IN_INTL, IPnogp_pct_Pakistan_intl = 100 * IP_nogp / PK_INTL) |>
  mutate(across(-period, ~ round(.x, 2)))
write_csv(intl_p, "output/tables/international_shares_by_period.csv")
growth <- function(v) round(mean(v[intl$year >= 2023]) / mean(v[intl$year <= 2019]), 2)   # mean per year, P1 to P3
print(intl_p, width = Inf)
print(sapply(select(intl, IN_ALL, IN_INTL, PK_ALL, PK_INTL, IP, IP_nogp), growth))

# ---- 5. Figures ---------------------------------------------------------------
# Colours: validated categorical slots (identity follows the partner in every
# figure); Pakistan, the focal partner, is drawn in black with a heavier line.
COL <- c("Pakistan" = "#191919", "USA" = "#257de0", "Saudi Arabia" = "#f47230",
         "China" = "#00b894", "England" = "#f2a600", "South Korea" = "#ee7fac")
SHP <- c("Pakistan" = 16, "USA" = 15, "Saudi Arabia" = 17, "China" = 18,
         "England" = 4, "South Korea" = 3)
# first serif font installed on this computer (Liberation Serif on Linux, Times New Roman on Windows/macOS)
FONT <- c(intersect(c("Liberation Serif", "Times New Roman", "Times"), systemfonts::system_fonts()$family), "serif")[1]
W_IN <- 4.5                                     # CJSIM text width (2-inch margins)

theme_paper <- function(base = 8) {
  theme_minimal(base_size = base, base_family = FONT) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "#e6e6e6", linewidth = 0.25),
          axis.text  = element_text(colour = "#333333"),
          axis.title = element_text(colour = "#191919"),
          plot.title = element_text(face = "bold", size = base + 0.5),
          plot.tag   = element_text(face = "bold", size = base + 1),
          legend.position = "bottom", legend.title = element_blank(),
          legend.key.width = unit(14, "pt"), legend.key.height = unit(8, "pt"),
          legend.spacing.y = unit(1, "pt"),
          plot.margin = margin(4, 6, 4, 4))
}
save_fig <- function(p, name, h) {
  ggsave(file.path("output/figures", paste0(name, ".png")), p, width = W_IN, height = h,
         dpi = 600, device = ragg::agg_png, bg = "white")
  if (capabilities("cairo"))
    ggsave(file.path("output/figures", paste0(name, ".pdf")), p, width = W_IN, height = h,
           device = cairo_pdf, bg = "white")
}
line_panel <- function(d, yvar, ylab, log = FALSE) {
  d <- d |> mutate(partner = factor(partner, levels = PARTNERS),
                   lw = if_else(partner == "Pakistan", 0.9, 0.5))
  lab <- d |> filter(year == 2025)
  p <- ggplot(d, aes(year, .data[[yvar]], colour = partner, shape = partner, group = partner)) +
    geom_line(aes(linewidth = lw)) + geom_point(size = 1.3) +
    geom_text_repel(data = lab, aes(label = partner), family = FONT, size = 2.5,
                    colour = "#191919", nudge_x = 0.6, hjust = 0, direction = "y",
                    segment.size = 0.2, segment.colour = "#999999", min.segment.length = 0,
                    xlim = c(2025.5, 2028.6), seed = 1, show.legend = FALSE) +
    scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
    scale_linewidth_identity() +
    scale_x_continuous(breaks = seq(2016, 2024, 2), limits = c(2016, 2028.6),
                       expand = expansion(mult = c(0.01, 0))) +
    labs(x = NULL, y = ylab) + theme_paper() +
    coord_cartesian(clip = "off")
  if (log) p <- p + scale_y_log10(breaks = c(0.1, 0.2, 0.5, 1, 2, 4), labels = label_number(accuracy = 0.1))
  p
}

# Figure 2 - Tier 1 share and relative intensity
d1 <- filter(ind, tier == "T1")
f2 <- (line_panel(d1, "S", "Share of India's articles (%)") + labs(tag = "(a)") +
         theme(legend.position = "none")) /
      (line_panel(d1, "RIC", "Relative intensity (log scale)", log = TRUE) +
         geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "#666666") +
         labs(tag = "(b)")) +
  plot_layout(heights = c(1, 1))
save_fig(f2, "Figure2_tier1_share_RIC", 6.2)

# Figure 3 - composition of India-Pakistan articles, Tier 1
comp <- ipc |> select(year, physics, other_group, no_group) |>
  pivot_longer(-year, names_to = "type", values_to = "n") |>
  mutate(type = factor(type, levels = c("no_group", "other_group", "physics"),
                       labels = c("No group author", "Other consortia (group author)",
                                  "Physics consortia (CMS, ALICE, BESIII and others)")))
f3a <- ggplot(comp, aes(year, n, fill = type)) +
  geom_col(width = 0.75, colour = "white", linewidth = 0.25) +
  scale_fill_manual(values = c("#cfcfcf", "#8c8c8c", "#3d3d3d")) +
  scale_x_continuous(breaks = YEARS) +
  scale_y_continuous(labels = label_comma(), expand = expansion(mult = c(0, 0.04))) +
  labs(x = NULL, y = "India-Pakistan articles", tag = "(a)") + theme_paper() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  guides(fill = guide_legend(ncol = 1, reverse = TRUE))
hub <- ipc |> select(year, `Saudi Arabia` = pct_saudi, China = pct_china) |>
  pivot_longer(-year, names_to = "partner", values_to = "pct")
f3b <- ggplot(hub, aes(year, pct, colour = partner, shape = partner)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
  geom_text(data = filter(hub, year == 2025), aes(label = partner), family = FONT, size = 2.5,
            colour = "#191919", hjust = 0, nudge_x = 0.4, show.legend = FALSE) +
  scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
  scale_x_continuous(breaks = seq(2016, 2024, 2), limits = c(2016, 2027.2)) +
  scale_y_continuous(limits = c(0, 65), labels = function(x) paste0(x, "%")) +
  labs(x = NULL, y = "India-Pakistan articles that\nalso include the country", tag = "(b)") +
  theme_paper()
save_fig(f3a / f3b + plot_layout(heights = c(1.15, 1)), "Figure3_IndiaPakistan_composition", 6.0)

# Figure 4 - Tier 2 India-Pakistan articles by type and period
t2c <- recs |> count(period, type) |>
  complete(period = unique(PERIODS$period),
           type = c("India and Pakistan only", "Small multi-country (3-10 countries, <=100 authors)",
                    "Consortium (>100 authors or >10 countries)"), fill = list(n = 0)) |>
  mutate(type = factor(type, levels = c("India and Pakistan only",
                                        "Small multi-country (3-10 countries, <=100 authors)",
                                        "Consortium (>100 authors or >10 countries)")))
f4 <- ggplot(t2c, aes(period, n, fill = type)) +
  geom_col(width = 0.6, colour = "white", linewidth = 0.3) +
  geom_text(data = filter(t2c, n > 0), aes(label = n), position = position_stack(vjust = 0.5),
            family = FONT, size = 2.6, colour = ifelse(filter(t2c, n > 0)$type ==
              "Consortium (>100 authors or >10 countries)", "white", "#191919")) +
  scale_fill_manual(values = c("#ffffff", "#bdbdbd", "#3d3d3d"), drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "India-Pakistan articles in Tier 2 journals") + theme_paper() +
  guides(fill = guide_legend(ncol = 1, override.aes = list(colour = "#999999")))
save_fig(f4, "Figure4_tier2_IndiaPakistan_by_type", 3.6)

# Figure 5 - Tier 3 relative intensity heatmap (diverging around 1 on a log scale)
d3 <- filter(ind, tier == "T3") |> mutate(partner = factor(partner, levels = rev(PARTNERS)),
                                           l2 = log2(RIC))
lim <- max(abs(d3$l2))
f5 <- ggplot(d3, aes(year, partner, fill = l2)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", RIC)), family = FONT, size = 2.2,
            colour = ifelse(abs(d3$l2) > 0.6 * lim, "white", "#191919")) +
  scale_fill_gradient2(low = "#1757ac", mid = "#efefef", high = "#dc3c3d", midpoint = 0,
                       limits = c(-lim, lim), breaks = log2(c(0.125, 0.25, 0.5, 1, 2, 4)),
                       labels = c("0.125", "0.25", "0.5", "1", "2", "4"),
                       name = "Relative intensity") +
  scale_x_continuous(breaks = YEARS, expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + theme_paper() +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
        legend.title = element_text(size = 7), legend.key.width = unit(26, "pt"),
        legend.key.height = unit(6, "pt"))
save_fig(f5, "Figure5_tier3_RIC_heatmap", 2.9)

# Figure 6 - Pakistan relative to India's other partners (H4), all articles and
# without consortium articles
rel_plot <- rel_s |> select(tier, year, `All articles` = rel, `Without consortium articles` = rel_adj) |>
  pivot_longer(-c(tier, year), names_to = "Series", values_to = "rel") |>
  mutate(Panel = recode(tier, T1 = "(a) Tier 1: overall", T3 = "(b) Tier 3: high-funded areas"))
YLO <- floor(10 * min(rel_plot$rel, na.rm = TRUE) - 0.5) / 10
YHI <- ceiling(10 * max(rel_plot$rel, na.rm = TRUE) + 2.5) / 10
events <- tibble(x = c(2016.7, 2019.15, 2019.6, 2025.3),
                 lab = c("Uri (Sep 2016)", "Pulwama, Balakot\n(Feb 2019)", "Article 370\n(Aug 2019)", "Pahalgam\n(Apr 2025)"),
                 y = YHI - c(0.05, 0.05, 0.22, 0.05), hj = c(1, 1, 0, 1),
                 xt = x + c(-0.08, -0.08, 0.08, -0.08))
ev_lab <- crossing(events, Panel = unique(rel_plot$Panel)) |> filter(Panel == "(a) Tier 1: overall")
f6 <- ggplot(rel_plot, aes(year, rel, colour = Series, shape = Series, linetype = Series)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = "#666666") +
  geom_vline(data = events, aes(xintercept = x), linetype = "dotted", linewidth = 0.3, colour = "#666666") +
  geom_text(data = ev_lab, aes(x = xt, y = y, label = lab, hjust = hj), family = FONT, size = 1.9,
            colour = "#444444", lineheight = 0.9, inherit.aes = FALSE) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.4) +
  facet_wrap(~Panel, ncol = 1) +
  scale_colour_manual(values = c("#191919", "#257de0")) +
  scale_shape_manual(values = c(16, 17)) + scale_linetype_manual(values = c("solid", "longdash")) +
  scale_x_continuous(breaks = YEARS, limits = c(2015.8, 2025.9)) +
  scale_y_continuous(limits = c(YLO, YHI), breaks = seq(0.2, 3, 0.2)) +
  labs(x = NULL, y = "Pakistan's RIC index relative to\nthe median of India's other partners") +
  theme_paper() + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                        strip.text = element_text(hjust = 0, face = "bold", size = 8))
save_fig(f6, "Figure6_pakistan_relative_to_partners", 5.2)

# Figure 7 - growth of collaboration share by partner and tier (CAGR)
f7d <- summ |> mutate(Tier = factor(TIERS[tier], levels = TIERS),
                      partner = factor(partner, levels = rev(PARTNERS)))
f7 <- ggplot(f7d, aes(CAGR, partner, shape = Tier, colour = Tier)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "#666666") +
  geom_line(aes(group = partner), colour = "#cccccc", linewidth = 0.4) +
  geom_point(size = 2, stroke = 0.6) +
  scale_shape_manual(values = c(16, 2, 15)) +
  scale_colour_manual(values = c("#191919", "#191919", "#8c8c8c")) +
  scale_x_continuous(labels = function(x) paste0(x, "%")) +
  labs(x = "Compound annual growth of collaboration share, 2016-19 to 2023-25", y = NULL) +
  theme_paper()
save_fig(f7, "Figure7_CAGR_by_partner_tier", 3.0)

RESULTS <- c("Partly supported", "Supported", "Supported for the level; the decline over time is due to consortia",
             "Not supported once consortium articles are removed")
# ---- 6. Hypothesis evidence (values quoted in Section 6) ----------------------
pk <- function(t) filter(summ, tier == t, partner == "Pakistan")
evidence <- list(
  T1_RIC_P = unlist(pk("T1")[, c("RIC_P1","RIC_P2","RIC_P3")]),
  T3_RIC_P = unlist(pk("T3")[, c("RIC_P1","RIC_P2","RIC_P3")]),
  T2_RIC_P = unlist(pk("T2")[, c("RIC_P1","RIC_P2","RIC_P3")]),
  growth_P3_P1 = summ |> transmute(tier, partner, g = RIC_P3 / RIC_P1),
  rel = rel)
saveRDS(evidence, "output/tables/evidence.rds")
# Tier 2 India-Pakistan record statistics (quoted in Section 6.3)
t2stats <- recs |> summarise(
  articles = n(), median_authors = median(n_auth), median_countries = median(n_cty),
  consortium = sum(type == "Consortium (>100 authors or >10 countries)"),
  small_multi = sum(type == "Small multi-country (3-10 countries, <=100 authors)"),
  india_pakistan_only = sum(type == "India and Pakistan only"),
  gbd = sum(gbd),
  lancet = sum(SO == "LANCET"))
write_csv(t2stats, "output/tables/tier2_IndiaPakistan_record_stats.csv")

# Table 7 (Tier 1 part only, for the manuscript)
write_csv(tab7_t1, "output/tables/Table7_tier1_composition_by_period.csv")

# Table 10 (manuscript): summary of hypothesis tests, with evidence computed above
g  <- function(t, p) { x <- filter(summ, tier == t, partner == p); x$RIC_P3 / x$RIC_P1 }
sv <- function(t, p, v) filter(summ, tier == t, partner == p)[[v]]
r3 <- t3t1 |> filter(partner == "Pakistan") |> select(period, ratio_T3_T1) |> tibble::deframe()
f2 <- function(x) sprintf("%.2f", x)
years_below <- ind |> filter(partner == "Pakistan", tier != "T2") |>
  select(tier, year, RIC) |> pivot_wider(names_from = tier, values_from = RIC) |>
  summarise(n = sum(T3 < T1)) |> pull(n)
years_below_adj <- ip_s |> filter(tier != "T2") |> select(tier, year, RIC_adj) |>
  pivot_wider(names_from = tier, values_from = RIC_adj) |> summarise(n = sum(T3 < T1)) |> pull(n)
t9  <- function(t, p) filter(tab9, tier == t, substr(period, 1, 2) == p)
pl  <- function(s, t, y) filter(placebo, series == s, tier == t, year == y)
pls <- function(s, y) sprintf("%s %+.0f%% (%d of %d), Tier 3 %+.0f%% (%d of %d)", y,
  pl(s, "T1", y)$pct, pl(s, "T1", y)$n_as_large, pl(s, "T1", y)$ref_n,
  pl(s, "T3", y)$pct, pl(s, "T3", y)$n_as_large, pl(s, "T3", y)$ref_n)
tab8 <- tibble(
  Hypothesis = c("H1. India's collaboration pattern changes with partners' research and economic capacity",
                 "H2. India-Pakistan collaboration in high-impact research differs from overall collaboration",
                 "H3. India-Pakistan collaboration in high-funded areas is weaker, relative to expectation, than overall",
                 "H4. India-Pakistan collaboration declines after major bilateral crises"),
  Evidence = c(
    sprintf("Tier 1 share: Saudi Arabia CAGR %.1f%%, China %.1f%%, South Korea %.1f%%; USA slope %.3f pp/yr (95%% CI %.3f to %.3f). RIC growth P1 to P3: Saudi Arabia \u00d7%s, South Korea \u00d7%s, England \u00d7%s, USA \u00d7%s, China \u00d7%s (China's RIC slope 95%% CI %.3f to %.3f).",
            sv("T1","Saudi Arabia","CAGR"), sv("T1","China","CAGR"), sv("T1","South Korea","CAGR"),
            sv("T1","USA","S_slope"), sv("T1","USA","S_lo"), sv("T1","USA","S_hi"),
            f2(g("T1","Saudi Arabia")), f2(g("T1","South Korea")), f2(g("T1","England")),
            f2(g("T1","USA")), f2(g("T1","China")), sv("T1","China","R_lo"), sv("T1","China","R_hi")),
    sprintf("Share slope: Tier 1 %.3f pp/yr (95%% CI %.3f to %.3f); Tier 2 %.3f (95%% CI %.3f to %.3f). %d of %d Tier 2 India-Pakistan articles are consortium articles; %d are India-Pakistan only.",
            sv("T1","Pakistan","S_slope"), sv("T1","Pakistan","S_lo"), sv("T1","Pakistan","S_hi"),
            sv("T2","Pakistan","S_slope"), sv("T2","Pakistan","S_lo"), sv("T2","Pakistan","S_hi"),
            t2stats$consortium, t2stats$articles, t2stats$india_pakistan_only),
    sprintf("Tier 3 RIC below Tier 1 RIC in %d of %d years (all articles) and in %d of %d years without consortia. Ratio of Tier 3 to Tier 1 RIC, P1 to P3: all articles %s to %s; without consortia %s to %s.",
            years_below, length(YEARS), years_below_adj, length(YEARS), f2(r3[["P1"]]), f2(r3[["P3"]]),
            f2(ratio_adj$ratio_T3_T1_adj[1]), f2(ratio_adj$ratio_T3_T1_adj[3])),
    sprintf("Pooled RIC, P1 / P2 / P3. All articles: Tier 1 %s / %s / %s; Tier 3 %s / %s / %s. Without consortia: Tier 1 %s / %s / %s; Tier 3 %s / %s / %s. Change in Pakistan's relative index, with the number of %s other partner-years that fell as much: all articles, Tier 1 %s; %s. Without consortia, Tier 1 %s; %s.",
            f2(t9("T1","P1")$R), f2(t9("T1","P2")$R), f2(t9("T1","P3")$R),
            f2(t9("T3","P1")$R), f2(t9("T3","P2")$R), f2(t9("T3","P3")$R),
            f2(t9("T1","P1")$Ra), f2(t9("T1","P2")$Ra), f2(t9("T1","P3")$Ra),
            f2(t9("T3","P1")$Ra), f2(t9("T3","P2")$Ra), f2(t9("T3","P3")$Ra),
            pl("All articles", "T1", 2017)$ref_n,
            pls("All articles", 2017), pls("All articles", 2020),
            pls("Without consortia", 2017), pls("Without consortia", 2020))),
  Result = RESULTS)
write_csv(tab8, "output/tables/Table8_hypotheses_summary.csv")
print(tab8$Evidence)

cat("Done. Tables in output/tables, figures in output/figures\n")
