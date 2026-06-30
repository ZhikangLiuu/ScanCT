library(dplyr)
library(tidyr)

data_dir <- '/path/to/project/2026_work/covid_data_fromtian/data'
tp_dir   <- file.path(data_dir, 'timepoint_data')
out_dir  <- '/path/to/project/2026_work/covid_data_fromtian/01_Moderate_recover_rate'

# ── 1. Load metadata for 3-tp patients ────────────────────────────────────────
meta3 <- read.csv(file.path(tp_dir, 'meta_3datapoints.csv'))

# Extract timepoint number from sample name (e.g. "1-2" → 2)
meta3$tp_num <- as.integer(sub('.*-', '', meta3$sample))

# ── 2. Get one WHO score per patient × timepoint (deduplicate) ────────────────
who_per_tp <- meta3 %>%
  select(patient, tp_num, Who_Ordinal_Scale) %>%
  distinct()

# Sanity check: each patient should have exactly one WHO score per timepoint
n_per_pt_tp <- who_per_tp %>% count(patient, tp_num)
if (any(n_per_pt_tp$n > 1)) {
  warning('Some patient × timepoint combos have multiple WHO scores — check data')
  print(filter(n_per_pt_tp, n > 1))
}

# ── 3. Apply new WOS categorization ───────────────────────────────────────────
# 1–2: Mild | 3–5: Moderate | ≥6: Severe
# (score=0 → "Mild" by logic below, but won't appear: healthy controls → NA)
classify_wos <- function(score) {
  case_when(
    is.na(score)  ~ NA_character_,
    score <= 2    ~ "Mild",
    score <= 5    ~ "Moderate",
    TRUE          ~ "Severe"
  )
}

who_per_tp$category <- classify_wos(who_per_tp$Who_Ordinal_Scale)

# ── 4. Pivot to wide: patient | cat_T1 | cat_T2 | cat_T3 ─────────────────────
who_wide <- who_per_tp %>%
  select(patient, tp_num, category) %>%
  pivot_wider(names_from = tp_num, values_from = category,
              names_prefix = 'cat_T') %>%
  rename(cat_T1 = cat_T1, cat_T2 = cat_T2, cat_T3 = cat_T3)

cat('\n── WHO category distribution across all 3-tp patients ──\n')
print(who_wide %>% count(cat_T1, cat_T2, cat_T3) %>% arrange(desc(n)))

# ── 5. Identify G1 and G2 ─────────────────────────────────────────────────────
g1 <- who_wide %>%
  filter(cat_T1 == 'Moderate', cat_T2 == 'Moderate', cat_T3 == 'Mild')

g2 <- who_wide %>%
  filter(cat_T1 == 'Moderate', cat_T2 == 'Mild', cat_T3 == 'Mild')

cat('\n── Group sizes ──\n')
cat('G1 (Moderate→Moderate→Mild):', nrow(g1), 'patients\n')
cat('G2 (Moderate→Mild→Mild):    ', nrow(g2), 'patients\n')

cat('\nG1 patient IDs:', paste(sort(g1$patient), collapse = ', '), '\n')
cat('G2 patient IDs:', paste(sort(g2$patient), collapse = ', '), '\n')

# ── 6. Save ───────────────────────────────────────────────────────────────────
write.csv(g1, file.path(out_dir, 'g1_patients.csv'), row.names = FALSE)
write.csv(g2, file.path(out_dir, 'g2_patients.csv'), row.names = FALSE)
cat('\nSaved g1_patients.csv and g2_patients.csv to', out_dir, '\n')
