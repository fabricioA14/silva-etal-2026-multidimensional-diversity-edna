# =============================================================================
# Rethinking stream fish assessments: environmental DNA broadens the
# multidimensional diversity of assemblages in Eastern Amazonia
#
# Authors: Derlan José Ferreira Silva and Fabricio dos Anjos Santa Rosa (joint first authors),
#          Cintia Oliveira Carvalho, Silvia Britto Barreto,
#          Silvana Melo Sviggum, Anna Karolina Oliveira de Queiroz,
#          Enki Gautier, Marcia da Silva Anjos, Jarl Andreas Anmarkrud,
#          João Bráullio de Luna Sales, Quentin Mauvisseau, Hugo de Boer,
#          Jonathan Stuart Ready
# Contact: Jonathan Stuart Ready (jonready@ufpa.br; jonathan.ready@gmail.com)
#
# Script:  08_tip_allocation_sensitivity.R
# Purpose: Sensitivity of the phylogenetic results to the tips assigned to
#          taxa absent from the time-calibrated tree (Table S1). In each of
#          999 randomizations, taxa represented by a congener receive a random
#          tip of the same genus, and taxa represented by a member of a closely
#          related genus receive a random tip of the same family (tips not used
#          by other taxa of the pool, sampled without replacement). Taxa
#          represented by their own tip or by a junior synonym are kept fixed.
#          PD is recomputed for all units, sampling categories and seasons.
# Input:   SuppInfo_S1.xlsx (sheets 3_analysis_input and Table_S1);
#          phylogeny/ (from 01)
# Output:  integrated/{results,figures}
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(patchwork)
})
source("sensitivity_functions.R")

set.seed(2024)
n_rand <- 999
occ_file <- "SuppInfo_S1.xlsx"
out_res <- "integrated/results"
out_fig <- "integrated/figures"

# -----------------------------------------------------------------------------
# 1. Data
# -----------------------------------------------------------------------------
full_tree <- read.nexus(list.files("phylogeny/data", pattern = "time_tree\\.tre$", full.names = TRUE))
tip_names <- read.csv("phylogeny/results/taxon_tip_match.csv")
tip_main <- setNames(tip_names$Tree_tip, trimws(tip_names$Taxon))
coords <- as.matrix(read.csv("functional/raw/data/functional_space_pcoa.csv", row.names = 1, check.names = FALSE))

s1 <- as.data.frame(read_excel(occ_file, sheet = "Table_S1", skip = 2))
names(s1) <- c("Order", "Family", "Taxon", "Tip", "Representation")
s1 <- s1 %>% filter(!is.na(Taxon)) %>% mutate(Taxon = trimws(Taxon))
stopifnot(setequal(s1$Taxon, names(tip_main)))

occ <- as.data.frame(read_excel(occ_file, sheet = "3_analysis_input"))
occ$Identification <- trimws(occ$Identification)
pa <- occ %>% distinct(Sampling_Method, Locality, sp = Identification)
units <- sort(unique(occ$Locality))

# -----------------------------------------------------------------------------
# 2. Candidate tips of each surrogate taxon
# -----------------------------------------------------------------------------
genus_of <- function(t) sapply(strsplit(t, "_"), `[`, 2)
family_of <- function(t) sapply(strsplit(t, "_"), `[`, 1)
all_tips <- full_tree$tip.label

# Curimatopsis cryptica is the same species as Curimatopsis crypticus (gender agreement), so it is kept fixed
s1$Random <- s1$Representation %in% c("Congener", "Member of a closely related genus") &
  !(s1$Taxon == "Curimatopsis crypticus")
fixed_tips <- tip_main[s1$Taxon[!s1$Random]]
candidates <- lapply(s1$Taxon[s1$Random], function(tx) {
  t0 <- tip_main[[tx]]
  rep_type <- s1$Representation[s1$Taxon == tx]
  cand <- if (rep_type == "Congener") all_tips[genus_of(all_tips) == genus_of(t0)] else
    all_tips[family_of(all_tips) == family_of(t0)]
  setdiff(cand, fixed_tips)
})
names(candidates) <- s1$Taxon[s1$Random]
cand_tab <- data.frame(Taxon = names(candidates), Representation = s1$Representation[s1$Random],
                       Main_tip = unname(tip_main[names(candidates)]), N_candidate_tips = lengths(candidates))

draw_tips <- function() {
  tp <- tip_main; used <- fixed_tips
  # taxa with fewer candidates first, so that sampling without replacement is always possible
  for (tx in names(sort(lengths(candidates)))) {
    cand <- setdiff(candidates[[tx]], used)
    tp[[tx]] <- if (length(cand) == 1) cand else sample(cand, 1)
    used <- c(used, tp[[tx]])
  }
  tp
}

run_once <- function(tp) {
  tr <- keep.tip(full_tree, unname(tp))
  out <- diversity_summary(pa, tp, tr, coords, units, with_fric = FALSE)
  list(gamma = out$gamma %>% select(Method, PD_rel),
       indices = out$indices_season %>% select(Season, Method, PD_rel),
       gain = out$gain_season %>% filter(Index == "PD") %>% select(Season, Mean_eDNA, Mean_Trad, p))
}

# -----------------------------------------------------------------------------
# 3. Observed (tips of the main analysis) and randomizations
# -----------------------------------------------------------------------------
obs <- run_once(tip_main)
rand <- lapply(seq_len(n_rand), function(i) {
  r <- run_once(draw_tips())
  list(gamma = cbind(Run = i, r$gamma), indices = cbind(Run = i, r$indices), gain = cbind(Run = i, r$gain))
})
r_gamma <- bind_rows(lapply(rand, `[[`, "gamma"))
r_indices <- bind_rows(lapply(rand, `[[`, "indices"))
r_gain <- bind_rows(lapply(rand, `[[`, "gain"))

q <- function(x) c(Median = median(x), Q2.5 = unname(quantile(x, 0.025)), Q97.5 = unname(quantile(x, 0.975)))
summ_gamma <- r_gamma %>% group_by(Method) %>%
  summarise(Observed = obs$gamma$PD_rel[match(first(Method), obs$gamma$Method)],
            Median = median(PD_rel), Q2.5 = quantile(PD_rel, 0.025), Q97.5 = quantile(PD_rel, 0.975), .groups = "drop")
summ_indices <- r_indices %>% group_by(Season, Method) %>%
  summarise(Median = median(PD_rel), Q2.5 = quantile(PD_rel, 0.025), Q97.5 = quantile(PD_rel, 0.975), .groups = "drop") %>%
  left_join(obs$indices %>% rename(Observed = PD_rel), by = c("Season", "Method")) %>%
  relocate(Observed, .after = Method)
summ_gain <- r_gain %>% group_by(Season) %>%
  summarise(Median_eDNA = median(Mean_eDNA), Q2.5_eDNA = quantile(Mean_eDNA, 0.025), Q97.5_eDNA = quantile(Mean_eDNA, 0.975),
            Median_Trad = median(Mean_Trad), Q2.5_Trad = quantile(Mean_Trad, 0.025), Q97.5_Trad = quantile(Mean_Trad, 0.975),
            Prop_eDNA_greater = mean(Mean_eDNA > Mean_Trad), Prop_P_below_0.05 = mean(p < 0.05),
            Median_p = median(p), .groups = "drop") %>%
  left_join(obs$gain %>% rename(Observed_eDNA = Mean_eDNA, Observed_Trad = Mean_Trad, Observed_p = p), by = "Season")

write.csv(cand_tab, file.path(out_res, "tips_candidates.csv"), row.names = FALSE)
write.csv(summ_gamma, file.path(out_res, "tips_gamma_pd.csv"), row.names = FALSE)
write.csv(summ_indices, file.path(out_res, "tips_indices_season_pd.csv"), row.names = FALSE)
write.csv(summ_gain, file.path(out_res, "tips_gain_season_pd.csv"), row.names = FALSE)
write.csv(r_gain, file.path(out_res, "tips_gain_season_pd_runs.csv"), row.names = FALSE)

print(cand_tab)
print(as.data.frame(summ_gamma))
print(as.data.frame(summ_indices))
print(as.data.frame(summ_gain))
