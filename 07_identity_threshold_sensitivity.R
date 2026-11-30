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
# Script:  07_identity_threshold_sensitivity.R
# Purpose: Sensitivity of the results to the minimum identity to the
#          reference database. The curated OTUs (before merging) are filtered
#          at thresholds from 92% (main analysis) to 99%; a taxon is retained
#          in a water sample when at least one of its OTUs with identity at or
#          above the threshold has reads in that sample. The traditional data,
#          the regional pool (119 taxa), the tree and the functional space are
#          kept fixed, so that only the eDNA detections change.
# Input:   SuppInfo_S1.xlsx (sheets 2_reads_without_artefacts,
#          2_reads_curation_decisions, 2_FINAL_eDNA_presence_absence and
#          3_analysis_input); phylogeny/ and functional/raw/ (from 01-03)
# Output:  integrated/{results,figures}
# =============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
  library(ggplot2)
  library(patchwork)
})
source("sensitivity_functions.R")

occ_file <- "SuppInfo_S1.xlsx"
out_res <- "integrated/results"
out_fig <- "integrated/figures"
thresholds <- 92:99

# -----------------------------------------------------------------------------
# 1. Fixed data: pool, tree, functional space, traditional occurrences
# -----------------------------------------------------------------------------
tip_names <- read.csv("phylogeny/results/taxon_tip_match.csv")
tip <- setNames(tip_names$Tree_tip, trimws(tip_names$Taxon))
tree <- read.tree("phylogeny/data/pool_tree_119taxa.nwk")
coords <- as.matrix(read.csv("functional/raw/data/functional_space_pcoa.csv", row.names = 1, check.names = FALSE))
pool <- read.xlsx("pool_taxa_traits.xlsx", sheet = 1)
taxonomy <- read_excel(occ_file, sheet = "taxa_list") %>% select(Order, Family, Taxon) %>% as.data.frame()

occ <- as.data.frame(read_excel(occ_file, sheet = "3_analysis_input"))
occ$Identification <- trimws(occ$Identification)
units <- sort(unique(occ$Locality))
pa_trad <- occ %>% filter(Sampling_Method == "Traditional") %>% distinct(Sampling_Method, Locality, sp = Identification)
pa_edna_main <- occ %>% filter(Sampling_Method == "eDNA") %>% distinct(Sampling_Method, Locality, sp = Identification)

# -----------------------------------------------------------------------------
# 2. OTU -> final taxon, and OTU occurrences per stream-campaign unit
# -----------------------------------------------------------------------------
final <- as.data.frame(read_excel(occ_file, sheet = "2_FINAL_eDNA_presence_absence"))
otus <- as.data.frame(read_excel(occ_file, sheet = "2_reads_without_artefacts"))
decisions <- as.data.frame(read_excel(occ_file, sheet = "2_reads_curation_decisions"))

final_name <- function(genus, species) {
  sp <- trimws(gsub(" ", "", ifelse(is.na(species), "", species)))
  sp <- gsub("\\b(cf|aff)\\. ", "", sp)
  ifelse(sp == "", paste(genus, "sp."), sp)
}
final$Taxon <- final_name(final$Genus, final$Species)
stopifnot(setequal(final$Taxon, pa_edna_main$sp))

# merged OTUs point to the representative OTU (kept in the final dataset) of their merge group;
# when a group holds several final OTUs, the one of the same genus (and name) is used
group_of <- setNames(decisions$merge_group, decisions$seq_id)
final$group <- group_of[final$seq_id]
otu_taxon <- vapply(otus$seq_id, function(o) {
  if (o %in% final$seq_id) return(final$Taxon[final$seq_id == o])
  g <- otus$Genus[otus$seq_id == o]
  nm <- final_name(g, otus$Species[otus$seq_id == o])
  cand <- final[final$group == group_of[[o]] & final$Genus == g, ]
  if (nrow(cand) > 1) cand <- cand[cand$Taxon == nm, ]
  if (nrow(cand) == 1) return(cand$Taxon)
  if (nm %in% final$Taxon) nm else NA_character_
}, character(1))
names(otu_taxon) <- otus$seq_id

sample_cols <- grep("^R[ABCW][0-9]", names(otus), value = TRUE)
locality_of <- function(col) {
  m <- regmatches(col, regexec("^(R[ABCW][0-9])_?[LMR][0-9](?:_([0-9]{2}_[0-9]{2}))?$", col))[[1]]
  paste0(m[2], "_", ifelse(m[3] == "", "08_22", m[3]))
}
otu_occ <- otus %>%
  mutate(Taxon = otu_taxon) %>%
  filter(!is.na(Taxon)) %>%
  select(seq_id, Taxon, pident, all_of(sample_cols)) %>%
  pivot_longer(all_of(sample_cols), names_to = "sample", values_to = "reads") %>%
  filter(reads > 0) %>%
  mutate(Locality = vapply(sample, locality_of, character(1)))

edna_at <- function(thr) otu_occ %>% filter(pident >= thr) %>%
  distinct(Locality, sp = Taxon) %>% mutate(Sampling_Method = "eDNA")

# the 92% filter must reproduce the eDNA dataset of the main analysis exactly
chk <- edna_at(92)
stopifnot(nrow(chk) == nrow(pa_edna_main),
          nrow(dplyr::setdiff(chk %>% select(Locality, sp), pa_edna_main %>% select(Locality, sp))) == 0)

# -----------------------------------------------------------------------------
# 3. Analyses at each threshold
# -----------------------------------------------------------------------------
res <- lapply(thresholds, function(thr) {
  ed <- edna_at(thr)
  out <- diversity_summary(bind_rows(pa_trad, ed), tip, tree, coords, units)
  lost <- setdiff(pa_edna_main$sp, ed$sp)
  tx <- taxonomy %>% filter(Taxon %in% unique(ed$sp))
  tx_all <- taxonomy %>% filter(Taxon %in% unique(pa_edna_main$sp))
  # lineages present in the 92% eDNA dataset that are lost entirely at this threshold
  fam_lost <- setdiff(tx_all$Family, tx$Family); ord_lost <- setdiff(tx_all$Order, tx$Order)
  # lineages that disappear from the whole combined dataset (not recorded by traditional sampling either)
  comb <- taxonomy %>% filter(Taxon %in% union(unique(ed$sp), pa_trad$sp))
  list(
    taxa = data.frame(Threshold = thr, eDNA_taxa = length(unique(ed$sp)), eDNA_families = n_distinct(tx$Family),
                      eDNA_orders = n_distinct(tx$Order), eDNA_detections = nrow(ed),
                      Taxa_lost = length(lost), Families_lost_from_eDNA = paste(sort(fam_lost), collapse = ", "),
                      Orders_lost_from_eDNA = paste(sort(ord_lost), collapse = ", "),
                      Combined_taxa = n_distinct(comb$Taxon), Combined_families = n_distinct(comb$Family),
                      Combined_orders = n_distinct(comb$Order),
                      Units_without_eDNA_taxa = length(setdiff(units, ed$Locality))),
    gamma = cbind(Threshold = thr, out$gamma),
    indices_season = cbind(Threshold = thr, out$indices_season),
    gain_season = cbind(Threshold = thr, out$gain_season),
    lost_taxa = if (length(lost)) data.frame(Threshold = thr, Taxon = sort(lost)) else NULL
  )
})
taxa_tab <- bind_rows(lapply(res, `[[`, "taxa"))
gamma_tab <- bind_rows(lapply(res, `[[`, "gamma"))
indices_tab <- bind_rows(lapply(res, `[[`, "indices_season"))
gain_tab <- bind_rows(lapply(res, `[[`, "gain_season"))
lost_tab <- bind_rows(lapply(res, `[[`, "lost_taxa")) %>% left_join(taxonomy, by = "Taxon") %>%
  group_by(Taxon) %>% mutate(First_threshold_lost = min(Threshold)) %>% ungroup() %>%
  filter(Threshold == First_threshold_lost) %>% select(First_threshold_lost, Order, Family, Taxon) %>%
  left_join(otu_occ %>% group_by(Taxon) %>% summarise(Max_identity = max(pident)), by = "Taxon") %>%
  mutate(Traditional_sampling = ifelse(Taxon %in% pa_trad$sp, "Yes", "No")) %>%
  arrange(First_threshold_lost, Order, Family, Taxon)

write.csv(taxa_tab, file.path(out_res, "threshold_taxa.csv"), row.names = FALSE)
write.csv(gamma_tab, file.path(out_res, "threshold_gamma.csv"), row.names = FALSE)
write.csv(indices_tab, file.path(out_res, "threshold_indices_season.csv"), row.names = FALSE)
write.csv(gain_tab, file.path(out_res, "threshold_gain_season.csv"), row.names = FALSE)
write.csv(lost_tab, file.path(out_res, "threshold_lost_taxa.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. Figure S5
# -----------------------------------------------------------------------------
axis_grey <- "grey20"; title_grey <- "grey20"
fig_theme <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          axis.line = element_line(colour = axis_grey, linewidth = 0.4),
          axis.ticks = element_line(colour = axis_grey, linewidth = 0.4),
          axis.text = element_text(colour = axis_grey), axis.title = element_text(colour = axis_grey),
          legend.text = element_text(colour = axis_grey), legend.title = element_text(colour = axis_grey),
          strip.text = element_text(colour = axis_grey, size = base_size),
          plot.title = element_text(face = "bold", size = base_size + 1.5, colour = title_grey, hjust = 0.5),
          legend.position = "bottom")
}
method_cols <- c(Traditional = "#d1495b", eDNA = "#2a78b5", Combined = "#b8860b")
source_cols <- c("Added by traditional" = "#d1495b", "Added by eDNA" = "#2a78b5")
x_scale <- scale_x_continuous(breaks = thresholds, labels = paste0(thresholds, "%"))
main_line <- geom_vline(xintercept = 92, linetype = "dashed", colour = "grey60", linewidth = 0.4)

pa_d <- taxa_tab %>% select(Threshold, Taxa = eDNA_taxa, Families = eDNA_families, Orders = eDNA_orders) %>%
  pivot_longer(-Threshold, names_to = "Level") %>% mutate(Level = factor(Level, levels = c("Taxa", "Families", "Orders")))
pA <- ggplot(pa_d, aes(Threshold, value)) + main_line +
  geom_line(colour = method_cols["eDNA"], linewidth = 0.6) + geom_point(colour = method_cols["eDNA"], size = 1.8) +
  facet_wrap(~Level, scales = "free_y") + x_scale +
  scale_y_continuous(breaks = function(l) { b <- unique(round(pretty(l))); b[b >= l[1] & b <= l[2]] }) +
  labs(x = "Minimum identity to the reference database", y = "Number recorded by eDNA",
       title = "Lineages Retained in the eDNA Dataset") + fig_theme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

gb <- gamma_tab %>% filter(Method != "Traditional") %>% select(Threshold, Method, S_rel, PD_rel, FRic_rel) %>%
  pivot_longer(c(S_rel, PD_rel, FRic_rel), names_to = "Index") %>%
  mutate(Index = factor(recode(Index, S_rel = "Richness", PD_rel = "PD", FRic_rel = "FRic"), levels = index_labels),
         Method = factor(Method, levels = names(method_cols)))
trad_ref <- gamma_tab %>% filter(Method == "Traditional", Threshold == 92) %>%
  select(S_rel, PD_rel, FRic_rel) %>% pivot_longer(everything(), names_to = "Index") %>%
  mutate(Index = factor(recode(Index, S_rel = "Richness", PD_rel = "PD", FRic_rel = "FRic"), levels = index_labels))
pB <- ggplot(gb, aes(Threshold, value, colour = Method)) + main_line +
  geom_hline(data = trad_ref, aes(yintercept = value, colour = "Traditional"), linetype = "dotted", linewidth = 0.6) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.8) +
  facet_wrap(~Index) + x_scale + scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = method_cols, breaks = names(method_cols), name = NULL) +
  labs(x = "Minimum identity to the reference database", y = "Proportion of the regional pool",
       title = "Regional Diversity Recovered") + fig_theme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

gc <- gain_tab %>% pivot_longer(c(Mean_eDNA, Mean_Trad), names_to = "Source", values_to = "value") %>%
  mutate(Source = factor(recode(Source, Mean_eDNA = "Added by eDNA", Mean_Trad = "Added by traditional"),
                         levels = names(source_cols)),
         Index = factor(Index, levels = index_labels), Signif = ifelse(p < 0.05, "P < 0.05", "P ≥ 0.05"))
pC <- ggplot(gc, aes(Threshold, value, colour = Source)) + main_line +
  geom_line(linewidth = 0.6) + geom_point(aes(shape = Signif), size = 2, fill = "white") +
  facet_grid(Season ~ Index) + x_scale + scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = source_cols, name = NULL) +
  scale_shape_manual(values = c("P < 0.05" = 16, "P ≥ 0.05" = 21), name = "eDNA vs traditional") +
  labs(x = "Minimum identity to the reference database", y = "Share of the combined diversity\ncontributed exclusively by each method",
       title = "Exclusive Contribution of Each Sampling Method") + fig_theme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

figS5 <- (pA / pB / pC) + plot_layout(heights = c(1, 1, 1.9)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(colour = title_grey, face = "bold"))
ggsave(file.path(out_fig, "figS5_identity_threshold.png"), figS5, width = 9, height = 12.5, dpi = 300, bg = "white")
ggsave(file.path(out_fig, "figS5_identity_threshold.pdf"), figS5, width = 9, height = 12.5, device = cairo_pdf)

print(taxa_tab)
print(gamma_tab %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
print(as.data.frame(gain_tab %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
print(as.data.frame(lost_tab))
