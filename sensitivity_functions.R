# =============================================================================
# Rethinking stream fish assessments: environmental DNA broadens the
# multidimensional diversity of assemblages in Eastern Amazonia
#
# Script:  sensitivity_functions.R
# Purpose: Functions shared by the sensitivity analyses (07 and 08): richness,
#          PD and FRic per sampling unit and sampling category, standardized
#          by the regional pool; exclusive contribution of each method within
#          each season; regional (gamma) diversity of each method.
# =============================================================================

suppressPackageStartupMessages({
  library(ape)
  library(picante)
  library(geometry)
  library(dplyr)
  library(tidyr)
})

season_of <- function(loc) ifelse(grepl("_08_", loc), "Dry", "Rainy")
wil <- function(x, y) suppressWarnings(wilcox.test(x, y, paired = TRUE, exact = FALSE))
methods_all <- c("Traditional", "eDNA", "Combined")
index_labels <- c(S = "Richness", PD = "PD", FRic = "FRic")

# pa: data frame with Sampling_Method (Traditional/eDNA), Locality and sp (taxon names of the pool)
# tip: named vector taxon -> tree tip; tree: tree of the pool (one tip per taxon)
# coords: functional space (taxa x axes); units: all stream-campaign units
diversity_summary <- function(pa, tip, tree, coords, units, n_pool = 119, with_fric = TRUE) {
  k <- ncol(coords)
  vol_pool <- convhulln(coords, options = "FA")$vol
  pd_pool <- sum(tree$edge.length)
  fric <- function(sp) {
    if (!with_fric || length(sp) <= k) return(NA_real_)
    tryCatch(convhulln(coords[sp, , drop = FALSE], options = "FA")$vol / vol_pool, error = function(e) NA_real_)
  }
  pd_set <- function(sp) {
    if (length(sp) == 0) return(0)
    pd(matrix(1, 1, length(sp), dimnames = list("a", tip[sp])), tree, include.root = TRUE)$PD
  }

  pa <- pa %>% distinct(Sampling_Method, Locality, sp)
  pa_all <- bind_rows(pa, pa %>% distinct(Locality, sp) %>% mutate(Sampling_Method = "Combined"))
  grid <- expand.grid(Method = methods_all, Locality = units, stringsAsFactors = FALSE)
  comms <- pa_all %>% group_by(Method = Sampling_Method, Locality) %>% summarise(sp = list(sp), .groups = "drop")
  comms <- grid %>% left_join(comms, by = c("Method", "Locality"))
  comms$sp <- lapply(comms$sp, function(x) if (is.null(x)) character(0) else x)
  comms$S <- lengths(comms$sp)

  # PD of all communities in one call
  m <- matrix(0L, nrow(comms), Ntip(tree), dimnames = list(paste(comms$Method, comms$Locality, sep = "|"),
                                                             tree$tip.label))
  for (i in seq_len(nrow(comms))) if (comms$S[i] > 0) m[i, tip[comms$sp[[i]]]] <- 1L
  nz <- rowSums(m) > 0
  comms$PD <- 0
  if (any(nz)) comms$PD[nz] <- pd(m[nz, , drop = FALSE], tree, include.root = TRUE)$PD
  comms$FRic <- vapply(comms$sp, fric, numeric(1))
  comms <- comms %>% mutate(S_rel = S / n_pool, PD_rel = PD / pd_pool, FRic_rel = FRic,
                            Season = season_of(Locality))

  # exclusive contribution of each method (as in script 05)
  gain <- comms %>% select(Method, Locality, Season, S, PD, FRic) %>%
    pivot_longer(c(S, PD, FRic), names_to = "Index", values_to = "value") %>%
    pivot_wider(names_from = Method, values_from = value) %>%
    filter(!is.na(Traditional), !is.na(eDNA), !is.na(Combined), Combined > 0) %>%
    mutate(gain_eDNA = (Combined - Traditional) / Combined, gain_Trad = (Combined - eDNA) / Combined,
           Index = unname(index_labels[Index]))
  gain_season <- gain %>% group_by(Season, Index) %>%
    summarise(n = n(), Mean_eDNA = mean(gain_eDNA), Mean_Trad = mean(gain_Trad),
              p = if (n() > 1) wil(gain_eDNA, gain_Trad)$p.value else NA_real_, .groups = "drop")

  # mean standardized indices per method and season
  indices_season <- comms %>% group_by(Season, Method) %>%
    summarise(n_FRic = sum(!is.na(FRic_rel)), S_rel = mean(S_rel), PD_rel = mean(PD_rel),
              FRic_rel = mean(FRic_rel, na.rm = TRUE), .groups = "drop")

  # regional (gamma) diversity of each method
  sets <- list(Traditional = unique(pa$sp[pa$Sampling_Method == "Traditional"]),
               eDNA = unique(pa$sp[pa$Sampling_Method == "eDNA"]))
  sets$Combined <- union(sets$Traditional, sets$eDNA)
  gamma <- data.frame(Method = names(sets), S = lengths(sets),
                      PD = vapply(sets, pd_set, numeric(1)), FRic = vapply(sets, fric, numeric(1))) %>%
    mutate(S_rel = S / n_pool, PD_rel = PD / pd_pool, FRic_rel = FRic)

  list(units = comms %>% select(-sp), gain = gain, gain_season = gain_season,
       indices_season = indices_season, gamma = gamma)
}
