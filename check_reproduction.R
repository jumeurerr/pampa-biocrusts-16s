# Reproduction check. Run in the same R session, right after the main analysis script.
# Compares key numbers produced by the script with those reported in the manuscript
# and in the supplementary tables (expected = value reported in the paper).

chk <- function(item, esperado, obtido, dig = 3) {
  data.frame(item = item, expected = esperado, obtained = round(obtido, dig),
             ok = isTRUE(all.equal(esperado, round(obtido, dig))))
}
w_obs <- tab_wilcox[tab_wilcox$Medida == "Observed", ]
tx    <- setNames(taxa_summary$pct_unclassified, taxa_summary$Rank)
n_core <- setNames(count(master, core)$n, count(master, core)$core)

res <- rbind(
  chk("raw read pairs",             1649563, sum(tab_reads$raw_pairs), 0),
  chk("reads after DADA2",          664150,  sum(tab_reads$nonchim), 0),
  chk("rarefaction depth",          13349,   depth, 0),
  chk("ASVs inferred",              3692,    ntaxa(psgg2), 0),
  chk("ASVs after filtering",       3412,    ntaxa(psbase), 0),
  chk("ASVs rarefied",              3229,    ntaxa(ps_rare), 0),
  chk("PERMANOVA R2 (compartment)", 0.218,   permanova["ambiente", "R2"]),
  chk("PERMANOVA pseudo-F",         3.93,    permanova["ambiente", "F"], 2),
  chk("PERMANOVA p",                0.0078125, permanova["ambiente", "Pr(>F)"], 7),
  chk("PERMDISP F",                 0.23,    disp_perm$tab["Groups", "F"], 2),
  chk("PERMDISP p",                 0.582,   disp_perm$tab["Groups", "Pr(>F)"]),
  chk("Wilcoxon richness V",        3,       w_obs$V, 0),
  chk("Wilcoxon richness p",        0.039,   w_obs$p),
  chk("unclassified phylum (%)",    8.3,     tx[["Phylum"]], 1),
  chk("unclassified family (%)",    23.0,    tx[["Family"]], 1),
  chk("unclassified genus (%)",     52.3,    tx[["Genus"]], 1),
  chk("ALDEx2 significant: phylum", 2, summary_aldex$n_sig_eBH[summary_aldex$level == "Phylum"], 0),
  chk("ALDEx2 significant: class",  2, summary_aldex$n_sig_eBH[summary_aldex$level == "Class"], 0),
  chk("ALDEx2 significant: order",  4, summary_aldex$n_sig_eBH[summary_aldex$level == "Order"], 0),
  chk("ALDEx2 significant: family", 4, summary_aldex$n_sig_eBH[summary_aldex$level == "Family"], 0),
  chk("ALDEx2 significant: genus",  4, summary_aldex$n_sig_eBH[summary_aldex$level == "Genus"], 0),
  chk("ALDEx2 significant: ASV",    0, summary_aldex$n_sig_eBH[summary_aldex$level == "ASV"], 0),
  chk("ASVs only in biocrust",      1102, length(setdiff(asv_occ$crosta, asv_occ$solo)), 0),
  chk("ASVs only in soil",          1564, length(setdiff(asv_occ$solo, asv_occ$crosta)), 0),
  chk("ASVs shared",                563,  length(intersect(asv_occ$crosta, asv_occ$solo)), 0),
  chk("core genera, biocrust only", 24, n_core[["Biocrust only"]], 0),
  chk("core genera, shared",        16, n_core[["Shared"]], 0),
  chk("core genera, soil only",     18, n_core[["Soil only"]], 0),
  chk("S8: biocrust core at 0.01% / >50%", 68, sens$biocrust_core[1], 0),
  chk("S8: soil core at 0.01% / >50%",     67, sens$soil_core[1], 0),
  chk("S8: shared at 0.01% / >50%",        34, sens$shared[1], 0)
)
print(res, row.names = FALSE)
cat("\n", sum(res$ok), "of", nrow(res), "values match the manuscript\n")
