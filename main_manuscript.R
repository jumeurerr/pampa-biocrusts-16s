# Meurer et al. - Biocrusts and subcrust soils harbor compositionally distinct
# prokaryotic communities in Brazilian Pampean sandy grasslands
# Analysis script (R 4.3.3). Sections follow the order of the Results.

# 0. Setup ----

library(phyloseq)
library(vegan)
library(microbiome)
library(iNEXT)
library(ape)
library(ALDEx2)
library(Biostrings)
library(ggplot2)
library(patchwork)
library(wesanderson)
library(ggVennDiagram)
library(ggrepel)
library(ggpubr)
library(ggtext)
library(ggnewscale)
library(purrr)
library(gtools)
library(scales)
library(readr)
library(writexl)
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)

# input and output folders (edit before running)
dir_gg2      <- "~/workspace/juliana_biocrostas/ANALISES_BIOCROSTAS_MAIO/gg2"   # ampliseq output (Greengenes2)
dir_cyanoseq <- "~/workspace/juliana_biocrostas/cyanoseq"                       # BLASTn vs CyanoSeq v1.3
dir_out      <- "results"
dir.create(dir_out, showWarnings = FALSE)
out <- function(f) file.path(dir_out, f)

# colours
pal_combinada <- c(
  wes_palette("GrandBudapest1"),
  wes_palette("GrandBudapest2"),
  wes_palette("Darjeeling1"),
  wes_palette("FantasticFox1")
)
pal_env   <- c(crosta = "#6C8645", solo = "#C18748")
cores_amb <- pal_env

# 1. Data import, filtering and rarefaction ----

path_solocrostas <- file.path(dir_gg2, "phyloseq/dada2_phyloseq.rds")
psgg2 <- readRDS(path_solocrostas)
sample_names(psgg2) <- sample_data(psgg2)$amostra_real

ntaxa(psgg2)   # ASVs inferred

filtered <- subset_taxa(psgg2,
                        (Family != "Mitochondria" | is.na(Family)) &
                          (Class  != "Chloroplast"  | is.na(Class)))
psbase <- prune_taxa(taxa_sums(filtered) > 2, filtered)
ntaxa(psbase)  # ASVs after removing organelles and doubletons

set.seed(123)
depth <- min(sample_sums(psbase))
depth
ps_rare <- rarefy_even_depth(psbase, sample.size = depth, rngseed = 123,
                             replace = FALSE, trimOTUs = TRUE)
ntaxa(ps_rare)

# 2. Sequencing output (Table S2) ----

ps_orig <- readRDS(path_solocrostas)
mapa <- tibble(sample_id = sample_names(ps_orig),
               amostra   = sample_data(ps_orig)$amostra_real)

fq <- read_tsv(file.path(dir_gg2, "multiqc/multiqc_data/multiqc_fastqc.txt"))
raw <- fq %>%
  filter(grepl("_1$", Sample)) %>%
  transmute(sample_id = sub("_1$", "", Sample),
            raw_pairs = `Total Sequences`)

dstats <- read_tsv(file.path(dir_gg2, "dada2/DADA2_stats.tsv"),
                   show_col_types = FALSE) %>%
  select(sample_id = sample, after_cutadapt = DADA2_input, filtered, merged, nonchim)

ps_steps <- tibble(
  amostra       = sample_names(psbase),
  no_organelles = sample_sums(filtered)[sample_names(psbase)],
  final_clean   = sample_sums(psbase),
  rarefied      = sample_sums(ps_rare)[sample_names(psbase)]
)

meta_tab <- data.frame(sample_data(psbase)) %>%
  rownames_to_column("amostra") %>%
  mutate(
    ponto = gsub("[CS]$", "", amostra),
    dominancia = dominancia_crosta[match(ponto, ponto[ambiente == "crosta"])],
    Compartment = recode(ambiente, crosta = "Biocrust", solo = "Subcrust soil"),
    `Dominant organism` = recode(dominancia, cianobacteria = "Cyanobacteria",
                                 liquens = "Lichens", musgo = "Moss",
                                 musgo_cianobacteria = "Moss-Cyanobacteria")
  ) %>%
  select(amostra, ponto, Site = sitio_macro, Compartment, `Dominant organism`)

tab_reads <- mapa %>%
  left_join(raw,    by = "sample_id") %>%
  left_join(dstats, by = "sample_id") %>%
  left_join(ps_steps, by = "amostra") %>%
  left_join(meta_tab, by = "amostra") %>%
  mutate(pct_retained = round(100 * final_clean / raw_pairs, 1)) %>%
  arrange(gtools::mixedorder(ponto), Compartment) %>%
  select(Sample = amostra, Site, Compartment, `Dominant organism`,
         raw_pairs, after_cutadapt, filtered, merged, nonchim,
         no_organelles, final_clean, rarefied, pct_retained)

stopifnot(nrow(tab_reads) == 16, !anyNA(tab_reads$raw_pairs), !anyNA(tab_reads$nonchim))
sum(tab_reads$raw_pairs)
mean(tab_reads$raw_pairs); range(tab_reads$raw_pairs)
sum(tab_reads$nonchim)
mean(tab_reads$nonchim); range(tab_reads$nonchim)
round(100 * sum(tab_reads$nonchim) / sum(tab_reads$raw_pairs), 1)
unique(tab_reads$rarefied)
sum(tab_reads$nonchim) == sum(sample_sums(psgg2))

tab_final <- bind_rows(
  tab_reads %>% mutate(across(raw_pairs:pct_retained, as.numeric)),
  tab_reads %>% summarise(Sample = "Total",
                          across(raw_pairs:rarefied, sum),
                          pct_retained = round(100 * sum(final_clean) / sum(raw_pairs), 1))
)

write_csv(tab_final, out("TableS2_reads_per_step.csv"))
writexl::write_xlsx(tab_final, out("TableS2_reads_per_step.xlsx"))

# 3. Sampling sufficiency (Fig. S1) ----

otu_inext <- as.data.frame(otu_table(psgg2))
if (!taxa_are_rows(psgg2)) otu_inext <- t(otu_inext)
inext_list <- as.list(as.data.frame(otu_inext))

set.seed(123)
inext_res <- iNEXT(inext_list, q = c(0, 1, 2), datatype = "abundance")

inext_q0 <- inext_res
inext_q0$iNextEst$size_based     <- dplyr::filter(inext_q0$iNextEst$size_based, Order.q == 0)
inext_q0$iNextEst$coverage_based <- dplyr::filter(inext_q0$iNextEst$coverage_based, Order.q == 0)

ordem_amostras <- mixedsort(unique(inext_q0$DataInfo$Assemblage))
inext_q0$DataInfo$Assemblage <- factor(inext_q0$DataInfo$Assemblage, levels = ordem_amostras)
inext_q0$iNextEst$size_based$Assemblage <- factor(inext_q0$iNextEst$size_based$Assemblage, levels = ordem_amostras)
inext_q0$iNextEst$coverage_based$Assemblage <- factor(inext_q0$iNextEst$coverage_based$Assemblage, levels = ordem_amostras)

fig_s1 <- ggiNEXT(inext_q0, type = 1) +
  labs(x = "N of reads", y = "Estimated richness (Hill number, q = 0)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "right", legend.title = element_blank(),
        panel.grid.minor = element_blank()) +
  guides(shape = "none")
fig_s1
ggsave(out("FigS1_rarefaction_curves.png"), fig_s1, width = 10, height = 6, dpi = 300, bg = "white")

# 4. Cyanobacteriota reannotation with CyanoSeq ----

blast_res <- read_tsv(file.path(dir_cyanoseq, "blast_cyanoseq_results.tsv"),
                       col_names = c("ASV_ID", "sseqid", "pident", "length", "evalue", "bitscore"))

cyanoseq_tax <- read_tsv(file.path(dir_cyanoseq, "CyanoSeqV1.3_taxonomy.tsv"),
                          col_names = c("seq_id", "taxonomy_string"))

cyanoseq_tax <- cyanoseq_tax %>%
  mutate(
    kingdom = str_extract(taxonomy_string, "(?<=k__)[^;]+"),
    phylum  = str_extract(taxonomy_string, "(?<=p__)[^;]+"),
    class   = str_extract(taxonomy_string, "(?<=c__)[^;]+"),
    order   = str_extract(taxonomy_string, "(?<=o__)[^;]+"),
    family  = str_extract(taxonomy_string, "(?<=f__)[^;]+"),
    genus   = str_extract(taxonomy_string, "(?<=g__)[^;]+"),
    species = str_extract(taxonomy_string, "(?<=s__)[^;]+")
  )

# best hit
best_hits <- blast_res %>%
  group_by(ASV_ID) %>%
  slice_max(bitscore, n = 1, with_ties = FALSE) %>%
  slice_max(pident, n = 1, with_ties = FALSE) %>%
  ungroup()

todos_ASVs <- names(readDNAStringSet(file.path(dir_cyanoseq, "ASV_cyano_filtradas.fasta")))
sem_hit_algum <- setdiff(todos_ASVs, unique(blast_res$ASV_ID))
length(sem_hit_algum)   # Cyanobacteriota ASVs without a CyanoSeq hit

classificacao_cyanoseq <- best_hits %>%
  left_join(cyanoseq_tax, by = c("sseqid" = "seq_id")) %>%
  mutate(
    confidence_level = case_when(
      pident >= 98.7 ~ "espécie",
      pident >= 94.5 ~ "gênero",
      pident >= 86.5 ~ "família",
      TRUE           ~ "ordem/incerto"
    )
  )

tabela_cyanoseq_final <- classificacao_cyanoseq %>%
  select(ASV_ID, sseqid, pident, order, family, genus, confidence_level)

write_csv(tabela_cyanoseq_final, out("taxonomic_assignments_cyanoseq.csv"))

# merging with original taxonomy
otu_tab <- as.data.frame(otu_table(psbase))
tax_tab_original <- as.data.frame(tax_table(psbase))
otu_tab$ASV_ID <- rownames(otu_tab)
tax_tab_original$ASV_ID <- rownames(tax_tab_original)

tabela_completa <- tabela_cyanoseq_final %>%
  left_join(tax_tab_original, by = "ASV_ID") %>%
  left_join(otu_tab, by = "ASV_ID") %>%
  mutate(
    abundancia_total = rowSums(select(., starts_with("CE"), starts_with("PO")), na.rm = TRUE),
    is_chloroplast = order == "Chloroplast"
  )

n_total_candidatos_cyano <- length(todos_ASVs)
n_classificados_cyanoseq <- n_distinct(tabela_cyanoseq_final$ASV_ID)
n_sem_hit <- length(sem_hit_algum)   # Cyanobacteriota ASVs without a CyanoSeq hit
stopifnot(n_total_candidatos_cyano == n_classificados_cyanoseq + n_sem_hit)

# building our phyloseq object
tax_psbase <- as.data.frame(tax_table(psbase))
tax_psbase$ASV_ID <- rownames(tax_psbase)

cyanoseq_lookup <- tabela_completa %>%
  filter(!is_chloroplast) %>%
  select(ASV_ID, family_cyanoseq = family, genus_cyanoseq = genus)

tax_mestre <- tax_psbase %>%
  left_join(cyanoseq_lookup, by = "ASV_ID") %>%
  mutate(
    Family = ifelse(!is.na(family_cyanoseq), family_cyanoseq, Family),
    Genus  = ifelse(!is.na(genus_cyanoseq), genus_cyanoseq, Genus)
  ) %>%
  select(-family_cyanoseq, -genus_cyanoseq) %>%
  column_to_rownames("ASV_ID")

tax_mestre <- tax_mestre %>%
  mutate(
    Family = na_if(Family, ""),
    Genus  = na_if(Genus, "")
  )

psbase_mestre <- psbase
tax_table(psbase_mestre) <- as.matrix(tax_mestre[, c("Kingdom", "Phylum", "Class",
                                                       "Order", "Family", "Genus", "Species")])

length(todos_ASVs)               # Cyanobacteriota ASVs (Greengenes2) submitted to BLASTn
n_classificados_cyanoseq         # with a CyanoSeq hit
table(classificacao_cyanoseq$confidence_level)

# 5. Beta diversity: PERMANOVA, PERMDISP and PCoA (Fig. 3, Table S3) ----

meta_rare <- data.frame(sample_data(ps_rare))

# pair ID: CE1C/CE1S -> CE1 ; PO3AC/PO3AS -> PO3A
meta_rare$ponto <- gsub("[CS]$", "", rownames(meta_rare))

# dominant organism of each biocrust, inherited by its paired subcrust soil
dom_ponto <- meta_rare$dominancia_crosta[meta_rare$ambiente == "crosta"]
names(dom_ponto) <- meta_rare$ponto[meta_rare$ambiente == "crosta"]
meta_rare$dominancia <- factor(dom_ponto[meta_rare$ponto])

# checks: 8 pairs, 2 samples each, 1 biocrust + 1 soil per pair
stopifnot(all(table(meta_rare$ponto) == 2),
          all(table(meta_rare$ponto, meta_rare$ambiente) == 1))
table(meta_rare$dominancia, meta_rare$ambiente)

bc_all <- phyloseq::distance(ps_rare, method = "bray")

# 2^8 = 256 possible permutations; allPerms() omits the observed one (255 rows)
ctrl      <- how(blocks = factor(meta_rare$ponto))
perms_all <- allPerms(nrow(meta_rare), control = ctrl)
stopifnot(nrow(perms_all) + 1 == 256)

permanova <- adonis2(bc_all ~ sitio_macro + ambiente, data = meta_rare,
                     permutations = perms_all, by = "margin")
print(permanova)

disp_amb <- betadisper(bc_all, meta_rare$ambiente)
disp_perm <- permutest(disp_amb, permutations = perms_all)
print(disp_perm)

tab_permanova <- as.data.frame(permanova) %>%
  tibble::rownames_to_column("Term") %>%
  dplyr::rename(`Sum of squares` = "SumOfSqs",
                `pseudo-F`       = "F",
                `p (exact, 256 perms)` = "Pr(>F)") %>%
  dplyr::mutate(Term = dplyr::recode(Term,
                                     sitio_macro = "Sampling area",
                                     ambiente    = "Compartment"))

tab_permdisp <- as.data.frame(disp_perm$tab) %>%
  tibble::rownames_to_column("Term") %>%
  dplyr::mutate(Term = dplyr::recode(Term, Groups = "Compartment"))

disp_means <- tibble(
  Compartment = c("Biocrust", "Subcrust soil"),
  `Mean distance to centroid` = as.numeric(tapply(disp_amb$distances,
                                                  meta_rare$ambiente, mean))[c("crosta", "solo")]
)

writexl::write_xlsx(list(PERMANOVA = tab_permanova,
                PERMDISP = tab_permdisp,
                PERMDISP_means = disp_means),
           out("TableS3_permanova_permdisp.xlsx"))

pcoa_all <- pcoa(bc_all)
var_exp  <- round(pcoa_all$values$Relative_eig[1:2] * 100, 1)

df_all <- data.frame(
  pco1        = pcoa_all$vectors[, 1],
  pco2        = pcoa_all$vectors[, 2],
  amostra     = rownames(pcoa_all$vectors)
)
df_all <- cbind(df_all, meta_rare[df_all$amostra, c("ambiente", "dominancia", "ponto")])

r2_amb <- permanova["ambiente", "R2"]
p_amb  <- permanova["ambiente", "Pr(>F)"]

shape_dom <- c("cianobacteria"       = 16,
               "liquens"             = 17,
               "musgo"               = 15,
               "musgo_cianobacteria" = 18)

lab_dom <- c("cianobacteria"       = "Cyanobacteria",
             "liquens"             = "Lichens",
             "musgo"               = "Moss",
             "musgo_cianobacteria" = "Moss-Cyanobacteria")

stat_text <- paste0("PERMANOVA: R² = ", round(r2_amb, 3),
                    ", p = ", sprintf("%.3f", p_amb))

fig3 <- ggplot(
  df_all,
  aes(x = pco1, y = pco2, color = ambiente, shape = dominancia)
) +

  # Connect paired samples
  geom_line(
    aes(group = ponto),
    color = "grey80",
    linetype = "dashed",
    linewidth = 0.4
  ) +

  # Samples
  geom_point(
    size = 3.5,
    alpha = 0.9
  ) +

  # Sample labels
  ggrepel::geom_text_repel(
    aes(label = amostra),
    size = 3,
    show.legend = FALSE
  ) +

  scale_color_manual(
    values = pal_env,
    labels = c(
      "crosta" = "Biocrust",
      "solo" = "Subcrust soil"
    )
  ) +

  scale_shape_manual(
    values = shape_dom,
    labels = lab_dom
  ) +
  stat_ellipse(
    aes(group = ambiente),
    type = "t",
    level = 0.95,
    linetype = 1,
    linewidth = 0.5
  ) +

  labs(
    x = paste0("PCoA1 (", var_exp[1], "%)"),
    y = paste0("PCoA2 (", var_exp[2], "%)"),
    color = "Compartment",
    shape = "Dominant organism"
  ) +

  theme_bw() +

  theme(
    legend.position = "right"
  ) +

  coord_fixed()

fig3

ggsave(
  out("Fig3_PCoA.png"),
  plot = fig3,
  width = 8,
  height = 6.5,
  units = "in",
  dpi = 300,
  bg = "white"
)

# 6. Alpha diversity (Fig. 4, Table S4) ----

richness <- estimate_richness(ps_rare, measures = c("Observed", "Shannon"))
bp <- dominance(ps_rare, index = "dbp")

richness$berger_parker <- bp$dbp[
  match(rownames(richness), rownames(bp))
]

richness$ambiente <- sample_data(ps_rare)$ambiente[
  match(rownames(richness), sample_names(ps_rare))
]

niveis <- c("Observed", "Shannon", "berger_parker")

df_div <- richness %>%
  tibble::rownames_to_column("Sample") %>%
  tidyr::pivot_longer(
    cols = c(Observed, Shannon, berger_parker),
    names_to = "Medida",
    values_to = "Valor"
  ) %>%
  dplyr::mutate(
    Sitio = stringr::str_remove(Sample, "[CS]$"),
    Medida = factor(Medida, levels = niveis),
    ambiente = factor(ambiente, levels = c("crosta", "solo"))
  )

# Checks: 8 pairs, 1 biocrust + 1 soil each
stopifnot(
  dplyr::n_distinct(df_div$Sitio) == 8,
  all(table(df_div$Sitio, df_div$ambiente, df_div$Medida) == 1)
)

nomes_medida <- c(
  Observed = "Observed ASVs",
  Shannon = "Shannon H′",
  berger_parker = "Berger–Parker index"
)

df_pair <- df_div %>%
  dplyr::select(Sitio, ambiente, Medida, Valor) %>%
  tidyr::pivot_wider(
    names_from = ambiente,
    values_from = Valor
  ) %>%
  dplyr::arrange(Medida, Sitio)

tab_wilcox <- df_pair %>%
  dplyr::group_by(Medida) %>%
  dplyr::group_modify(~ {
    w <- suppressWarnings(
      wilcox.test(.x$crosta, .x$solo, paired = TRUE)
    )

    tibble::tibble(
      `N pairs` = nrow(.x),
      `Median biocrust` = median(.x$crosta),
      `Median soil` = median(.x$solo),
      `Pairs higher in soil` = sum(.x$solo > .x$crosta),
      V = unname(w$statistic),
      p = w$p.value
    )
  }) %>%
  dplyr::ungroup()

fmt <- function(df) {
  df %>%
    dplyr::mutate(
      Index = nomes_medida[as.character(Medida)],
      p = signif(p, 3)
    ) %>%
    dplyr::select(Index, dplyr::everything(), -Medida)
}

writexl::write_xlsx(
  list(Wilcoxon = fmt(tab_wilcox)),
  out("TableS4_alpha_tests.xlsx")
)

df_pair %>%
  dplyr::filter(Medida == "Observed") %>%
  dplyr::mutate(
    Difference = solo - crosta
  ) %>%
  dplyr::summarise(
    Median_paired_difference = median(Difference),
    Q1 = quantile(Difference, 0.25),
    Q3 = quantile(Difference, 0.75)
  )

df_div_paired <- df_div %>%
  dplyr::arrange(Medida, Sitio, ambiente)

plot_alpha <- function(medida, titulo, eixo_y) {

  dados <- df_div_paired %>%
    dplyr::filter(Medida == medida)

  ymax <- max(dados$Valor, na.rm = TRUE)
  ymin <- min(dados$Valor, na.rm = TRUE)
  yrange <- ymax - ymin

  ggplot(dados, aes(x = ambiente, y = Valor)) +

    geom_line(
      aes(group = Sitio),
      color = "gray75",
      linetype = "dashed",
      linewidth = 0.5,
      alpha = 0.8
    ) +

    geom_point(
      aes(color = ambiente),
      size = 2.5,
      alpha = 0.9
    ) +

    geom_text_repel(
      aes(label = Sample),
      size = 2.8,
      max.overlaps = Inf,
      box.padding = 0.3,
      point.padding = 0.2,
      segment.color = "gray",
      segment.size = 0.2,
      ylim = c(ymin - 0.05 * yrange, ymax + 0.10 * yrange)
    ) +

    stat_compare_means(
      method = "wilcox.test",
      paired = TRUE,
      comparisons = list(c("crosta", "solo")),
      label = "p.signif",
      label.y = ymax + 0.25 * yrange,
      tip.length = 0.02
    ) +

    scale_color_manual(values = pal_env) +

    scale_x_discrete(
      labels = c(
        "crosta" = "Biocrust",
        "solo" = "Subcrust soil"
      )
    ) +

    scale_y_continuous(
      limits = c(ymin - 0.08 * yrange, ymax + 0.45 * yrange),
      expand = expansion(mult = 0)
    ) +

    labs(
      title = titulo,
      x = "Compartment",
      y = eixo_y
    ) +

    theme_bw(base_size = 12) +

    theme(
      legend.position = "none",
      plot.title = element_text(
        face = "bold",
        size = 12,
        hjust = 0.5
      ),
      axis.title.y = element_text(size = 10),
      axis.title.x = element_text(size = 10),
      axis.text.x = element_text(
        face = "bold",
        size = 10
      )
    )
}
pA <- plot_alpha(
  "Observed",
  "a. Observed richness",
  "Observed ASVs"
)

pB <- plot_alpha(
  "Shannon",
  "b. Shannon diversity index",
  "Shannon H′"
)

pC <- plot_alpha(
  "berger_parker",
  "c. Berger-Parker index",
  "Berger–Parker index"
)

fig4 <- pA + pB + pC +
  patchwork::plot_layout(nrow = 1)

fig4

ggsave(
  out("Fig4_alpha_diversity.png"),
  plot = fig4,
  width = 10,
  height = 7,
  units = "in",
  dpi = 300,
  bg = "white"
)

# 7. Taxonomic resolution (Table S5) ----

tax_df <- as.data.frame(tax_table(psbase_mestre))

count_unique_taxa <- function(col) {
  vals <- tax_df[[col]]
  vals <- vals[!is.na(vals) & vals != "" & vals != "Unclassified"]
  length(unique(vals))
}

taxa_summary <- data.frame(
  Rank = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
  N_taxa = sapply(c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), count_unique_taxa)
)

count_unclassified <- function(col) {
  vals <- tax_df[[col]]
  sum(is.na(vals) | vals == "" | vals == "Unclassified")
}

taxa_summary$N_unclassified_ASVs <- sapply(c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), count_unclassified)
taxa_summary$pct_unclassified <- round(taxa_summary$N_unclassified_ASVs / ntaxa(psbase_mestre) * 100, 1)

taxa_summary

table(tax_table(psbase_mestre)[, "Kingdom"])
prop.table(table(tax_table(psbase_mestre)[, "Kingdom"])) * 100
ntaxa(psbase_mestre)

writexl::write_xlsx(taxa_summary, out("TableS5_taxonomic_resolution.xlsx"))

# 8. Taxonomic composition (Fig. 5) ----

pstsc <- transform_sample_counts(
  psbase_mestre,
  function(x) x / sum(x)
)

labels_ambiente <- c(
  crosta = "Biocrust",
  solo = "Soil"
)

limpar_tax <- function(ps) {
  tt <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)

  tt[] <- lapply(tt, function(x) {
    x <- as.character(x)
    x[
      is.na(x) |
        trimws(x) == "" |
        x == "NA" |
        grepl("^[a-z]__$", x)
    ] <- "Unclassified"
    x
  })

  tax_table(ps) <- tax_table(as.matrix(tt))
  ps
}

pstsc_plot <- limpar_tax(pstsc)

get_top_taxa_sample <- function(ps, nivel, top_n) {

  ps %>%
    tax_glom(taxrank = nivel, NArm = FALSE) %>%
    psmelt() %>%
    dplyr::group_by(Sample, .data[[nivel]]) %>%
    dplyr::summarise(
      Abundance = sum(Abundance),
      .groups = "drop"
    ) %>%
    dplyr::group_by(.data[[nivel]]) %>%
    dplyr::summarise(
      media = mean(Abundance),
      .groups = "drop"
    ) %>%
    dplyr::filter(.data[[nivel]] != "Unclassified") %>%
    dplyr::slice_max(media, n = top_n, with_ties = FALSE) %>%
    dplyr::pull(.data[[nivel]])
}

get_top_taxa_environment <- function(ps, nivel, top_n) {

  ps %>%
    tax_glom(taxrank = nivel, NArm = FALSE) %>%
    psmelt() %>%
    dplyr::group_by(Sample, ambiente, .data[[nivel]]) %>%
    dplyr::summarise(
      Abundance = sum(Abundance),
      .groups = "drop"
    ) %>%
    dplyr::group_by(ambiente, .data[[nivel]]) %>%
    dplyr::summarise(
      Abundance = mean(Abundance),
      .groups = "drop"
    ) %>%
    dplyr::group_by(.data[[nivel]]) %>%
    dplyr::summarise(
      media = mean(Abundance),
      .groups = "drop"
    ) %>%
    dplyr::filter(.data[[nivel]] != "Unclassified") %>%
    dplyr::slice_max(media, n = top_n, with_ties = FALSE) %>%
    dplyr::pull(.data[[nivel]])
}

pal_phylum <- c(
  "#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00",
  "#56B4E9", "#F0E442", "#6A3D9A", "#1B9E77", "#E7298A",
  "#8C564B", "#7F7F00", "#17BECF", "#BC5090", "#4D4D4D"
)

pal_order <- c(
  "#1F4E79", "#8C2D04", "#22543D", "#5B2A86", "#7A1F3D",
  "#006D77", "#8A5A00", "#374151", "#A23B72", "#3B5B92",
  "#6B4C3B", "#2F6B4F", "#7C3E66", "#5C677D", "#9C6644"
)

pal_family <- c(
  "#A6CEE3", "#FDBF6F", "#B2DF8A", "#CAB2D6", "#FB9A99",
  "#80B1D3", "#FDDDA0", "#B3DE69", "#FCCDE5", "#BC80BD",
  "#CCEBC5", "#FFED6F", "#8DD3C7", "#E5B7A8", "#D8C4A8"
)

taxa_phylum <- unique(c(
  get_top_taxa_sample(pstsc_plot, "Phylum", 12),
  get_top_taxa_environment(pstsc_plot, "Phylum", 12)
))

taxa_order <- unique(c(
  get_top_taxa_sample(pstsc_plot, "Order", 12),
  get_top_taxa_environment(pstsc_plot, "Order", 15)
))

taxa_family <- unique(c(
  get_top_taxa_sample(pstsc_plot, "Family", 12),
  get_top_taxa_environment(pstsc_plot, "Family", 15)
))

cores_por_nivel <- list(

  Phylum = c(
    setNames(
      pal_phylum[seq_along(sort(taxa_phylum))],
      sort(taxa_phylum)
    ),
    Other = "grey85",
    Unclassified = "grey35"
  ),

  Order = c(
    setNames(
      pal_order[seq_along(sort(taxa_order))],
      sort(taxa_order)
    ),
    Other = "grey85",
    Unclassified = "grey35"
  ),

  Family = c(
    setNames(
      pal_family[seq_along(sort(taxa_family))],
      sort(taxa_family)
    ),
    Other = "grey85",
    Unclassified = "grey35"
  )
)

plot_composition <- function(ps, nivel, top_n = 12, painel_letra = "") {

  df <- ps %>%
    tax_glom(taxrank = nivel, NArm = FALSE) %>%
    psmelt()

  df_somado <- df %>%
    dplyr::group_by(Sample, .data[[nivel]]) %>%
    dplyr::summarise(
      Abundance = sum(Abundance),
      .groups = "drop"
    )

  top_taxa <- get_top_taxa_sample(ps, nivel, top_n)

  df_somado <- df_somado %>%
    dplyr::left_join(
      sample_data(ps) %>%
        data.frame() %>%
        tibble::rownames_to_column("Sample"),
      by = "Sample"
    ) %>%
    dplyr::mutate(
      Taxon = dplyr::case_when(
        .data[[nivel]] == "Unclassified" ~ "Unclassified",
        .data[[nivel]] %in% top_taxa ~ .data[[nivel]],
        TRUE ~ "Other"
      ),
      ambiente_label = dplyr::recode(
        ambiente,
        !!!labels_ambiente
      )
    )

  ggplot(df_somado, aes(x = Sample, y = Abundance, fill = Taxon)) +
    geom_bar(stat = "identity") +
    facet_wrap(~ ambiente_label, scales = "free_x") +
    scale_fill_manual(
      values = cores_por_nivel[[nivel]],
      drop = FALSE
    ) +
    guides(fill = guide_legend(ncol = 1, title = nivel)) +
    theme_bw(base_size = 14) +
    theme(
      axis.text.x = element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        size = 10
      ),
      strip.background = element_rect(fill = "grey90"),
      legend.key.size = unit(0.45, "cm"),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 11, face = "bold"),
      plot.tag = element_text(face = "bold", size = 18)
    ) +
    labs(
      y = "Relative abundance",
      x = "",
      tag = painel_letra
    )
}

p_phylum <- plot_composition(
  pstsc_plot, "Phylum", painel_letra = "a"
)

p_order <- plot_composition(
  pstsc_plot, "Order", painel_letra = "b"
)

p_family <- plot_composition(
  pstsc_plot, "Family", painel_letra = "c"
)

plot_media_ambiente <- function(ps, nivel, top_n = 12, painel_letra = "") {

  g <- ps %>%
    tax_glom(taxrank = nivel, NArm = FALSE) %>%
    psmelt() %>%
    dplyr::group_by(Sample, ambiente, .data[[nivel]]) %>%
    dplyr::summarise(
      Abundance = sum(Abundance),
      .groups = "drop"
    ) %>%
    dplyr::group_by(ambiente, .data[[nivel]]) %>%
    dplyr::summarise(
      Abundance = mean(Abundance),
      .groups = "drop"
    )

  stopifnot(
    all(abs(tapply(g$Abundance, g$ambiente, sum) - 1) < 1e-6)
  )

  top_taxa <- get_top_taxa_environment(ps, nivel, top_n)

  g <- g %>%
    dplyr::mutate(
      Taxon = dplyr::case_when(
        .data[[nivel]] == "Unclassified" ~ "Unclassified",
        .data[[nivel]] %in% top_taxa ~ .data[[nivel]],
        TRUE ~ "Other"
      ),
      ambiente_label = dplyr::recode(
        ambiente,
        !!!labels_ambiente
      )
    ) %>%
    dplyr::group_by(ambiente_label, Taxon) %>%
    dplyr::summarise(
      Abundance = sum(Abundance),
      .groups = "drop"
    )

  especiais <- intersect(
    c("Other", "Unclassified"),
    unique(g$Taxon)
  )

  nomeados <- sort(
    setdiff(unique(g$Taxon), especiais)
  )

  g$Taxon <- factor(
    g$Taxon,
    levels = c(nomeados, especiais)
  )

  p <- ggplot(
    g,
    aes(x = ambiente_label, y = Abundance, fill = Taxon)
  ) +
    geom_col(width = 0.55) +
    scale_y_continuous(
      labels = scales::percent,
      expand = expansion(mult = c(0, 0.02))
    ) +
    scale_fill_manual(
      values = cores_por_nivel[[nivel]],
      drop = FALSE
    ) +
    guides(
      fill = guide_legend(ncol = 1, title = nivel)
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.tag = element_text(face = "bold", size = 18),
      legend.key.size = unit(0.45, "cm"),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 11, face = "bold")
    ) +
    labs(
      x = "Compartment",
      y = "Relative abundance",
      tag = painel_letra
    )

  return(p)
}

p_phylum_agg <- plot_media_ambiente(
  pstsc_plot, "Phylum", top_n = 12, painel_letra = "d"
)

p_order_agg <- plot_media_ambiente(
  pstsc_plot, "Order", top_n = 15, painel_letra = "e"
)

p_family_agg <- plot_media_ambiente(
  pstsc_plot, "Family", top_n = 15, painel_letra = "f"
)

linha <- function(esq, dir) {
  esq <- esq + theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6)
  )
  wrap_plots(esq, dir, widths = c(2.4, 1))   # antes: c(1.3, 1)
}

fig5 <- (linha(p_phylum, p_phylum_agg) /
           linha(p_order,  p_order_agg)  /
           linha(p_family, p_family_agg)) &
  theme(
    text               = element_text(size = 8),
    axis.text          = element_text(size = 7),
    axis.title.x       = element_blank(),
    legend.text        = element_text(size = 6.5),
    legend.title       = element_text(size = 8, face = "bold"),
    legend.key.size    = unit(0.22, "cm"),
    legend.spacing.y   = unit(0, "cm"),
    plot.tag           = element_text(size = 11, face = "bold")
  )

ggsave(out("Fig5_taxonomic_composition.png"), fig5, width = 174, height = 150, units = "mm", dpi = 600)

tab_composicao <- function(ps, nivel) {
  ps %>%
    phyloseq::tax_glom(taxrank = nivel, NArm = FALSE) %>%
    phyloseq::psmelt() %>%
    dplyr::group_by(Sample, ambiente, Taxon = .data[[nivel]]) %>%
    dplyr::summarise(Abundance = sum(Abundance), .groups = "drop") %>%
    dplyr::group_by(ambiente, Taxon) %>%
    dplyr::summarise(mean = mean(Abundance) * 100,
                     sd   = sd(Abundance) * 100, .groups = "drop") %>%
    tidyr::pivot_wider(names_from = ambiente, values_from = c(mean, sd),
                       values_fill = 0) %>%
    dplyr::transmute(
      Taxon,
      `Biocrust mean (%)` = round(mean_crosta, 2),
      `Biocrust SD (%)`   = round(sd_crosta, 2),
      `Soil mean (%)`     = round(mean_solo, 2),
      `Soil SD (%)`       = round(sd_solo, 2),
      `Biocrust (mean ± SD, %)` = sprintf("%.2f ± %.2f", mean_crosta, sd_crosta),
      `Soil (mean ± SD, %)`     = sprintf("%.2f ± %.2f", mean_solo, sd_solo)
    ) %>%
    dplyr::arrange(dplyr::desc(`Biocrust mean (%)`))
}

lista_comp <- list(
  Phylum = tab_composicao(pstsc_plot, "Phylum"),
  Order  = tab_composicao(pstsc_plot, "Order"),
  Family = tab_composicao(pstsc_plot, "Family"),
  Genus = tab_composicao(pstsc_plot, "Genus")

)

# check: each compartment must sum to 100% at every rank
sapply(lista_comp, function(d) c(Biocrust = sum(d$`Biocrust mean (%)`),
                                 Soil     = sum(d$`Soil mean (%)`)))

# phyla quoted in the text
lista_comp$Phylum %>% dplyr::filter(Taxon %in% c("Pseudomonadota", "Acidobacteriota",
                                                 "Actinomycetota", "Cyanobacteriota", "Chloroflexota"))

writexl::write_xlsx(lista_comp, out("SupplementaryData1_taxonomic_composition.xlsx"))

# 9. Cyanobacterial composition (Fig. 6) ----

obs_fam   <- "Obscuribacterales (family unassigned)"
obs_genus <- "Ca. Obscuribacter (non-phototrophic)"
cyano_sample_order <- mixedsort(sample_names(psbase))

cyano_all <- tabela_completa %>%
  filter(!is_chloroplast) %>%
  select(ASV_ID, family, genus, starts_with("CE"), starts_with("PO")) %>%
  pivot_longer(cols = c(starts_with("CE"), starts_with("PO")),
               names_to = "sample_id", values_to = "n_reads") %>%
  mutate(
    ambiente_tipo = ifelse(str_detect(sample_id, "C$"), "Biocrust", "Soil"),
    sample_id = factor(sample_id, levels = cyano_sample_order),
    family = case_when(is.na(family) | family == ""        ~ "Unclassified",
                       str_detect(family, "Obscuribacter") ~ obs_fam,
                       TRUE ~ family),
    genus  = case_when(is.na(genus) | genus == ""          ~ "Unclassified",
                       str_detect(genus, "Obscuribacter")  ~ obs_genus,
                       TRUE ~ genus)
  )

# reads per sample (including zeros) and Obscuribacter reads
cyano_totais <- cyano_all %>%
  group_by(sample_id, ambiente_tipo) %>%
  summarise(total_reads = sum(n_reads),
            obscuribacter_reads = sum(n_reads[genus == obs_genus]),
            .groups = "drop") %>%
  mutate(label = scales::comma(total_reads))
print(cyano_totais, n = Inf)

cyano_long_counts <- cyano_all %>% filter(n_reads > 0)

rel_por_amostra <- function(tax_col) {
  cyano_long_counts %>%
    group_by(sample_id, ambiente_tipo, taxon = .data[[tax_col]]) %>%
    summarise(n_reads = sum(n_reads), .groups = "drop") %>%
    group_by(sample_id) %>%
    mutate(rel = n_reads / sum(n_reads)) %>%
    ungroup() %>%
    bind_rows(cyano_totais %>%
                filter(total_reads == 0) %>%
                transmute(sample_id, ambiente_tipo,
                          taxon = NA_character_, n_reads = 0L, rel = 0))
}
rel_family <- rel_por_amostra("family")
rel_genus  <- rel_por_amostra("genus")

make_pal <- function(taxa, obs_label) {
  taxa <- sort(unique(na.omit(taxa)))
  pal  <- setNames(colorRampPalette(pal_combinada)(length(taxa)), taxa)
  if (obs_label %in% names(pal)) pal[obs_label] <- "grey40"
  pal
}
pal_cyano_family <- make_pal(rel_family$taxon, obs_fam)
pal_cyano_genus  <- make_pal(rel_genus$taxon,  obs_genus)

cyano_totais <- cyano_totais %>%
  mutate(
    label_md = paste0(
      label,
      "<span style='color:#D62728'>*</span>"
    )
  )

plot_cyano <- function(rel_df, pal, legend_title, tag) {

  ggplot(rel_df, aes(x = sample_id, y = rel, fill = taxon)) +

    geom_col(width = 0.85) +

    geom_richtext(
      data = cyano_totais,
      aes(x = sample_id, y = 1.02, label = label_md),
      inherit.aes = FALSE,
      angle = 55,
      hjust = 0,
      vjust = 0.5,
      size = 1.5,
      fill = NA,
      label.color = NA,
      label.padding = unit(0, "pt"),
      label.r = unit(0, "pt")
    ) +

    facet_grid(
      ~ ambiente_tipo,
      scales = "free_x",
      space = "free_x"
    ) +

    scale_fill_manual(
      values = pal,
      name = legend_title,
      na.translate = FALSE
    ) +

    scale_y_continuous(
      breaks = seq(0, 1, 0.25),
      expand = c(0, 0)
    ) +

    coord_cartesian(
      ylim = c(0, 1.32),
      clip = "off"
    ) +

    labs(
      x = NULL,
      y = "Relative abundance",
      tag = tag
    ) +

    theme_bw(base_size = 9) +

    theme(
      axis.text.x = element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        size = 7
      ),

      axis.text.y = element_text(size = 7),
      axis.title.y = element_text(size = 9),

      panel.border = element_blank(),

      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),

      strip.background = element_rect(
        fill = "grey90",
        color = "grey75",
        linewidth = 0.25
      ),

      strip.text = element_text(
        size = 8,
        face = "plain",
        margin = margin(3, 3, 3, 3)
      ),

      panel.spacing.x = unit(0.15, "cm"),

      plot.tag = element_text(
        face = "bold",
        size = 11
      ),

      plot.margin = margin(5, 5, 5, 5)
    )
}

resumo_ambiente <- function(tax_col) {

  cyano_long_counts %>%

    group_by(
      sample_id,
      ambiente_tipo,
      taxon = .data[[tax_col]]
    ) %>%

    summarise(
      n_reads = sum(n_reads),
      .groups = "drop"
    ) %>%

    complete(
      nesting(sample_id, ambiente_tipo),
      taxon,
      fill = list(n_reads = 0)
    ) %>%

    group_by(sample_id) %>%

    mutate(
      rel = n_reads / sum(n_reads)
    ) %>%

    ungroup() %>%

    group_by(ambiente_tipo, taxon) %>%

    summarise(
      media_rel_pct = mean(rel) * 100,
      reads_total = sum(n_reads),
      .groups = "drop"
    ) %>%

    arrange(ambiente_tipo, desc(media_rel_pct))
}

media_family <- resumo_ambiente("family")
media_genus  <- resumo_ambiente("genus")

env_totais <- cyano_totais %>%

  group_by(ambiente_tipo) %>%

  summarise(
    n_amostras = sum(total_reads > 0),
    total_reads = sum(total_reads),
    .groups = "drop"
  ) %>%

  mutate(
    label_md = paste0(
      scales::comma(total_reads),
      "<span style='color:#D62728'>*</span>"
    )
  )

x_labels <- setNames(
  paste0(
    env_totais$ambiente_tipo,
    "\n(n = ",
    env_totais$n_amostras,
    ")"
  ),
  env_totais$ambiente_tipo
)

plot_agg <- function(df, pal, legend_title, tag) {

  ggplot(
    df,
    aes(x = ambiente_tipo, y = media_rel_pct, fill = taxon)
  ) +

    geom_col(width = 0.45) +

    geom_richtext(
      data = env_totais,
      aes(
        x = ambiente_tipo,
        y = 102,
        label = label_md
      ),
      inherit.aes = FALSE,
      size = 2,
      vjust = 0,
      fill = NA,
      label.color = NA,
      label.padding = unit(0, "pt"),
      label.r = unit(0, "pt")
    ) +

    scale_fill_manual(
      values = pal,
      name = legend_title
    ) +

    scale_x_discrete(
      labels = x_labels,
      expand = expansion(add = 0.65)
    ) +

    scale_y_continuous(
      breaks = seq(0, 100, 25),
      expand = c(0, 0)
    ) +

    coord_cartesian(
      ylim = c(0, 109),
      clip = "off"
    ) +

    labs(
      x = NULL,
      y = "Relative abundance",
      tag = tag
    ) +

    theme_bw(base_size = 9) +

    theme(
      axis.text.x = element_text(
        size = 7,
        lineheight = 0.9,
        hjust = 0.5,
        margin = margin(t = 4)
      ),

      axis.text.y = element_text(size = 7),

      axis.title.y = element_text(size = 9),

      panel.border = element_blank(),

      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),

      plot.tag = element_text(
        face = "bold",
        size = 11
      ),

      plot.margin = margin(5, 5, 5, 5)
    )
}

linha_cyano <- function(esq, dir) {

  esq <- esq +
    theme(
      legend.position = "none"
    )

  dir <- dir +
    theme(
      legend.position = "right"
    )

  wrap_plots(
    esq,
    dir,
    widths = c(2.4, 1)
  )
}

fig_cyano <-

  (
    linha_cyano(
      plot_cyano(
        rel_family,
        pal_cyano_family,
        "Family",
        "a"
      ),

      plot_agg(
        media_family,
        make_pal(media_family$taxon, obs_fam),
        "Family",
        "c"
      )
    )

    /

      linha_cyano(
        plot_cyano(
          rel_genus,
          pal_cyano_genus,
          "Genus",
          "b"
        ),

        plot_agg(
          media_genus,
          make_pal(media_genus$taxon, obs_genus),
          "Genus",
          "d"
        )
      )
  ) &

  theme(
    text = element_text(size = 8),

    legend.text = element_text(size = 6.5),

    legend.title = element_text(
      size = 8,
      face = "bold"
    ),

    legend.key.size = unit(0.22, "cm"),

    legend.spacing.y = unit(0, "cm")
  )

fig_cyano <- fig_cyano +

  plot_annotation(
    caption = paste0(
      "<span style='color:#D62728'>*</span> ",
      "Total cyanobacterial reads per sample (a, b) ",
      "and per environment (c, d)."
    ),

    theme = theme(
      plot.caption = element_markdown(
        hjust = 0,
        size = 8
      )
    )
  )

ggsave(
  out("Fig6_cyanobacteria_composition.png"),
  fig_cyano,
  width = 174,
  height = 110,
  units = "mm",
  dpi = 600,
  bg = "white"
)

fig_cyano

cyano_totais                                  # reads per sample
env_totais                                    # reads per compartment
filter(media_family, ambiente_tipo == "Biocrust")
filter(media_genus,  ambiente_tipo == "Soil")

# 10. Differential abundance with ALDEx2 (Fig. 7, Table S6) ----

run_aldex_level <- function(ps, level, seed = 123, mc.samples = 500) {

  ps_level <- if (level != "ASV") tax_glom(ps, taxrank = level, NArm = FALSE) else ps

  otu_mat <- as(otu_table(ps_level), "matrix")
  if (!taxa_are_rows(ps_level)) otu_mat <- t(otu_mat)

  # metadata in the same order as the matrix columns
  meta <- as.data.frame(sample_data(ps_level))
  meta <- meta[colnames(otu_mat), , drop = FALSE]

  # explicit group levels: effect > 0 = soil, effect < 0 = biocrust
  meta$grupo <- factor(meta$ambiente, levels = c("crosta", "solo"))

  # pair id: drop the final C/S letter (CE1C, CE1S -> CE1; PO3AC, PO3AS -> PO3A)
  meta$par <- sub("[CS]$", "", rownames(meta))

  # order by group and then by pair (ALDEx2 pairs by position: i-th biocrust with i-th soil)
  meta    <- meta[order(meta$grupo, meta$par), ]
  otu_mat <- otu_mat[, rownames(meta)]

  # pairing checks
  stopifnot(!anyNA(meta$grupo))                       # ambiente só tem "crosta"/"solo"
  stopifnot(all(table(meta$grupo) == 8))              # 8 de cada
  stopifnot(all(table(meta$par, meta$grupo) == 1))    # cada par tem 1 crosta e 1 solo
  stopifnot(identical(meta$par[meta$grupo == "crosta"],
                      meta$par[meta$grupo == "solo"]))

  set.seed(seed)
  x  <- aldex.clr(otu_mat, as.character(meta$grupo),
                  mc.samples = mc.samples, denom = "all")
  tt <- aldex.ttest(x, paired.test = TRUE, hist.plot = FALSE, verbose = FALSE)
  ef <- aldex.effect(x, paired.test = TRUE, verbose = FALSE)

  res <- data.frame(ef, tt, check.names = FALSE)
  res$feature_id <- rownames(res)
  res$level <- level

  tax_df_a <- as.data.frame(tax_table(ps_level)) |>
    tibble::rownames_to_column("feature_id")

  dplyr::left_join(res, tax_df_a, by = "feature_id")
}
levels_to_test <- c("Phylum", "Class", "Order", "Family", "Genus", "ASV")

aldex_all_levels <- lapply(levels_to_test, function(lvl) run_aldex_level(psbase_mestre, lvl))
names(aldex_all_levels) <- levels_to_test

summary_aldex <- bind_rows(lapply(names(aldex_all_levels), function(lvl) {
  df <- aldex_all_levels[[lvl]]
  data.frame(
    level = lvl,
    n_tested = nrow(df),
    n_sig_eBH = sum(df$we.eBH < 0.05, na.rm = TRUE),
    n_enriched_crosta = sum(df$we.eBH < 0.05 & df$effect < 0, na.rm = TRUE),
    n_enriched_solo = sum(df$we.eBH < 0.05 & df$effect > 0, na.rm = TRUE)
  )
}))

summary_aldex

aldex_sig_table <- bind_rows(aldex_all_levels) %>%
  dplyr::filter(we.eBH < 0.05) %>%
  dplyr::select(level, feature_id, effect, we.ep, we.eBH, wi.ep, wi.eBH,
                Kingdom, Phylum, Class, Order, Family, Genus, Species) %>%
  dplyr::arrange(level, we.eBH)

aldex_sig_table


df_plot <- dplyr::bind_rows(aldex_all_levels) |>
  dplyr::filter(
    level %in% c("Phylum", "Class", "Order", "Family", "Genus", "ASV"),
    !is.na(effect),
    !is.na(we.eBH)
  ) |>
  dplyr::mutate(
    level = factor(
      level,
      levels = c("Phylum", "Class", "Order", "Family", "Genus", "ASV")
    ),

    direction = dplyr::case_when(
      we.eBH < 0.05 & effect < 0 ~ "Biocrust",
      we.eBH < 0.05 & effect > 0 ~ "Soil",
      TRUE ~ "Not significant"
    ),

    neg_log_p = -log10(
      pmax(we.eBH, .Machine$double.xmin)
    )
  )

build_label <- function(Genus, Family, Order, Class, Phylum, nivel) {

  cadeia <- c(
    Genus = Genus,
    Family = Family,
    Order = Order,
    Class = Class,
    Phylum = Phylum
  )

  ranks <- c("Genus", "Family", "Order", "Class", "Phylum")

  inicio <- match(nivel, ranks)

  for (i in inicio:length(ranks)) {

    valor <- as.character(cadeia[[ranks[i]]])

    if (!is.na(valor) && valor != "" && valor != "Unclassified") {

      sufixo <- if (i == inicio) "" else
        paste0(" (unclassified ", tolower(nivel), ")")

      return(paste0(valor, sufixo))
    }
  }

  "Unclassified"
}

# Generate labels only for taxonomic levels (not ASVs)

df_plot <- df_plot |>
  dplyr::rowwise() |>
  dplyr::mutate(
    label = if (as.character(level) == "ASV") {
      NA_character_
    } else {
      build_label(
        Genus,
        Family,
        Order,
        Class,
        Phylum,
        as.character(level)
      )
    }
  ) |>
  dplyr::ungroup()

# Only significant taxa receive labels

df_labels <- df_plot |>
  dplyr::filter(
    we.eBH < 0.05,
    level != "ASV"
  )

df_labels |>
  dplyr::arrange(level, we.eBH) |>
  dplyr::transmute(Level = level, Taxon = label, Phylum,
                   `Enriched in` = direction,
                   `Effect size` = round(effect, 2),
                   `p (BH)` = signif(we.eBH, 3)) |>
  write.csv(out("TableS6_aldex2_significant.csv"), row.names = FALSE)

summary_figure7 <- df_plot |>
  dplyr::group_by(level) |>
  dplyr::summarise(
    Tested = dplyr::n(),
    Significant = sum(we.eBH < 0.05),
    Not_significant = sum(we.eBH >= 0.05),
    .groups = "drop"
  )

print(summary_figure7)

pal_dir <- c(
  "Biocrust" = "#6C8645",
  "Soil" = "#C18748",
  "Not significant" = "grey75"
)

# Shared axis limits across all six panels

x_lim <- max(abs(df_plot$effect), na.rm = TRUE) * 1.15

y_lim <- max(df_plot$neg_log_p, na.rm = TRUE) * 1.15

p_volcano <- ggplot2::ggplot(
  df_plot,
  ggplot2::aes(
    x = effect,
    y = neg_log_p
  )
) +

  # Reference lines

  ggplot2::geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey60"
  ) +

  ggplot2::geom_hline(
    yintercept = -log10(0.05),
    linetype = "dotted",
    color = "grey60"
  ) +

  # All tested taxa, including ASVs

  ggplot2::geom_point(
    ggplot2::aes(
      color = direction,
      size = ifelse(as.character(level) == "ASV", 0.7, 2),
      alpha = ifelse(as.character(level) == "ASV", 0.35, 0.85)
    )
  ) +

  ggplot2::scale_size_identity(guide = "none") +
  ggplot2::scale_alpha_identity(guide = "none") +

  # Labels for significant taxa only

  ggrepel::geom_text_repel(
    data = df_labels,
    ggplot2::aes(
      label = label,
      color = direction
    ),
    size = 3.8,
    box.padding = 0.65,
    point.padding = 0.35,
    max.overlaps = Inf,
    min.segment.length = 0,
    show.legend = FALSE
  ) +

  # Six taxonomic levels

  ggplot2::facet_wrap(
    ~ level,
    scales = "fixed",
    ncol = 3,
    labeller = ggplot2::labeller(
      level = c(
        "Phylum" = "a. Phylum",
        "Class" = "b. Class",
        "Order" = "c. Order",
        "Family" = "d. Family",
        "Genus" = "e. Genus",
        "ASV" = "f. ASV"
      )
    )
  ) +

  # Colors

  ggplot2::scale_color_manual(
    values = pal_dir,
    breaks = c("Biocrust", "Soil", "Not significant"),
    name = "Enriched in"
  ) +

  # Shared axes

  ggplot2::scale_x_continuous(
    limits = c(-x_lim, x_lim)
  ) +

  ggplot2::scale_y_continuous(
    limits = c(0, y_lim),
    expand = ggplot2::expansion(mult = 0)
  ) +

  # Theme

  ggplot2::theme_bw(base_size = 12) +

  ggplot2::theme(
    legend.position = "bottom",
    legend.title = ggplot2::element_text(
      face = "bold",
      size = 12
    ),
    legend.text = ggplot2::element_text(size = 12),
    strip.text = ggplot2::element_text(
      face = "bold",
      size = 12
    ),
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(
      color = "grey90"
    ),
    axis.title = ggplot2::element_text(size = 12),
    axis.text = ggplot2::element_text(size = 10.5),
    plot.margin = ggplot2::margin(8, 8, 8, 8)
  ) +

  ggplot2::labs(
    x = "ALDEx2 standardized effect size",
    y = "-log10(BH-adjusted p-value)"
  )

p_volcano

ggplot2::ggsave(
  out("Fig7_aldex2_volcano.png"),
  plot = p_volcano,
  width = 13,
  height = 9,
  units = "in",
  dpi = 300,
  bg = "white"
)

# 11. Shared taxa and core microbiome (Fig. 8, Fig. S2, Tables S7-S8) ----

DET  <- 0.001
PREV <- 0.5
print(range(sample_sums(pstsc)))

split_amb <- function(ps) list(crosta = subset_samples(ps, ambiente == "crosta"),
                               solo   = subset_samples(ps, ambiente == "solo"))
core_by_amb <- function(lst, det = DET, prev = PREV)
  lapply(lst, core_members, detection = det, prevalence = prev)

# ASV occurrence in the rarefied dataset (Fig. S2)
asv_occ <- lapply(split_amb(ps_rare), function(p) taxa_names(p)[taxa_sums(p) > 0])
print(c(total       = length(union(asv_occ$crosta, asv_occ$solo)),
        crosta_only = length(setdiff(asv_occ$crosta, asv_occ$solo)),
        solo_only   = length(setdiff(asv_occ$solo, asv_occ$crosta)),
        shared      = length(intersect(asv_occ$crosta, asv_occ$solo))))

fig_s2 <- ggVennDiagram(setNames(asv_occ, c("Biocrust", "Soil")), label_alpha = 0) +
  scale_fill_gradient(low = "white", high = cores_amb[["crosta"]]) +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  theme(legend.position = "none")
fig_s2
ggsave(out("FigS2_asv_venn.png"), fig_s2, width = 6, height = 6, dpi = 300, bg = "white")

# genus-level core
pstsc_gen <- tax_glom(pstsc, taxrank = "Genus", NArm = FALSE)
amb_gen   <- split_amb(pstsc_gen)

tax_gen <- as.data.frame(tax_table(pstsc_gen)) %>%
  rownames_to_column("node") %>%
  mutate(named = !is.na(Genus) & Genus != "" & Genus != "Unclassified",
         label = ifelse(named & (duplicated(Genus) | duplicated(Genus, fromLast = TRUE)),
                        paste0(Genus, " (", Family, ")"), Genus))

# mean abundance, number of samples with detection, and number per site (CE / PO)
stats_gen <- imap_dfr(amb_gen, function(p, amb) {
  m <- as(otu_table(p), "matrix"); if (!taxa_are_rows(p)) m <- t(m)
  pres <- m > DET
  tibble(node = rownames(m), ambiente = amb, n_amostras = ncol(m),
         mean_pct = rowMeans(m) * 100,
         n_det = rowSums(pres),
         n_CE  = rowSums(pres[, grepl("^CE", colnames(m)),  drop = FALSE]),
         n_PO  = rowSums(pres[, !grepl("^CE", colnames(m)), drop = FALSE]))
})

core_gen <- function(det = DET, prev = PREV) core_by_amb(amb_gen, det, prev)

classify <- function(cg) {
  tibble(node = union(cg$crosta, cg$solo)) %>%
    mutate(core = case_when(node %in% cg$crosta & node %in% cg$solo ~ "Shared",
                            node %in% cg$crosta ~ "Biocrust only",
                            TRUE ~ "Soil only"))
}

cg_main <- core_gen()

master <- classify(cg_main) %>%
  inner_join(filter(tax_gen, named), by = "node") %>%
  left_join(pivot_wider(stats_gen, id_cols = node, names_from = ambiente,
                        values_from = c(mean_pct, n_det, n_CE, n_PO)), by = "node") %>%
  mutate(core = factor(core, levels = c("Biocrust only", "Shared", "Soil only")),
         sitios_ok = case_when(   # >= 2 amostras em cada sítio, onde é core
           core == "Biocrust only" ~ n_CE_crosta >= 2 & n_PO_crosta >= 2,
           core == "Soil only"     ~ n_CE_solo   >= 2 & n_PO_solo   >= 2,
           TRUE ~ n_CE_crosta >= 2 & n_PO_crosta >= 2 & n_CE_solo >= 2 & n_PO_solo >= 2)) %>%
  arrange(core, Phylum, desc(pmax(mean_pct_crosta, mean_pct_solo)))

print(count(master, core))               # esperado: 24 / 16 / 18
print(count(master, core, sitios_ok))
print(stats_gen %>%                      # regra efetiva do limiar (mín. de amostras de 8)
        filter((ambiente == "crosta" & node %in% cg_main$crosta) |
                 (ambiente == "solo"   & node %in% cg_main$solo)) %>%
        group_by(ambiente) %>% summarise(min_amostras = min(n_det)))
print(filter(master, Phylum == "Cyanobacteriota"))

# share of mean relative abundance represented by the named core genera
master %>% summarise(biocrust = sum(mean_pct_crosta), soil = sum(mean_pct_solo))

# core genera shared with the other compartment but below the core criteria there
master %>% summarise(biocrust_only_detected_in_soil  = sum(core == "Biocrust only" & mean_pct_solo > 0),
                     soil_only_detected_in_biocrust  = sum(core == "Soil only" & mean_pct_crosta > 0))
master %>% filter((core == "Biocrust only" & mean_pct_solo == 0) |
                    (core == "Soil only" & mean_pct_crosta == 0)) %>% pull(label)

master %>%
  transmute(Core = core, Phylum, Family, Genus = label,
            `Mean abundance, biocrust (%)` = round(mean_pct_crosta, 3),
            `Mean abundance, soil (%)`     = round(mean_pct_solo, 3),
            `Samples > 0.1%, biocrust (of 8)` = n_det_crosta,
            `Samples > 0.1%, soil (of 8)`     = n_det_solo) %>%
  write.csv(out("TableS7_core_genera.csv"), row.names = FALSE)

# sensitivity to detection and prevalence thresholds (Table S8)
sens <- expand_grid(det = c(0.0001, 0.001, 0.005), prev = c(0.5, 0.75, 0.9)) %>%
  pmap_dfr(function(det, prev) {
    cl <- classify(core_gen(det, prev)) %>% semi_join(filter(tax_gen, named), by = "node")
    tibble(detection_pct = det * 100, prevalence = prev,
           biocrust_core = sum(cl$core != "Soil only"),
           soil_core     = sum(cl$core != "Biocrust only"),
           shared = sum(cl$core == "Shared"),
           biocrust_only = sum(cl$core == "Biocrust only"),
           soil_only     = sum(cl$core == "Soil only"),
           pct_main_retained = round(100 * mean(master$node %in% cl$node), 1))
  })
print(sens)
write.csv(sens, out("TableS8_core_sensitivity.csv"), row.names = FALSE)

# heatmap of core genera (Fig. 8)
TOP_N <- 100   # 100 = todos os gêneros; use 15 para só os mais abundantes por compartimento

pal_phylum <- setNames(colorRampPalette(pal_combinada)(n_distinct(master$Phylum)),
                       sort(unique(master$Phylum)))

meta_hm <- data.frame(sample_data(pstsc_gen)) %>%
  rownames_to_column("sample") %>%
  mutate(sitio = ifelse(grepl("^CE", sample), "CE", "PO"),
         Environment = recode(ambiente, crosta = "Biocrust", solo = "Soil")) %>%
  arrange(factor(ambiente, c("crosta", "solo")), sitio, sample)

sel <- master %>%
  mutate(maxab = pmax(mean_pct_crosta, mean_pct_solo)) %>%
  group_by(core) %>% slice_max(maxab, n = TOP_N) %>% ungroup() %>%
  arrange(core, Phylum, desc(maxab)) %>%
  mutate(y = factor(node, levels = rev(node)))

m_gen <- as(otu_table(pstsc_gen), "matrix")
if (!taxa_are_rows(pstsc_gen)) m_gen <- t(m_gen)

hm <- m_gen[sel$node, meta_hm$sample, drop = FALSE] %>%
  as.data.frame() %>%
  rownames_to_column("node") %>%
  pivot_longer(-node, names_to = "sample", values_to = "ab") %>%
  left_join(select(meta_hm, sample, Environment, sitio), by = "sample") %>%
  left_join(select(sel, node, y, core), by = "node") %>%
  mutate(
    pct = ab * 100,

    # separate absence from presence below the threshold
    status = case_when(
      ab == 0  ~ "No reads",
      ab <= DET ~ "Detected below threshold"
    ),

    sample = factor(sample, levels = meta_hm$sample)
  )

p_hm <- ggplot(hm, aes(sample, y)) +

  # cells with no reads or below 0.1%
  geom_tile(
    data = filter(hm, ab <= DET),
    aes(fill = status),
    colour = "white",
    linewidth = 0.2
  ) +

  scale_fill_manual(
    name = "Detection",
    values = c(
      "No reads" = "grey93",
      "Detected below threshold" = "#f2f3a3"
    ),
    breaks = c("No reads", "Detected below threshold"),
    labels = c("No reads", "Detected (<0.1%)")
  ) +

  # independent scale for abundances above 0.1%
  ggnewscale::new_scale_fill() +

  geom_tile(
    data = filter(hm, ab > DET),
    aes(fill = pct),
    colour = "white",
    linewidth = 0.2
  ) +

  scale_fill_viridis_c(
    option = "mako",
    direction = -1,
    trans = "log10",
    limits = c(DET * 100, 20),
    oob = scales::squish,
    breaks = c(0.1, 1, 10),
    labels = c("0.1", "1", "10"),
    name = "Relative\nabundance (%)"
  ) +

  facet_grid(
    core ~ Environment + sitio,
    scales = "free",
    space = "free"
  ) +

  labs(x = NULL, y = NULL) +

  theme_minimal(base_size = 10) +

  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 8
    ),
    panel.grid = element_blank(),
    panel.spacing = unit(0.15, "lines"),
    strip.background = element_rect(
      fill = "grey90",
      colour = NA
    ),
    strip.text.x = element_text(face = "bold"),
    strip.text.y = element_text(
      angle = 0,
      hjust = 0,
      face = "bold"
    )
  )

# phylum colour bar with genus names
p_ph <- ggplot(sel, aes(x = 1, y = y, fill = Phylum)) +
  geom_tile() +
  facet_grid(core ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = setNames(master$label, master$node)) +
  scale_fill_manual(values = pal_phylum) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_blank(),
        panel.grid = element_blank(),
        panel.spacing = unit(0.15, "lines"),
        strip.text = element_blank())

fig_core_heatmap <- p_ph + p_hm +
  plot_layout(widths = c(1, 7), guides = "collect")

fig_core_heatmap

ggsave(
  out("Fig8_core_heatmap.png"),
  fig_core_heatmap,
  width = 11,
  height = 2.5 + 0.18 * nrow(master),
  dpi = 300
)

sessionInfo()
