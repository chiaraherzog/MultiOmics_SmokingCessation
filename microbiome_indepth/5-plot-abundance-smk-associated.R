
# Author: Charlotte Vavourakis

library(tidyverse)
library(ape)
library(ggtreeExtra)
library(ggtree)
library(ggnewscale)
library(rcartocolor)
library(ggpubr)
library(patchwork)
library(viridis)

dir.create("./5-output")
dir.create("../../out/pdf/fig5", recursive = TRUE, showWarnings = FALSE)  # panel PDFs 5e/5f

### Figure 5e/f panel finishing ###----
# Replaces the hand-made Inkscape layer of the published Figure 5 (italic taxon names, column
# call-outs, one colour bar per scale, recovery key, panel title), so 5e/5f come out finished.

# tip_expr(): taxon label as a plotmath expression. Genus (and a single species epithet) in italics;
# "sp.", ASV ids and placeholder taxa (UCG-..., "<family> ... group", unclassified) in roman.
tip_expr <- function(genus, species, label) {
  q <- function(s) gsub("'", "\\\\'", s)
  vapply(seq_along(label), function(i) {
    g <- genus[i]; s <- species[i]; lab <- label[i]
    if (is.na(g) || grepl("UCG|aceae", g)) return(sprintf("'%s'", q(lab)))
    rest <- trimws(substring(lab, nchar(g) + 1))      # after the genus: epithet, "sp.", ASV id
    ital <- g
    if (grepl(" group$", g)) {                          # e.g. "[Eubacterium] xylanophilum group"
      ital <- sub(" group$", "", g); rest <- trimws(paste("group", rest))
    }
    if (!is.na(s) && !grepl("/", s) && startsWith(rest, s)) {
      ital <- paste(ital, s); rest <- trimws(substring(rest, nchar(s) + 1))
    }
    if (nzchar(rest)) sprintf("italic('%s')~'%s'", q(ital), q(rest)) else sprintf("italic('%s')", q(ital))
  }, character(1))
}

# finish_tree(): adds dotted call-outs naming the five columns (left to right: never smoker,
# smoker baseline, association with smoking, M6 smoking cessation, M6 no smoking cessation),
# legends at the bottom and the panel title
finish_tree <- function(p, title, text_size = 3.4) {
  b <- ggplot_build(p)
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  cols <- which(geoms %in% c("NewGeomTile", "GeomTile", "GeomText"))   # the geom_fruit columns
  stopifnot(length(cols) == 5)
  x <- vapply(cols, function(i) mean(b$data[[i]]$x), numeric(1))
  y0 <- 0.45; lev <- c(-0.45, -1.35, -2.25)            # call-out levels below the lowest tip (y = 1)
  xl <- x[1] - 0.35; xr <- x[5] + 0.35
  seg <- data.frame(x    = c(x[1], x[1], x[2], x[2], x[3], x[4], x[4], x[5], x[5]),
                    xend = c(x[1], xl,   x[2], xl,   x[3], x[4], xr,   x[5], xr),
                    y    = c(y0, lev[1], y0, lev[2], y0, y0, lev[2], y0, lev[1]),
                    yend = c(lev[1], lev[1], lev[2], lev[2], lev[3], lev[2], lev[2], lev[1], lev[1]))
  lab <- data.frame(x = c(xl, xl, x[3], xr, xr), y = c(lev[1], lev[2], lev[3] - 0.25, lev[2], lev[1]),
                    hjust = c(1, 1, 0.5, 0, 0), vjust = c(0.5, 0.5, 1, 0.5, 0.5),
                    label = c("Never smoker (control) ", "Smoker baseline ", "Association with smoking (+/−)",
                              " M6 smoking cessation", " M6 no smoking cessation"))
  p +
    geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
                 linetype = "dotted", linewidth = 0.3) +
    geom_text(data = lab, aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust), inherit.aes = FALSE,
              size = text_size) +
    ggtitle(title) +
    theme(plot.title = element_text(size = 13),
          plot.margin = margin(4, 195, 4, 4, unit = "pt"),
          legend.position = "bottom", legend.direction = "horizontal", legend.title.position = "top",
          legend.title = element_text(size = 10), legend.text = element_text(size = 9),
          legend.key.width = unit(0.5, "cm"), legend.key.height = unit(0.25, "cm"),
          legend.box.spacing = unit(1, "mm"), legend.spacing.x = unit(6, "mm"),
          legend.box.margin = margin(0, 0, 0, 8, unit = "pt"),
          # one row of keys under the whole plot, from the left edge (the panel itself is narrow:
          # the tip labels sit in the right margin)
          legend.location = "plot", legend.justification.bottom = "left",
          legend.background = element_blank())
}

### Saliva ###----

#### relabel tree and plot #----
taxlab1 <- readRDS("./4-output/list_saliva.Rds")[[1]]
taxlab1 <- taxlab1 %>%
  mutate(label = case_when(
    is.na(Species) ~ paste0(Genus," sp."),
    grepl("/",Species) ~ paste0(Genus," sp."),
    TRUE ~ paste0(Genus," ",Species)
    )) %>%
  dplyr::mutate(label = case_when(
    Genus %in% c("Streptococcus", "Veillonella") ~ paste0(label," ",OTU),
    TRUE ~ label
  ))

# mark recovery yes/no
recovery <- readRDS("./4-output/list_saliva.Rds")[[6]] %>%
  mutate(recovery = case_when(
    association_cessation %in% c(".","*","**","***") ~ "yes", TRUE ~ "no"
  ))
cols_recovery <- c("black","white")
names(cols_recovery) <- c("yes","no")
shapes_recovery <- c(21,25)
names(shapes_recovery) <- c("yes","no")
taxlab1 <- left_join(taxlab1,recovery, by = c("OTU" = "ASV")) 

phy_tree1 <- read.tree("./5-output/saliva_ASV.nwk")
taxlab1 <- taxlab1[match(phy_tree1$tip.label, taxlab1$OTU),]
identical(phy_tree1$tip.label,c(taxlab1$OTU))
phy_tree1$tip.label <- c(taxlab1$label)
taxlab1 <- taxlab1 %>% relocate(label)
taxlab1$label_expr <- tip_expr(taxlab1$Genus, taxlab1$Species, taxlab1$label)
taxlab_saliva <- taxlab1  # plotted labels, reused for the source-data export at the end

p1 <- ggtree(phy_tree1,
             branch.length="none",
             layout = "rectangular", 
             size = 0.2) %<+%
  taxlab1 +
  geom_tippoint(aes(shape = recovery,
                    fill = recovery)) +
  scale_fill_manual(values=cols_recovery, name = "Recovery upon cessation", guide = guide_legend(nrow = 1, order = 1)) +
  scale_shape_manual(values=shapes_recovery, name = "Recovery upon cessation", guide = guide_legend(nrow = 1, order = 1)) +
  theme(plot.margin=margin(0,0,0,0),
         legend.position="bottom") +
  geom_tiplab(aes(label = label_expr), parse = TRUE, size=3.9,offset = 2.3) + 
  coord_cartesian(clip = "off") + # allow plotting outside of plot panel (see: https://github.com/tidyverse/ggplot2/issues/2536)
  theme(plot.margin = margin(0,195,20,0, unit = "pt")) # increase margins

#### Relative abundance heatmaps #----
# Never smokers
metadat1 <- readRDS("./4-output/list_saliva.Rds")[[3]] %>%
  dplyr::filter(group == "Never smoker (control)") 
dat1 <- readRDS("./4-output/list_saliva.Rds")[[2]] %>%
  dplyr::select(c(metadat1$sampleId)) %>%
  rownames_to_column(var="ASV") %>%
  left_join(taxlab1[,1:2], by = c("ASV" = "OTU")) %>%
  dplyr::select(-ASV,) %>%
  pivot_longer(cols = -label, names_to = "sampleId", values_to = "abund") %>%
  group_by(label) %>%
  summarise(median_value = median(abund, na.rm = TRUE))

# Smoker baseline
metadat2 <- readRDS("./4-output/list_saliva.Rds")[[3]] %>%
  dplyr::filter(group == "Smoker baseline") 
dat2 <- readRDS("./4-output/list_saliva.Rds")[[2]] %>%
  dplyr::select(c(metadat2$sampleId)) %>%
  rownames_to_column(var="ASV") %>%
  left_join(taxlab1[,1:2], by = c("ASV" = "OTU")) %>%
  dplyr::select(-ASV,) %>%
  pivot_longer(cols = -label, names_to = "sampleId", values_to = "abund")  %>%
  group_by(label) %>%
  summarise(median_value = median(abund, na.rm = TRUE))

m <- max(c(max(dat1$median_value),max(dat2$median_value)))

p2 <- p1 + 
  new_scale_fill() + 
  geom_fruit(
    data=dat1,
    geom=geom_tile,
    mapping=aes(y=label, fill=median_value),
    offset = 0.05,   
    pwidth = 0.4 
  ) + 
  scale_fill_carto_c(name = "median rel. abund.", guide = guide_colourbar(order = 2),
                     type = "sequential", palette = "DarkMint", direction = 1,
                     limits = c(0, m),
                     breaks = seq(0, m, by = 0.03)) +
  new_scale_fill() +
  geom_fruit(
    data=dat2,
    geom=geom_tile,
    mapping=aes(y=label, fill=median_value),
    offset = 0.06,
    pwidth = 0.4 
    ) + 
  scale_fill_carto_c(name = "Smoker baseline", guide = "none",
                     type = "sequential", palette = "DarkMint", direction = 1,
                     limits = c(0, m),
                     breaks = seq(0, m, by = 0.02))

#### Smoking association #----

dat4 <- readRDS("./4-output/list_saliva.Rds")[[7]]%>%
  left_join(taxlab1[,1:2], by = c("feature" = "OTU")) %>%
  dplyr::select(-feature)

p3 <- p2 +
  geom_fruit(
    data = dat4,
    geom=geom_text,
    mapping=aes(y = label, label=association_smoking),
    offset = 0.06
  )

#### Relative abundance heatmaps baseline change #----

# M6 smoking cessation
metadat1 <- readRDS("./4-output/list_saliva.Rds")[[5]] %>%
  dplyr::filter(group == "M6 smoking cessation") 
dat1 <- readRDS("./4-output/list_saliva.Rds")[[4]] %>%
  dplyr::select(c(metadat1$sampleId)) %>%
  rownames_to_column(var="ASV") %>%
  left_join(taxlab1[,1:2], by = c("ASV" = "OTU")) %>%
  dplyr::select(-ASV,) %>%
  pivot_longer(cols = -label, names_to = "sampleId", values_to = "abund")  %>%
  group_by(label) %>%
  summarise(mean_value = mean(abund, na.rm = TRUE))

# M6 no smoking cessation
metadat2 <- readRDS("./4-output/list_saliva.Rds")[[5]] %>%
  dplyr::filter(group == "M6 no smoking cessation") 
dat2 <- readRDS("./4-output/list_saliva.Rds")[[4]] %>%
  dplyr::select(c(metadat2$sampleId)) %>%
  rownames_to_column(var="ASV") %>%
  left_join(taxlab1[,1:2], by = c("ASV" = "OTU")) %>%
  dplyr::select(-ASV,) %>%
  pivot_longer(cols = -label, names_to = "sampleId", values_to = "abund")  %>%
  group_by(label) %>%
  summarise(mean_value = mean(abund, na.rm = TRUE))

m <- max(c(max(dat1$mean_value),max(dat2$mean_value)))
  
p4 <- p3 + 
  new_scale_fill() + 
  geom_fruit(
    data=dat1,
    geom=geom_tile,
    mapping=aes(y=label, fill=mean_value),
    offset = 0.06,
    pwidth = 0.4 
  ) + 
  scale_fill_carto_c(name = "mean baseline change", guide = guide_colourbar(order = 3), breaks = c(-0.01, 0, 0.01), labels = c("-0.01", "0", "0.01"),
                     type = "diverging", palette = "Earth", direction = -1,
                     limits = c(-m, m)) +
  new_scale_fill() +
  geom_fruit(
    data=dat2,
    geom=geom_tile,
    mapping=aes(y=label, fill=mean_value),
    offset = 0.061,
    pwidth = 0.4 
  ) + 
  scale_fill_carto_c(name = "M6 no smoking cessation", guide = "none",
                     type = "diverging", palette = "Earth", direction = -1,
                     limits = c(-m, m)) 

p4 <- p4 +
  theme(legend.title = element_text(size=12), #change legend title font size
        legend.text = element_text(size=10),
        legend.position = "bottom",
        legend.direction = "horizontal") 

p_saliva <- finish_tree(p4, "Oral microbiome (saliva)")
ggsave("./5-output/saliva_ggtree.pdf", plot = p_saliva, device = cairo_pdf, width = 14, height = 11.5, units = "cm")
ggsave("../../out/pdf/fig5/5e.pdf", plot = p_saliva, device = cairo_pdf, width = 14, height = 11.5, units = "cm")

### Stool ###----

#### relabel tree and plot #----
taxlab1 <- readRDS("./4-output/list_stool.Rds")[[1]]
taxlab1 <- taxlab1 %>%
  mutate(label = case_when(
    is.na(Genus) ~ "unclassified",
    is.na(Species) & !is.na(Genus) ~ paste0(Genus," sp."),
    grepl("/",Species) ~ paste0(Genus," sp."),
    TRUE ~ paste0(Genus," ",Species)
  ))

# mark recovery yes/no
recovery <- readRDS("./4-output/list_stool.Rds")[[6]] %>%
  mutate(recovery = case_when(
    association_cessation %in% c(".","*","**","***") ~ "yes", TRUE ~ "no"
  ))
cols_recovery <- c("black","white")
names(cols_recovery) <- c("yes","no")
shapes_recovery <- c(21,25)
names(shapes_recovery) <- c("yes","no")
taxlab1 <- left_join(taxlab1,recovery, by = c("OTU" = "ASV")) 

phy_tree1 <- read.tree("./5-output/stool_ASV.nwk")
taxlab1 <- taxlab1[match(phy_tree1$tip.label, taxlab1$OTU),]
identical(phy_tree1$tip.label,c(taxlab1$OTU))
phy_tree1$tip.label <- c(taxlab1$label)
taxlab1 <- taxlab1 %>% relocate(label)
taxlab1$label_expr <- tip_expr(taxlab1$Genus, taxlab1$Species, taxlab1$label)
taxlab_stool <- taxlab1  # plotted labels, reused for the source-data export at the end

p1 <- ggtree(phy_tree1,
             branch.length="none",
             layout = "rectangular", 
             size = 0.2) %<+%
  taxlab1 +
  geom_tippoint(aes(shape = recovery,
                    fill = recovery)) +
  scale_fill_manual(values=cols_recovery, name = "Recovery upon cessation", guide = guide_legend(nrow = 1, order = 1)) +
  scale_shape_manual(values=shapes_recovery, name = "Recovery upon cessation", guide = guide_legend(nrow = 1, order = 1)) +
  theme(plot.margin=margin(0,0,0,0),
        legend.position="bottom") +
  geom_tiplab(aes(label = label_expr), parse = TRUE, size=3.9,offset = 2.1) + 
  coord_cartesian(clip = "off") + # allow plotting outside of plot panel (see: https://github.com/tidyverse/ggplot2/issues/2536)
  theme(plot.margin = margin(0,195,20,0, unit = "pt")) # increase margins

#### Relative abundance heatmaps #----
# Never smokers
metadat1 <- readRDS("./4-output/list_stool.Rds")[[3]] %>%
  dplyr::filter(group == "Never smoker (control)") 
dat1 <- readRDS("./4-output/list_stool.Rds")[[2]] %>%
  dplyr::select(c(metadat1$sampleId)) %>%
  rownames_to_column(var="ASV") %>%
  left_join(taxlab1[,1:2], by = c("ASV" = "OTU")) %>%
  dplyr::select(-ASV,) %>%
  pivot_longer(cols = -label, names_to = "sampleId", values_to = "abund") %>%
  group_by(label) %>%
  summarise(median_value = median(abund, na.rm = TRUE))

# Smoker baseline
metadat2 <- readRDS("./4-output/list_stool.Rds")[[3]] %>%
  dplyr::filter(group == "Smoker baseline") 
dat2 <- readRDS("./4-output/list_stool.Rds")[[2]] %>%
  dplyr::select(c(metadat2$sampleId)) %>%
  rownames_to_column(var="ASV") %>%
  left_join(taxlab1[,1:2], by = c("ASV" = "OTU")) %>%
  dplyr::select(-ASV,) %>%
  pivot_longer(cols = -label, names_to = "sampleId", values_to = "abund")  %>%
  group_by(label) %>%
  summarise(median_value = median(abund, na.rm = TRUE))

m <- max(c(max(dat1$median_value),max(dat2$median_value)))

p2 <- p1 + 
  new_scale_fill() + 
  geom_fruit(
    data=dat1,
    geom=geom_tile,
    mapping=aes(y=label, fill=median_value),
    offset = 0.065,   
    pwidth = 0.35 
  ) + 
  scale_fill_carto_c(name = "median rel. abund.", guide = guide_colourbar(order = 2),
                     type = "sequential", palette = "DarkMint", direction = 1,
                     limits = c(0, m),
                     breaks = seq(0, m, by = 0.005)) +
  new_scale_fill() +
  geom_fruit(
    data=dat2,
    geom=geom_tile,
    mapping=aes(y=label, fill=median_value),
    offset = 0.075,   
    pwidth = 0.35 
  ) + 
  scale_fill_carto_c(name = "Smoker baseline", guide = "none",
                     type = "sequential", palette = "DarkMint", direction = 1,
                     limits = c(0, m),
                     breaks = seq(0, m, by = 0.005))


#### Smoking association #----

dat4 <- readRDS("./4-output/list_stool.Rds")[[7]]%>%
  left_join(taxlab1[,1:2], by = c("feature" = "OTU")) %>%
  dplyr::select(-feature)

p3 <- p2 +
  geom_fruit(
    data = dat4,
    geom=geom_text,
    mapping=aes(y = label, label=association_smoking),
    offset=0.075
  )

#### Relative abundance heatmaps baseline change #----

# M6 smoking cessation
metadat1 <- readRDS("./4-output/list_stool.Rds")[[5]] %>%
  dplyr::filter(group == "M6 smoking cessation") 
dat1 <- readRDS("./4-output/list_stool.Rds")[[4]] %>%
  dplyr::select(c(metadat1$sampleId)) %>%
  rownames_to_column(var="ASV") %>%
  left_join(taxlab1[,1:2], by = c("ASV" = "OTU")) %>%
  dplyr::select(-ASV,) %>%
  pivot_longer(cols = -label, names_to = "sampleId", values_to = "abund")  %>%
  group_by(label) %>%
  summarise(mean_value = mean(abund, na.rm = TRUE))

# M6 no smoking cessation
metadat2 <- readRDS("./4-output/list_stool.Rds")[[5]] %>%
  dplyr::filter(group == "M6 no smoking cessation") 
dat2 <- readRDS("./4-output/list_stool.Rds")[[4]] %>%
  dplyr::select(c(metadat2$sampleId)) %>%
  rownames_to_column(var="ASV") %>%
  left_join(taxlab1[,1:2], by = c("ASV" = "OTU")) %>%
  dplyr::select(-ASV,) %>%
  pivot_longer(cols = -label, names_to = "sampleId", values_to = "abund")  %>%
  group_by(label) %>%
  summarise(mean_value = mean(abund, na.rm = TRUE))

m <- max(c(max(dat1$mean_value),max(dat2$mean_value)))

p4 <- p3 + 
  new_scale_fill() + 
  geom_fruit(
    data=dat1,
    geom=geom_tile,
    mapping=aes(y=label, fill=mean_value),
    offset = 0.075,
    pwidth = 0.35 
  ) + 
  scale_fill_carto_c(name = "mean baseline change", guide = guide_colourbar(order = 3), breaks = c(-0.01, 0, 0.01), labels = c("-0.01", "0", "0.01"),
                     type = "diverging", palette = "Earth", direction = -1,
                     limits = c(-m, m)) +
  new_scale_fill() +
  geom_fruit(
    data=dat2,
    geom=geom_tile,
    mapping=aes(y=label, fill=mean_value),
    offset = 0.076,
    pwidth = 0.35 
  ) + 
  scale_fill_carto_c(name = "M6 no smoking cessation", guide = "none",
                     type = "diverging", palette = "Earth", direction = -1,
                     limits = c(-m, m)) 

p4 <- p4 +
  theme(legend.title = element_text(size=12), #change legend title font size
        legend.text = element_text(size=10),
        legend.position = "bottom",
        legend.direction = "horizontal") 

p_stool <- finish_tree(p4, "Gut microbiome (stool)")
ggsave("./5-output/stool_ggtree.pdf", plot = p_stool, device = cairo_pdf, width = 14, height = 11.5, units = "cm")
ggsave("../../out/pdf/fig5/5f.pdf", plot = p_stool, device = cairo_pdf, width = 14, height = 11.5, units = "cm")

### Source data: Fig 5e (oral, saliva) and Fig 5f (gut, stool) ###----
# One row per ASV in plotted (top-to-bottom) tree order, with every value encoded in the panel.
# Run from out/trees_microbiome/ like the rest of this script; needs only dplyr/ape/ggtree.
source("../../src/write_srcdata.R")
load("../out_lmm_factor.Rdata")  # numeric M6 time P values behind the recovery symbols

tree_srcdata <- function(tissue, taxlab, lmm_assay, file) {
  lst  <- readRDS(sprintf("./4-output/list_%s.Rds", tissue))
  tree <- ape::read.tree(sprintf("./5-output/%s_ASV.nwk", tissue))
  # tip order as drawn (tip relabelling does not change the layout)
  tips <- ggtree::ggtree(tree, branch.length = "none", layout = "rectangular")$data |>
    dplyr::filter(isTip) |> dplyr::arrange(dplyr::desc(y)) |> dplyr::pull(label)
  grp <- function(i_abund, i_meta, group, fun) {
    ids <- lst[[i_meta]]$sampleId[lst[[i_meta]]$group == group]
    apply(lst[[i_abund]][tips, ids, drop = FALSE], 1, fun, na.rm = TRUE)
  }
  lmm <- as.data.frame(out_lmm$`Higher compliance only with packyears`) |>
    dplyr::mutate(ASV = sub(paste0(lmm_assay, "_"), "", x, fixed = TRUE)) |>
    dplyr::filter(x == paste0(lmm_assay, "_", ASV), ASV %in% tips)
  smk <- lst[[7]]
  out <- data.frame(tree_order = seq_along(tips), ASV = tips) |>
    dplyr::left_join(dplyr::select(taxlab, ASV = OTU, taxon_label = label, Phylum, Family, Genus, Species,
                                   recovery_filled_symbol = recovery), by = "ASV") |>
    dplyr::mutate(
      median_rel_abund_never_smoker    = grp(2, 3, "Never smoker (control)", median),
      median_rel_abund_smoker_baseline = grp(2, 3, "Smoker baseline", median),
      smoking_association              = smk$association_smoking[match(ASV, smk$feature)],
      smoking_association_p            = smk$pval[match(ASV, smk$feature)],
      mean_change_M6_cessation         = grp(4, 5, "M6 smoking cessation", mean),
      mean_change_M6_no_cessation      = grp(4, 5, "M6 no smoking cessation", mean),
      lmm_M6_time_estimate_high_compliance = lmm$estimate_visitIdM6[match(ASV, lmm$ASV)],
      lmm_M6_time_p_high_compliance        = lmm$p.value_visitIdM6[match(ASV, lmm$ASV)]) |>
    dplyr::relocate(recovery_filled_symbol, .after = dplyr::last_col())
  # filled symbol = M6 time effect P < 0.1 in the high-compliance model (as stated in Results/legend)
  stopifnot(nrow(out) == length(tips), !anyNA(out$taxon_label), !anyNA(out$lmm_M6_time_p_high_compliance),
            identical(out$recovery_filled_symbol == "yes", out$lmm_M6_time_p_high_compliance < 0.1))
  write_srcdata(out, file)
  file.copy(sprintf("./5-output/%s_ASV.nwk", tissue), sub("[.]txt$", ".tree.nwk", file), overwrite = TRUE)
  invisible(out)
}

tree_srcdata("saliva", taxlab_saliva, "Saliva microbiome: ASVs", "../../srcdata/5e.txt")
tree_srcdata("stool",  taxlab_stool,  "Stool microbiome: ASVs",  "../../srcdata/5f.txt")
