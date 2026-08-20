rm(list = ls())

# Load required packages
library(tidyverse)    
library(igraph)
library(ggraph)
library(tidygraph)
library(ggpubr)         
library(patchwork)  
library(pheatmap)
library(ggrepel)       
library(corrplot)     
library(genscore)

# Load AGP data
agp <- readRDS("agp_class_abd.rds")

# Load rCCLasso Dependencies & Define Correlation Network Visualization Helper
source("cclasso.R")
source("Functions.R")
plot_corr_network <- function(corr, node_names = NULL,
                              layout_df, ranges,
                              eps = 1e-12, main = NULL, legend.position = "none") {
  stopifnot(is.matrix(corr), nrow(corr) == ncol(corr))
  p <- nrow(corr)
  
  if (is.null(node_names)) {
    node_names <- rownames(corr)
    if (is.null(node_names)) node_names <- paste0("V", seq_len(p))
  }
  
  idx <- which(upper.tri(corr), arr.ind = TRUE)
  edges <- data.frame(
    from = node_names[idx[,1]],
    to   = node_names[idx[,2]],
    corr = corr[idx],
    stringsAsFactors = FALSE
  )
  edges <- edges[is.finite(edges$corr) & abs(edges$corr) > eps, ]
  
  g <- tbl_graph(nodes = data.frame(name = node_names), edges = edges, directed = FALSE) |>
    activate(edges) |>
    mutate(
      abs_corr = abs(corr),
      sign = ifelse(corr >= 0, "pos", "neg")
    ) |>
    activate(nodes) |>
    mutate(strength = centrality_degree(weights = abs_corr))  # sum |corr|
  
  node_order <- g %>% activate(nodes) %>% pull(name)
  lay <- layout_df[match(node_order, layout_df$name), ]
  
  ggnet <- ggraph(g, layout = "manual", x = lay$x, y = lay$y) +
    geom_edge_link(aes(edge_width = abs_corr, edge_colour = sign),
                   alpha = 0.8, lineend = "round") +
    geom_node_point(aes(size = strength, colour = name)) + #"grey30"
    scale_colour_manual(values = colors, guide = "none") +
    geom_node_text(aes(label = name), repel = TRUE, size = 3) +
    scale_edge_width(
      name   = "|corr|",
      range  = c(0.2, 3.5),
      limits = ranges$edge_abs
    ) +
    scale_edge_colour_manual(
      name = "Sign",
      values = c(pos = "steelblue", neg = "tomato3")
    ) +
    scale_size(
      name   = "Centrality",
      range  = c(2.5, 8),
      limits = ranges$strength
    ) +
    theme_graph() +
    theme(legend.position = legend.position)
  if (!is.null(main)) ggnet <- ggnet + ggtitle(main)
  ggnet
}

# ==============================================================================
# rCCLasso Analysis of AGP Data for Age-Related Microbial Networks
# ==============================================================================

# Offset + Relative Abundance Normalization
agp_cc <- map(agp, ~ { 
  group=.x
  group[group==0]=1e-7
  group=t(apply(group, 1, function(x){x/sum(x)}))
  group })

# Perform rCCLasso correlation estimation across all 7 age groups
res_agp=list()
for (g in 1:7) {
  print(paste0("age",g))
  res_agp[[g]]=rcclasso(comp.data = agp_cc[[g]], n_runs = 100, seed = 123)
}

# Update correlation matrix with p-value thresholding
corr_agp <- lapply(res_agp, function(x){
  corr <- x$corr
  p.adj <- x$p_vals
  corr[p.adj>0.05] <- 0
  return(corr)
})

# Visualization Setups
ver_name=colnames(agp$age1)
ver_order=c("Actinomycetia", "Coriobacteriia", "Bacteroidia", 
            "Bacilli", "Clostridia", "Erysipelotrichia", "Fusobacteriia", "Alphaproteobacteria", 
            "Betaproteobacteria", "Deltaproteobacteria", "Gammaproteobacteria", 
            "Mollicutes", "Verrucomicrobiae")

phylum_legend=c("Actinobacteria","Bacteroidetes","Firmicutes","Fusobacteria",
                "Proteobacteria","Tenericutes","Verrucomicrobia")

phylum_colors=c("red","orange","green","grey","blue", "purple", "brown")
colors = c( "#e41a1c","#e41a1c", "#ff7f00","#33a02c","#33a02c", "#33a02c",
            "grey", "blue","blue", "blue", "blue", "purple", "brown")
names(colors) <- ver_order
names(phylum_colors) <- phylum_legend
age_group=c("18-30","31-37","38-44","45-51","52-57","58-64","65+")

# Figure 3c Age-group-specific networks
base <- read_rds("./results/base.rds") # Load Base Network Layout & Scale Limits
figs.agp <- map(1:7, ~plot_corr_network(corr_agp[[.x]], layout_df = base$layout_df, ranges = base$ranges, node_names = ver_name))

# Figure 3a: Boxplots of node degrees & Figure 3b: Line plots of node degrees by class
palette_7 <- c("black", "purple", "blue", "red", "orange", "pink", "green")

agp_unweighted_deg <- t(sapply(corr_agp, function(x) rowSums(x != 0)))
agp_weighted_deg   <- t(sapply(corr_agp, function(x) rowSums(abs(x))))

colnames(agp_unweighted_deg) <- colnames(agp_weighted_deg) <- ver_name
my_comparisons <- split(embed(age_group, 2)[, 2:1], 1:(length(age_group) - 1))

data_long_unweighted  <- expand.grid(x = ver_name, Group = age_group) |>
  mutate(
    Group  = factor(Group, levels = age_group),
    x      = factor(x, levels = ver_name),
    Degree = as.vector(t(agp_unweighted_deg))
  )

agp.ggbox1 <- ggboxplot(
  data_long_unweighted, x = "Group", y = "Degree",
  color = "Group", palette = palette_7
) + 
  stat_compare_means(
    comparisons = my_comparisons, paired = TRUE,
    symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf),
                       symbols   = c("****", "***", "**", "*", "ns")),
    tip.length  = 0.015, step.increase = -0.02
  ) +
  ylab("Unweighted Degree")

agp.ggline1 <- ggplot(data_long_unweighted, aes(x = x, y = Degree, color = Group, group = Group)) +
  geom_point() +
  geom_line() +  
  labs(x = "", y = "Unweighted Degree") +
  scale_color_manual(name = "Group", values = palette_7) +
  scale_y_continuous(limits = c(0, 10)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

data_long_weighted <- expand.grid(x = ver_name, Group = age_group) |>
  mutate(
    Group  = factor(Group, levels = age_group),
    x      = factor(x, levels = ver_name),
    Degree = as.vector(t(agp_weighted_deg))
  )

agp.ggbox2 <- ggboxplot(
  data_long_weighted, x = "Group", y = "Degree",
  color = "Group", palette = palette_7
) + 
  stat_compare_means(
    comparisons = my_comparisons, paired = TRUE,
    symnum.args = list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, Inf),
                       symbols   = c("****", "***", "**", "*", "ns")),
    tip.length  = 0.015, step.increase = -0.02
  ) +
  ylab("Weighted Degree")

agp.ggline2 <- ggplot(data_long_weighted, aes(x = x, y = Degree, color = Group, group = Group)) +
  geom_point() +
  geom_line() +  
  labs(x = "", y = "Weighted Degree") +
  scale_color_manual(name = "Group", values = palette_7) +
  scale_y_continuous(limits = c(0, 1.5)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

agp.ggbox1|agp.ggbox2
agp.ggline1|agp.ggline2

# Figure 3d: Barplot of pair occurrence frequency across k age networks (k = 0 to 7)
edge_mat <- sapply(corr_agp, function(m) as.numeric(m[lower.tri(m)] != 0))
df_deg <- as.data.frame(table(rowSums(edge_mat)))
colnames(df_deg) <- c("Degree", "Count")
ggplot(df_deg, aes(x = Degree, y = Count)) +
  geom_bar(stat = "identity", fill = "steelblue", width = 0.7) +
  theme_minimal() +
  labs(title = "",
       x = "Number of Age Groups",
       y = "Frequency (Number of Taxa)") +
  geom_text(aes(label = Count), vjust = -0.5, size = 6) + 
  theme(
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 16),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )

# Figure 3e: Heatmap of 78 Microbial Pair Correlation Dynamics Across Age Groups
abs_edge_mat <- sapply(corr_agp, function(m) {
  abs(m[lower.tri(m)])
})
rownames(abs_edge_mat) <- combn(ver_name, 2, function(x) paste(x[1], x[2], sep = " - "))
colnames(abs_edge_mat) <- age_group 
abs_edge_mat <- abs_edge_mat[order(rowMeans(abs_edge_mat), decreasing = TRUE), ]
pheatmap(abs_edge_mat, 
         cluster_rows = FALSE, 
         cluster_cols = FALSE, 
         color = colorRampPalette(c("white", "#2C7BB6"))(100),
         main = "Edge Heatmap",
         border_color = "white")




# ==============================================================================
# Pseudo Count Sensitivity Analysis: Offset 2 (half minimal pseudo count)
# ==============================================================================
# Offset + Relative Abundance Normalization
agp_cc2 <- map(agp, ~ { 
  group = .x
  offset = 0.5 * min(group[group != 0])
  group[group == 0] = offset
  group = t(apply(group, 1, function(x) { x / sum(x) }))
  group 
})

# Perform rCCLasso correlation estimation across all 7 age groups (Offset 2)
res_agp2 <- list()
for (g in 1:7) {
  print(paste0("age ", g, " (Offset 2)"))
  res_agp2[[g]] <- rcclasso(comp.data = agp_cc2[[g]], n_runs = 100, seed = 123, fdr = FALSE)
}

# Update correlation matrix with p-value thresholding
corr_agp2 <- lapply(res_agp2, function(x) {
  corr <- x$corr
  p.adj <- x$p_vals
  corr[p.adj > 0.05] <- 0
  return(corr)
})

upper.ind <- upper.tri(res_agp[[1]]$p_vals)
plot_df <- map_dfr(1:7, function(i){
  x <- -log10(res_agp[[i]]$p_vals[upper.ind])
  y <- -log10(res_agp2[[i]]$p_vals[upper.ind])
  data.frame(Age = age_group[i], x = x, y = y)
})

cor_df <- plot_df %>%
  group_by(Age) %>%
  summarise(r = cor(x, y), xpos = quantile(x, 0.05), ypos = quantile(y, 0.95),
    label = sprintf("r = %.3f", r), .groups = "drop")

ggplot(plot_df, aes(x, y)) +
  geom_point(size = 0.4, alpha = 0.35, color = "steelblue") +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "red") +
  facet_wrap(~Age, ncol = 3) +
  geom_text(data = cor_df, aes(x = xpos, y = ypos, label = label),
    inherit.aes = FALSE, hjust = 0, vjust = 1, size = 4) +
  labs(x = expression(-log[10](p[1])), y = expression(-log[10](p[2])),
    title = "") +
  theme_bw(base_size = 13) +
  theme(
    strip.background = element_rect(fill = "grey90"),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5)
  )

plot_df <- map_dfr(1:7, function(i){
  x <- res_agp[[i]]$corr[upper.ind]
  y <- res_agp2[[i]]$corr[upper.ind]
  data.frame(Age = age_group[i], x = x, y = y)
})

cor_df <- plot_df %>%
  group_by(Age) %>%
  summarise(r = cor(x, y), xpos = min(x), ypos = max(y),
    label = sprintf("r = %.3f", r), .groups = "drop"
  )

ggplot(plot_df, aes(x, y)) +
  geom_point(size = 0.4, alpha = 0.35, color = "steelblue") +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "red") +
  geom_text(data = cor_df, aes(x = xpos, y = ypos, label = label),
    inherit.aes = FALSE, hjust = 0, vjust = 1, size = 4) +
  facet_wrap(~Age, ncol = 3) +
  coord_equal() +
  labs(x = expression(hat(r)[1]), y = expression(hat(r)[2]),
    title = "") +
  theme_bw(base_size = 13) +
  theme(
    strip.background = element_rect(fill = "grey90"),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5)
  )




# ==============================================================================
# Age-Related Changes in Class Level Relative Abundance
# ==============================================================================
rm(list = ls())
library("Compositional")
library("tidyr")
library(purrr)
library(ggplot2)
library(corrplot)

comp.mean.test.p=function(data1,data2){
  n1=dim(data1)[1]
  n2=dim(data2)[1]
  ina = c(rep(1,n1),rep(2,n2))
  test=comp.test(rbind(data1,data2),ina,test = "james")
  p=test$info[2]
  return(as.vector(p))
}
p.sign=function(p.matrix){
  p.sign=ifelse(p.matrix <= 0.0001, "****",
                ifelse(p.matrix <= 0.001, "***",
                       ifelse(p.matrix <= 0.01, "**",
                              ifelse(p.matrix <= 0.05, "*", "ns"))))
  return(p.sign)
}

comp.mean.test.pmatrix=function(data_list){
  n=length(data_list)
  p.matrix=matrix(0,nrow = n,ncol=n)
  for (i in 1:(n-1)) {
    for(j in (i+1):n){
      data1=data_list[[i]]
      data2=data_list[[j]]
      p.matrix[j,i]=p.matrix[i,j]=comp.mean.test.p(data1,data2)
    }
  }
  return(p.matrix)
}
heatmap.pmatrix=function(p.matrix){
  p.matrix[p.matrix==0]=NA
  colnames(p.matrix)=rownames(p.matrix)=age_group 
  corrplot(p.matrix, method = "color", type = "upper",is.corr = F,
           tl.col = c("black","purple","blue", "red", "orange","pink","green"), tl.srt = 45, 
           col = c(colorRampPalette(c("blue","#6464FF"))(5),colorRampPalette(c("#7E7EFF","#E5E5FF"))(95)),
           #col = c(colorRampPalette(c("red", "lightcoral"))(5),colorRampPalette(c("#AAAAFF","blue"))(95)),  
           add = FALSE, 
           tl.cex = 0.9,          
           cl.cex = 0.9,          
           number.cex = 1,      
           title = "",
           na.label="square",
           na.label.col="white"
  )
  symbol_matrix <- ifelse(p.matrix <= 0.0001, "****",
                          ifelse(p.matrix <= 0.001, "***",
                                 ifelse(p.matrix <= 0.01, "**",
                                        ifelse(p.matrix <= 0.05, "*", ""))))
  symbol_matrix[upper.tri(symbol_matrix)]=""
  ##fdr
  p.matrix.adjust=p.matrix
  p.matrix.adjust[upper.tri(p.matrix.adjust)]=p.adjust(p.matrix[upper.tri(p.matrix)],method = "fdr")
  p.matrix.adjust[lower.tri(p.matrix.adjust)]=p.adjust(p.matrix[lower.tri(p.matrix)],method = "fdr")
  symbol_matrix.adjust <- ifelse(p.matrix.adjust <= 0.0001, "****",
                                 ifelse(p.matrix.adjust <= 0.001, "***",
                                        ifelse(p.matrix.adjust <= 0.01, "**",
                                               ifelse(p.matrix.adjust <= 0.05, "*", ""))))
  symbol_matrix.adjust[upper.tri(symbol_matrix.adjust)]=""
  text(x = rep(1:nrow(p.matrix), ncol(p.matrix)), 
       y = rep(ncol(p.matrix):1, each = nrow(p.matrix)), 
       labels = symbol_matrix, 
       cex = 1.5, col = "black")
  text(x = rep(1:nrow(p.matrix), ncol(p.matrix)), 
       y = rep(ncol(p.matrix):1, each = nrow(p.matrix))-0.2, 
       labels = symbol_matrix.adjust, 
       cex = 1.5, col = "red")
}

##class level
agp <- readRDS("agp_class_abd.rds")
order=c("Actinomycetia", "Coriobacteriia", "Bacteroidia", 
        "Bacilli", "Clostridia", "Erysipelotrichia", "Fusobacteriia", "Alphaproteobacteria", 
        "Betaproteobacteria", "Deltaproteobacteria", "Gammaproteobacteria", 
        "Mollicutes", "Verrucomicrobiae")
colors = c( "#e41a1c","#a50026", "#ff7f00","#33a02c","darkgreen", "#66a61e",
            "black", "blue","#3182bd", "#6baed6", "#9ecae1", "purple", "brown")
age_group=c("18-30","31-37","38-44","45-51","52-57","58-64","65+")

####Fullgaroup
significance = unlist(map(1:6,~comp.mean.test.p(agp[[.x]],agp[[.x+1]])))
significance = round(significance,3)
mean_prop <- as.data.frame(sapply(agp, colMeans))
mean_prop <- t(mean_prop)
mean_prop=mean_prop[,order]
rownames(mean_prop) <- age_group
prop_long <- data.frame(
  Row = rownames(mean_prop),
  mean_prop,
  stringsAsFactors = FALSE
) %>%
  gather(Component, Value, -Row)
prop_long$Component = factor(prop_long$Component, levels = order)
ggplot(prop_long, aes(x = Row, y = Value, fill = Component)) +
  geom_bar(stat = "identity", position = "fill") +
  labs(title = "AGP Dataset",
       x = "Group",
       y = "Relative Proportion (Class)") +
  scale_y_continuous(labels = scales::percent_format(scale = 100)) + 
  scale_fill_manual(values = colors,labels = c("X.4C0d.2" = "4C0d.2")) + 
  theme_minimal()


class_agp.p=comp.mean.test.pmatrix(agp)

heatmap.pmatrix(class_agp.p)





