suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(Matrix)
  library(stringr)
  library(dplyr)
  library(patchwork)
  library(ggplot2)
  library(clustree)
  library(cowplot)
  library(monocle)
  library(SCpubr)
  library(UCell)
  library(irGSEA)
  library(GSVA)
  library(GSEABase)
  library(harmony)
  library(plyr)
  library(randomcoloR)
  library(CellChat)
  library(cowplot)
  library(dplyr)
  library(ggunchull)
  library(tidydr)
  library(ggsci)
  library(Cairo)
  library(scCustomize)
  library(qs)
  library(scRNAtoolVis)
  library(jjAnno)
  library(plotly)
  library(SCP)
})

setwd('~/project/20261111_su_pic/')
dir.create('results')
sce <- qread("sce.qs")

metadata <- FetchData(sce, c("sumgroup", "celltype"))
cell_counts <- metadata %>% dplyr::count(sumgroup, celltype)
total_cells_by_celltype <- cell_counts %>% group_by(celltype) %>% summarise(total = sum(n))
total_cells <- cell_counts %>% group_by(sumgroup) %>% summarise(total = sum(n))
cell_counts <- cell_counts %>% left_join(total_cells, by = "sumgroup")
cell_counts <- cell_counts %>% mutate(percentage = n / total * 100)
library(ggsci)
mycolors = c(pal_d3("category20")(25),
             pal_d3("category20b")(25),
             pal_d3("category20c")(25),
             pal_d3("category20")(20))
mycolors = c("#9ab882","#584f8a","#b02c3e","#d9792b","#C8E3C1","#A4C9DE","#F6CBDE","#A05528","#9bbaca","#b6acc2","#387091")
sce <- RunPCA(sce, verbose = FALSE)

pc.num=1:15

sce <- sce  %>%
  #RunUMAP(reduction = "harmony", dims = pc.num,min.dist = 0.8) %>%
  RunTSNE(reduction = "harmony", dims = pc.num)
DimPlot(sce, reduction = "tsne",label = T,
          raster=FALSE, group.by = "celltype",pt.size = 0.05,
          cols = mycolors)+ scale_colour_manual(values = mycolors)
fig1a<-CellDimPlot(srt = sce,group.by =c("celltype"),
            reduction ='tsne',theme_use ="theme_blank",)
ggsave('results/fig1a.pdf',fig1a,height = 6,width = 6.3)

#b
ROIE <- function(crosstab, filter = NULL){
  ## Calculate the Ro/e value from the given crosstab
  ##
  ## Args:
  #' @crosstab: the contingency table of given distribution
  ##
  ## Return:
  ## The Ro/e matrix 
  if(is.null(filter)){filter = 10}
  rowsum.matrix <- matrix(0, nrow = nrow(crosstab), ncol = ncol(crosstab))
  rowsum.matrix[,1] <- rowSums(crosstab)
  rowsum.matrix[rowsum.matrix <= filter] <- 0
  colsum.matrix <- matrix(0, nrow = ncol(crosstab), ncol = ncol(crosstab))
  colsum.matrix[1,] <- colSums(crosstab)
  colsum.matrix[colsum.matrix <= filter] <- 0
  allsum <- sum(crosstab)
  roie <- divMatrix(crosstab, rowsum.matrix %*% colsum.matrix / allsum)
  row.names(roie) <- row.names(crosstab)
  colnames(roie) <- colnames(crosstab)
  roie <- roie[rowSums(roie)!=0,]
  return(roie)
}

divMatrix <- function(m1, m2){
  ## Divide each element in turn in two same dimension matrixes
  ##
  ## Args:
  #' @m1: the first matrix
  #' @m2: the second matrix
  ##
  ## Returns:
  ## a matrix with the same dimension, row names and column names as m1. 
  ## result[i,j] = m1[i,j] / m2[i,j]
  dim_m1 <- dim(m1)
  dim_m2 <- dim(m2)
  if( sum(dim_m1 == dim_m2) == 2 ){
    div.result <- matrix( rep(0,dim_m1[1] * dim_m1[2]) , nrow = dim_m1[1] )
    row.names(div.result) <- row.names(m1)
    colnames(div.result) <- colnames(m1)
    for(i in 1:dim_m1[1]){
      for(j in 1:dim_m1[2]){
        if(m2[i,j] == 0){
          div.result[i,j] <- 0
        }else{
          div.result[i,j] <- m1[i,j] / m2[i,j]
        }
      }
    }   
    return(div.result)
  }
  else{
    warning("The dimensions of m1 and m2 are different")
  }
}

ROIE_plot <- function(ROIE_table, max = 3, color = 1, type = 1) {
  if (type == 1) {
    # Melt the ROIE table
    ROIE_table <- melt(ROIE_table)
    ROIE_table$text <- round(ROIE_table$value, 2)
    ROIE_table$value[ROIE_table$value > max] <- max
    
    # Define color palettes based on the color parameter
    if (color == 1) {
      colors <- colorRampPalette(rev(brewer.pal(9, "RdYlBu")))(100)
    } else if (color == 2) {
      colors <- colorRampPalette(rev(brewer.pal(9, "YlOrRd")))(100)
    } else if (color == 3) {
      #colors <- colorRampPalette(c("#3783c4", "#8daddb", "#fefdfd", "#ed8171", "#c7252c"))(100)
      colors <- colorRampPalette(c("#fcfbfd", "#bcbddc", "#6a51a3"))(100)
      
    } else {
      stop("Invalid color option. Choose 1, 2, or 3.")
    }
    
    # Create the plot
    p <- ggplot(data = ROIE_table, aes(Var2, Var1, fill = value)) +
      geom_tile() + 
      scale_fill_gradientn(name = "Ro/e", colours = colors, na.value = "lightgrey") +
      geom_text(aes(label = text)) +
      labs(x = "", y = "") +
      theme_cowplot(font_size = 12) +
      theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), 
            axis.line = element_blank(), 
            axis.ticks = element_blank()) +
      guides(fill = guide_colourbar(barwidth = 1, barheight = 10))
    
    return(p)
  } else if (type == 2) {
    # Melt the ROIE table
    ROIE_table <- melt(ROIE_table)
    ROIE_table$value[ROIE_table$value > 9] <- 9
    
    # Convert to matrix
    plot.data <- acast(ROIE_table, Var1 ~ Var2, value.var = "value")
    
    # Define colors for cell_fun
    cols <- setNames(object = c("#FEE6CE", "#FDC08C", "#F5904B", "#E6550D"),
                     nm = c("1", "5", "7",">7"))
    
    # Custom cell function
    cell_fun <- function(j, i, x, y, width, height, fill) {
      value <- plot.data[i, j]
      if (value < as.numeric(names(cols)[1])) {
        grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = cols[1], fill = cols[1]))
        grid.text("\u00B1", x = x, y = y)
      } else if (value < as.numeric(names(cols)[2])) {
        grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = cols[2], fill = cols[2]))
        grid.text("+", x = x, y = y)
      } else if (value < as.numeric(names(cols)[3])) {
        grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = cols[3], fill = cols[3]))
        grid.text("++", x = x, y = y)
      } else {
        grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = cols[4], fill = cols[4]))
        grid.text("+++", x = x, y = y)
      }
    } 
    # Generate heatmap
    hm <- Heatmap(plot.data, cell_fun = cell_fun,
                  cluster_rows = FALSE, cluster_columns = FALSE,
                  width = unit(6, "cm"), height = unit(3, "cm"), 
                  show_heatmap_legend = FALSE)
    
    # Generate legend
    lgd <- Legend(labels = names(cols), title = expression(R[o/e]), legend_gp = gpar(fill = cols))
    
    # Draw heatmap and legend
    draw(hm, annotation_legend_list = list(lgd))
    
  } else if (type == 3) {
    # Melt the ROIE table
    ROIE_table <- melt(ROIE_table)
    ROIE_table$value[ROIE_table$value > max] <- max
    
    # Convert to matrix
    plot.data <- acast(ROIE_table, Var1 ~ Var2, value.var = "value")
    
    # Define colors for cell_fun
    cols <- setNames(object = c("#FEE6CE", "#FDC08C", "#F5904B", "#E6550D"),
                     nm = c("1", "2", "3", ">3"))
    
    # Custom cell function
    cell_fun <- function(j, i, x, y, width, height, fill) {
      value <- plot.data[i, j]
      if (value < as.numeric(names(cols)[1])) {
        grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = cols[1], fill = cols[1]))
        grid.text("\u00B1", x = x, y = y)
      } else if (value < as.numeric(names(cols)[2])) {
        grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = cols[2], fill = cols[2]))
        grid.text("+", x = x, y = y)
      } else if (value < as.numeric(names(cols)[3])) {
        grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = cols[3], fill = cols[3]))
        grid.text("++", x = x, y = y)
      } else {
        grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = cols[4], fill = cols[4]))
        grid.text("+++", x = x, y = y)
      }
    } 
    
    # Generate heatmap
    hm <- Heatmap(plot.data, cell_fun = cell_fun,
                  cluster_rows = FALSE, cluster_columns = FALSE,
                  width = unit(10, "cm"), height = unit(3, "cm"), 
                  show_heatmap_legend = FALSE)
    
    # Generate legend
    lgd <- Legend(labels = names(cols), title = expression(R[o/e]), legend_gp = gpar(fill = cols))
    
    # Draw heatmap and legend
    draw(hm, annotation_legend_list = list(lgd))
  } else {
    stop("Invalid type option. Choose 1 or 2.")
  }
}

library(reshape2)
library(cowplot )
library(RColorBrewer)
plot.data<- ROIE(t(table(sce$celltype, sce$Class)))
#plot.data<- ROIE((table(scRNAdata$seurat_clusters, scRNAdata$Group2)))
p <- ROIE_plot(plot.data, max = 3, color = 3, type = 1)+coord_flip()
ggsave('results/fig1b.pdf',p,height = 6,width = 5)
#
sce  <- qread("Mph.qs")
sce <- sce  %>%
  RunTSNE(reduction = "harmony", dims = pc.num)
mycolors=c("#bdd7e7", "#3182bd","#bae4b3","#31a354","#9e9ac8","#6a51a3")

table(sce$myetype)
sce$celltype=sce$myetype
sce$celltype=gsub('FCER1A_Mph','FCER1A_Pre_Mye',sce$celltype)
sce$celltype=gsub('SEPP1_Mph','LYVE1_Mph',sce$celltype)
sce$celltype=gsub('TIMP1_Mph','IL1B_Mono',sce$celltype)
sce$celltype=gsub('TIMP13_Mph','HSPA6_Mono',sce$celltype)

fig1c<-CellDimPlot(srt = sce,group.by =c("celltype"),palcolor = mycolors,pt.size = 0.8,
                   reduction ='tsne',theme_use ="theme_blank")
fig1c
CellDimPlot(srt = sce,group.by =c("celltype"),palcolor = mycolors,pt.size = 0.8,
            reduction ='umap',theme_use ="theme_blank")
ggsave('results/fig1c.pdf',fig1c,height = 6,width = 6.3)

library(SCpubr)
# tSNE分群图，和你这张图一样
cell_types <- unique(sce$celltype)
cell_types

# 1. 准备和细胞类型数量匹配的颜色，给颜色命名
mycolors <- c(
  "APOE_Mph" = "#bdd7e7",
  "HSPA6_Mono" = "#3182bd",
  "SPP1_Mph" = "#bae4b3",
  "IL1B_Mono" = "#31a354",
  "FCER1A_Pre_Mye" = "#9e9ac8",
  "LYVE1_Mph" = "#6a51a3"
)

fig1c <- do_DimPlot(sce, reduction = "tsne", group.by = "celltype",
                colors.use = mycolors, label = TRUE)
fig1c
ggsave('results/fig1c_2.pdf',fig1c,height = 6,width = 6.3)

library(slingshot)
table(sce$celltype)
sce$celltype=as.character(sce$celltype)

# 运行lingshot，指定colData里的分组、降维名称
sce <- RunSlingshot(srt = sce, group.by = "celltype",
                    reduction = "tsne",start = c('FCER1A_Pre_Mye'),show_plot = FALSE)
FeatureDimPlot(sce, features = paste0("Lineage", 1:2), reduction = "tsne", theme_use = "theme_blank")
library(scplotter)
scplotter::CellDimPlot(sce, group.by = "celltype", reduction = "tsne", lineages = paste0("Lineage",1:2), lineages_span = 0.1)

fig1f<-scplotter::CellDimPlot(
  sce,
  reduction = "tsne",
  group_by = "celltype",
  #palette = NULL,
  palcolor = mycolors,
  lineages = paste0("Lineage", 1:2),
  lineages_span = 0.1,
  pt_size = 0.7
)
ggsave('results/fig1f.pdf',fig1f,height = 5,width = 6)
#
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)

# 基因列表
genes <- c("CCR2","S100A8","S100A9")

# 细胞配色，和你tSNE图保持一致
mycolors <- c(
  "APOE_Mph" = "#bdd7e7",
  "HSPA6_Mono" = "#3182bd",
  "SPP1_Mph" = "#bae4b3",
  "IL1B_Mono" = "#31a354",
  "FCER1A_Pre_Mye" = "#9e9ac8",
  "LYVE1_Mph" = "#6a51a3"
)
# 三条轨迹线配色，和tSNE上的轨迹颜色统一
lineage_color <- c(
  "Lineage1" = "#20a080",
  "Lineage2" = "#7058a8"
)

# 提取表达+meta
expr_mat <- GetAssayData(sce, assay = "RNA", layer = "data")[genes, ] %>% as.matrix()
meta_df <- sce@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  select(cell, celltype, Lineage1, Lineage2)

# 长表，3条分支
plot_df <- meta_df %>%
  pivot_longer(
    cols = c(Lineage1, Lineage2),
    names_to = "lineage",
    values_to = "pseudotime"
  ) %>%
  filter(!is.na(pseudotime))

# 合并基因表达
for(g in genes){
  plot_df[[g]] <- expr_mat[g, plot_df$cell]
}

# 绘图函数
plot_gene_trend <- function(gene_name){
  p_main <- ggplot(plot_df, aes(x = pseudotime)) +
    geom_point(aes(y = .data[[gene_name]], color = celltype), alpha = 0.6, size = 0.7) +
    geom_smooth(aes(y = .data[[gene_name]], group = lineage, color = lineage),
                method = "loess", span = 0.4, se = TRUE, linewidth = 2) +
    scale_color_manual(values = c(mycolors, lineage_color), breaks = names(lineage_color)) +
    labs(x = "Pseudotime", y = "Log-normalized expression", title = gene_name) +
    theme_bw() +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, size = 14),
      panel.grid = element_blank()
    )
  
  # 底部细胞类型条带
  p_bar <- ggplot(plot_df, aes(x = pseudotime, y = 1, fill = celltype)) +
    geom_tile() +
    scale_fill_manual(values = mycolors) +
    theme_void() +
    theme(legend.position = "none")
  
  p <- p_main / p_bar + plot_layout(heights = c(9, 1))
  return(p)
}

plist <- lapply(genes, plot_gene_trend)
fig1g <- wrap_plots(plist, nrow = 1)
fig1g
ggsave("results/fig1g.pdf", fig1g, width = 10, height = 4)
#
library(Scissor)
library(Seurat)
library(preprocessCore)
library(qs)
#library(scAB)

sc_dataset = sce
set.seed(123)

cells.use <- sample(
  colnames(sce),
  size = round(ncol(sce) / 2)
)

sc_dataset <- sce[, cells.use]

# 重新计算邻居图
sc_dataset <- FindNeighbors(
  sc_dataset,
  assay = "RNA",
  reduction = "pca"
)


matrix <- read.csv("tumor_matrix.csv",row.names = 1,check.names = FALSE)
clinic <- read.csv("Clinic.csv",row.names = 1)
clinic <- clinic[rownames(clinic) %in% colnames(matrix),]

# matrix <- matrix[, colnames(matrix) %in% rownames(clinic)]
# write.csv(matrix,file = "tumor_matrix.csv")

bulk_dataset = matrix


phenotype = clinic
colnames(phenotype)=c("time","status")
phenotype$time <- as.numeric(phenotype$time)  
phenotype$status <- as.numeric(phenotype$status)  
bulk_dataset <- bulk_dataset[, colSums(is.na(bulk_dataset)) == 0]  

bulk_dataset[] <- lapply(bulk_dataset, function(x) as.numeric(as.character(x)))  
if(T){
  start_time1 <- Sys.time()
  
  # devtools::install_github('sunduanchen/Scissor')
  library(Seurat)
  library(Scissor)
  infos1 <- Scissor(as.matrix(bulk_dataset), 
                    sc_dataset, phenotype, alpha = 0.001, 
                    family = "cox", 
                    Save_file = './Scissor_survival.RData')
  
  end_time1 <- Sys.time()
  execution_time1 <- end_time1 - start_time1
  print(execution_time1)
}

names(infos1)
length(infos1$Scissor_pos)
infos1$Scissor_pos[1:4]
length(infos1$Scissor_neg)

Scissor_select <- rep(0, ncol(sc_dataset))
names(Scissor_select) <- colnames(sc_dataset)
Scissor_select[infos1$Scissor_pos] <- "Scissor+"
Scissor_select[infos1$Scissor_neg] <- "Scissor-"
Scissor_select[Scissor_select==0]<-'BG'
sc_dataset <- AddMetaData(sc_dataset, metadata = Scissor_select, col.name = "scissor")

mycolors=c("#bdd7e7", "#3182bd","#bae4b3","#31a354","#9e9ac8","#6a51a3")
tsne_scissor <- DimPlot(sc_dataset, reduction = 'tsne', 
                        group.by = 'scissor',
                        cols = c('grey','indianred1','royalblue'), 
                        pt.size = 1.5, order = c("Scissor-","Scissor+"))
tsne_scissor
ggsave('results/fig1d.pdf',tsne_scissor,height = 5,width = 5.6)
table(sc_dataset$scissor,sc_dataset$celltype)

tb <- table(sc_dataset$celltype, sc_dataset$scissor)
tb
#
sce  <- qread("EMT.p.qs")
sce <- sce  %>%
  RunTSNE(reduction = "harmony", dims = 1:15) 
mycolors = c("#9ab882","#584f8a","#b02c3e","#d9792b","#C8E3C1","#A4C9DE","#F6CBDE","#A05528","#9bbaca","#b6acc2","#387091")
DimPlot(sce, reduction = "umap",label = F,
        raster=FALSE, group.by = "celltype",pt.size = 0.5,
        cols = mycolors)+ggtitle('')
fig2c<-CellDimPlot(srt = sce,group.by =c("celltype"),palcolor = mycolors,pt.size = 0.8,
                   reduction ='tsne',theme_use ="theme_blank")
fig2c
ggsave('results/fig2c.pdf',fig2c,height = 5,width = 5.3)
head(sce@meta.data)
load('af.RData')
af <- af  %>%
  RunTSNE(reduction = "harmony", dims = 1:15) 
fig2b<-DimPlot(af, reduction = "tsne",label = F,
               raster=FALSE, group.by = "Predict",pt.size = 0.05,
               cols = mycolors)+ scale_colour_manual(values = c('#387091',"#b02c3e"))
fig2b
fig2b=CellDimPlot(srt = af,group.by =c("Predict"),palcolor = c('#387091',"#b02c3e"),pt.size = 0.8,
            reduction ='tsne',theme_use ="theme_blank")
fig2b
ggsave('results/fig2b.pdf',fig2b,height = 5,width = 5.3)
