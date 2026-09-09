rm(list = ls())
###Cluster###
##RNA Consensus Cluster##
library(ConsensusClusterPlus)
rna_cc<- read.csv(file = "normalized-RNAseq.csv",row.names =1, sep = ",", stringsAsFactors = FALSE, check.names = FALSE)
meta_rna<- read.csv(file="rna_meta.csv",row.names =1, sep = ",", stringsAsFactors = FALSE, check.names = FALSE)
meta<- subset(meta_rna, tissue=="Tumor")
meta<- subset(meta, type !="Non-TC")
rna_cc<- rna_cc[,which(colnames(rna_cc)%in% meta$sample)]
rna_cc$zero_count = rowSums(rna_cc == 0)
rna_cc_50pct <- subset(rna_cc, zero_count<60)
rna_cc_50pct$sd= apply(rna_cc_50pct,1, sd, na.rm = TRUE)
rna_cc_50pct$mean=apply(rna_cc_50pct,1,mean, na.rm = TRUE)
rna_cc_50pct$mads=apply(rna_cc_50pct, 1, mad, na.rm = TRUE)##reduce dataset to the top 1,000 most variable genes, measured by median absolute deviation
rna_cc_50pct =rna_cc_50pct[rev(order(rna_cc_50pct$mads))[1:31016],]
rna_cc_matrix <- rna_cc_50pct[,-c(120:123)]
rna_cc_matrix <- as.matrix(rna_cc_matrix)
rna_cc_matrix = sweep(rna_cc_matrix, 1, apply(rna_cc_matrix,1,median, na.rm= T))##normalize by pearson correlation distance
rna_results <- ConsensusClusterPlus(rna_cc_matrix,maxK=10,reps=1000,pItem=0.8,pFeature=1,title="rna_consensus_cluster",
                                     clusterAlg="hc",distance="pearson",seed=123456,
                                     innerLinkage = "complete", finalLinkage = "complete", 
                                     corUse = "pairwise.complete.obs",
                                     plot="png",writeTable=TRUE)
rna_cc_t<- t(data.frame(rna_cc_50pct))
rna_cc_meta <- merge(rna_cc_t, as.data.frame(rna_results[[5]]["consensusClass"]),by.x ="row.names", by.y = "row.names")
names(rna_cc_meta)[names(rna_cc_meta) == "consensusClass"] = "consensusClassK5_rna"
rownames(rna_cc_meta) = rna_cc_meta$Row.names
rna_cc_meta <- rna_cc_meta[,-1]  
rna_cc_meta[1:5,1:5]
rna_cc_meta[115:119,31010:31017]
rna_cc_meta =rna_cc_meta[order(rna_cc_meta$consensusClassK5_rna)[1:119],]
rna_cc_hclust<- data.frame(rna_cc_meta[,-c(31017)])
rna_cc_hclust<- scale(rna_cc_hclust)

differential_expression = function(expression_in, condition1_samples_in, condition2_samples_in, accession_column = "Symbol", plot_title = "", plot_location = "output/main/") {
  condition1_v_condition2_results_table = data.frame(Accession = expression_in[, accession_column], stringsAsFactors = FALSE)
  condition1_v_condition2_results_table$condition1_log2_mean = apply(expression_in, 1, function(x) {
    mean(na.omit(as.numeric(x[condition1_samples_in])))
  })
  condition1_v_condition2_results_table$condition2_log2_mean = apply(expression_in, 1, function(x){
    mean(na.omit(as.numeric(x[condition2_samples_in])))
  })
  condition1_v_condition2_results_table$condition2_condition1_log2fc = condition1_v_condition2_results_table$condition2_log2_mean - condition1_v_condition2_results_table$condition1_log2_mean
  condition1_v_condition2_results_table$wilcoxon_p = apply(expression_in, 1, function(x) {
    tryCatch({wilcox.test(as.numeric(na.omit(x[condition1_samples_in])), as.numeric(na.omit(x[condition2_samples_in])))$p.value
    },error = function(e) {
      NA
    })
  })
  condition1_v_condition2_results_table$wilcoxon_padj = p.adjust(condition1_v_condition2_results_table$wilcoxon_p, method = "BH")
  condition1_v_condition2_results_table$volcano_colors = NA
  condition1_v_condition2_results_table$volcano_text = NA
  return(condition1_v_condition2_results_table)
}
cc1_samples = rownames(subset(rna_cc_meta, consensusClassK5_rna == 1))
notcc1_samples = rownames(subset(rna_cc_meta, consensusClassK5_rna != 1))
rna_s<- data.frame(rna_cc_50pct[,-c(120:123)])
rna_s$Symbol<- rownames(rna_s)
cc1_notcc1_de = differential_expression(expression_in = rna_s, condition1_samples_in = notcc1_samples, 
                                        condition2_samples_in = cc1_samples, plot_title = "cc1_vs_notcc1", 
                                        plot_location = "output/main/", accession_column = "Symbol")
cc1_de<- subset(cc1_notcc1_de, abs(condition2_condition1_log2fc)>1 & wilcoxon_padj<0.05)
cc1_de100 <- subset(cc1_de, subset = rank(-condition2_condition1_log2fc) <= 100)

cc2_samples = rownames(subset(rna_cc_meta, consensusClassK5_rna == 2))
notcc2_samples = rownames(subset(rna_cc_meta, consensusClassK5_rna != 2))
cc2_notcc2_de = differential_expression(expression_in = rna_s, condition1_samples_in = notcc2_samples, 
                                        condition2_samples_in = cc2_samples, plot_title = "cc2_vs_notcc2", 
                                        plot_location = "output/main/", accession_column = "Symbol")
cc2_de<- subset(cc2_notcc2_de, abs(condition2_condition1_log2fc)>1 & wilcoxon_padj<0.05)

cc3_samples = rownames(subset(rna_cc_meta, consensusClassK5_rna == 3))
notcc3_samples = rownames(subset(rna_cc_meta, consensusClassK5_rna != 3))
cc3_notcc3_de = differential_expression(expression_in = rna_s, condition1_samples_in = notcc3_samples, 
                                        condition2_samples_in = cc3_samples, plot_title = "cc3_vs_notcc3", 
                                        plot_location = "output/main/", accession_column = "Symbol")
cc3_de<- subset(cc3_notcc3_de, abs(condition2_condition1_log2fc)>1 & wilcoxon_padj<0.05)

cc4_samples = rownames(subset(rna_cc_meta, consensusClassK5_rna == 4))
notcc4_samples = rownames(subset(rna_cc_meta, consensusClassK5_rna != 4))
cc4_notcc4_de = differential_expression(expression_in = rna_s, condition1_samples_in = notcc4_samples, 
                                        condition2_samples_in = cc4_samples, plot_title = "cc4_vs_notcc4", 
                                        plot_location = "output/main/", accession_column = "Symbol")
cc4_de<- subset(cc4_notcc4_de, abs(condition2_condition1_log2fc)>1 & wilcoxon_p<0.05)

cc5_samples = rownames(subset(rna_cc_meta, consensusClassK5_rna == 5))
notcc5_samples = rownames(subset(rna_cc_meta, consensusClassK5_rna != 5))
cc5_notcc5_de = differential_expression(expression_in = rna_s, condition1_samples_in = notcc5_samples, 
                                        condition2_samples_in = cc5_samples, plot_title = "cc5_vs_notcc5", 
                                        plot_location = "output/main/", accession_column = "Symbol")
cc5_de<- subset(cc5_notcc5_de, abs(condition2_condition1_log2fc)>1 & wilcoxon_padj<0.05)
##
cc1_cc4_de = differential_expression(expression_in = rna_s, condition1_samples_in = cc1_samples,
                                     condition2_samples_in = cc4_samples, plot_title = "cc4_vs_cc1",
                                     plot_location = "output/main/", accession_column = "Symbol")
cc1_cc4_dee<- subset(cc1_cc4_de, abs(condition2_condition1_log2fc)>1 & wilcoxon_padj<0.05)
cc1_cc4_dee<-  cc1_cc4_dee[order(cc1_cc4_dee$condition2_condition1_log2fc, decreasing = TRUE), ]
cc1_cc4_de$sign <-ifelse(cc1_cc4_de$wilcoxon_padj <0.05 & abs(cc1_cc4_de$condition2_condition1_log2fc)>3, cc1_cc4_de$Accession, NA)
p<-ggplot(data=cc1_cc4_de, aes(x=condition2_condition1_log2fc, y =-log10(wilcoxon_padj))) +
  geom_point(data=subset(cc1_cc4_de,cc1_cc4_de$wilcoxon_padj >=0.05),aes(size=abs(condition2_condition1_log2fc)),alpha=0.8,color="grey")+
  geom_point(data=subset(cc1_cc4_de,abs(cc1_cc4_de$condition2_condition1_log2fc) <1),alpha=0.8,color="grey",aes(size=abs(wilcoxon_padj)))+
  geom_point(data=subset(cc1_cc4_de,cc1_cc4_de$wilcoxon_padj<0.05 & cc1_cc4_de$condition2_condition1_log2fc > 1), color="#bf812d",alpha=0.8,aes(size=abs(wilcoxon_padj))) +
  geom_point(data=subset(cc1_cc4_de,cc1_cc4_de$wilcoxon_padj<0.05 & cc1_cc4_de$condition2_condition1_log2fc < -1),color="#35978f",alpha=0.8,aes(size=abs(wilcoxon_padj))) +
  geom_point(data=subset(cc1_cc4_de,cc1_cc4_de$wilcoxon_padj<0.05 & cc1_cc4_de$condition2_condition1_log2fc < 1 &cc1_cc4_de$condition2_condition1_log2fc  >0), color="#f3e4cd",alpha=0.8,aes(size=abs(wilcoxon_padj))) +
  geom_point(data=subset(cc1_cc4_de,cc1_cc4_de$wilcoxon_padj<0.05 & cc1_cc4_de$condition2_condition1_log2fc  >-1 & cc1_cc4_de$condition2_condition1_log2fc < 0),color="#c3eae7",alpha=0.8,aes(size=abs(wilcoxon_padj))) +
  geom_hline(yintercept = -log10(0.05),lty=4,lwd=0.6,alpha=0.8)+
  geom_vline(xintercept = c(1,-1),lty=4,lwd=0.6,alpha=0.8)+
  theme_bw()+
  theme(panel.border = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),   
        axis.line = element_line(colour = "black"))+
  coord_cartesian(xlim=c(-4,4))+
  geom_label_repel(aes(label=sign), fontface = "bold", color="grey50",box.padding = unit(0.35, "lines"), point.padding = unit(0.5,"lines"),
                   segment.colour = "grey50")+
  labs(title = "CC4 vs CC1", x="log2 FoldChange", y="-log10(p.adj)")+
  theme(plot.title = element_text(hjust = 0.5)) 
ggsave("cc4vscc1_volcano.pdf", dpi = 600, height = 20, width = 20, units = "cm")
cc1_cc4_plot<- t(rna_cc_meta[,which(colnames(rna_cc_meta) %in% cc1_cc4_dee$Accession)])
cc1_cc4_plot_sorted <- cc1_cc4_plot[match(cc1_cc4_dee$Accession, rownames(cc1_cc4_plot)), ]
cc14_samples = rownames(rna_cc_meta)[rna_cc_meta$consensusClassK5_rna %in% c(1, 4)]
cc1_cc4_plot_sorted<- cc1_cc4_plot_sorted[,colnames(cc1_cc4_plot_sorted) %in% cc14_samples]

module_genes<- intersect(cc1_cc4_dee$Accession, TC_marker$Genename)
module_score <- colMeans(cc1_cc4_plot_sorted[module_genes, , drop = FALSE])

##plot
ccde<- merge(subset(cc1_de, subset = rank(-condition2_condition1_log2fc) <= 100), 
             subset(cc2_de, subset = rank(-condition2_condition1_log2fc) <= 100), by = "Accession",all=TRUE)
ccde<- merge(ccde, subset(cc3_de, subset = rank(-condition2_condition1_log2fc) <= 100), by = "Accession",all=TRUE)
ccde<- merge(ccde, subset(cc4_de, subset = rank(-condition2_condition1_log2fc) <= 100), by = "Accession",all=TRUE)
ccde<- merge(ccde, subset(cc5_de, subset = rank(-condition2_condition1_log2fc) <= 100), by = "Accession",all=TRUE)
rna_cc_plot<- rna_cc_meta[,which(colnames(rna_cc_meta) %in% ccde$Accession)]
ncol(rna_cc_plot)
nrow(rna_cc_plot)
rna_cc_plot<- scale(rna_cc_plot)
bk<- c(seq(-2,-0.1,by=0.01),seq(0,2,by=0.01))
colors = c(colorRampPalette(c("#0502fb", "white"))(length(bk)/2), colorRampPalette(c("white","#ea0913"))(length(bk)/2))
#anno_row = data.frame(sampleType = factor(rna_cc_meta$consensusClassK5_protein))
anno_rowr = data.frame(sampleType = rna_cc_meta$consensusClassK5_rna)
rownames(anno_rowr)=rownames(rna_cc_plot) 
rownames(meta)<- meta[,1]
anno_rowr<- merge(anno_rowr, meta, by="row.names")
rownames(anno_rowr)<- anno_rowr$Row.names
anno_rowr<- subset(anno_rowr, select=c(sampleType, type, Gender, Age))
colnames(anno_rowr)<- c("Transcriptomics_cc", "Group","Gender","Age")
anno_rowr$Transcriptomics_cc[anno_rowr$Transcriptomics_cc == 1] <- "T_cc1"
anno_rowr$Transcriptomics_cc[anno_rowr$Transcriptomics_cc == 2] <- "T_cc2"
anno_rowr$Transcriptomics_cc[anno_rowr$Transcriptomics_cc == 3] <- "T_cc3"
anno_rowr$Transcriptomics_cc[anno_rowr$Transcriptomics_cc == 4] <- "T_cc4"
anno_rowr$Transcriptomics_cc[anno_rowr$Transcriptomics_cc == 5] <- "T_cc5"
anno_rowr$Transcriptomics_cc <- factor(anno_rowr$Transcriptomics_cc, levels = c("T_cc1", "T_cc2", "T_cc3", "T_cc4", "T_cc5"))

ann_color= list(Group=c(A="#EDF8F0",B1="#7fb2d3",B2="#8dd3c9",B3="#ffb55f",TC="#fc7f71"),
                Gender=c(Male="#fbee62",Female="#d6eac8"), 
                Age=colorRampPalette(c("#FFF5EB","#80AD76", "#006400"))(100),
                Transcriptomics_cc = c(T_cc1 ="#f5dfb9", T_cc2 ="#f4cd8c", T_cc3 ="#e19764", T_cc4 ="#985a4b", T_cc5 ="#773124"))
pdf("Transcriptome_CC.pdf", width = 12, height = 8)
pheatmap(rna_cc_plot, scale = "none", color = colors, annotation_row = anno_rowr, annotation_colors = ann_color,
         fontsize = 8, show_rownames = F, main = "Transcriptomics_consensus_cluster", clustering_method = "complete", 
         cluster_rows = FALSE, show_colnames = F)
dev.off()
###散点图，cc4de vs cc1de
cc4vscc1<- merge(cc4_notcc4_de, cc1_notcc1_de, by="Accession")
colnames(cc4vscc1)
cc4vscc1<- subset(cc4vscc1, select=c(Accession, condition2_condition1_log2fc.x, wilcoxon_padj.x,
                                     condition2_condition1_log2fc.y, wilcoxon_padj.y))
colnames(cc4vscc1)<- c("Accession", "cc4_log2fc", "cc4_padj", "cc1_log2fc", "cc1_padj")
library(ggplot2)
library(dplyr)
df <- cc4vscc1 %>%
  mutate(
    # 点大小：取较小的 padj，防止 NA
    pval = pmin(cc4_padj, cc1_padj, na.rm = TRUE),
    size = -log10(pval),
    # 点颜色：两个log2FC的差
    diff = cc4_log2fc - cc1_log2fc
  )
p <- ggplot(df, aes(x = cc4_log2fc, y = cc1_log2fc)) +
  geom_point(aes(size = size, color = diff), alpha = 0.5) +
  scale_color_gradient2(low = "#335493", mid = "gray", high = "#B7410E", midpoint = 0) +
  scale_size_continuous(range = c(0.5, 3)) +
  theme_bw() +
  geom_vline(xintercept = c(1,-1), linetype = "dotted", color = "gray") +
  geom_hline(yintercept = c(1,-1), linetype = "dotted", color = "gray") +
  labs(
    x = "cc4 Log2FC",
    y = "cc1 Log2FC",
    color = "cc4-cc1",
    size = "-log10(p.adj)"
  )
print(p)
library(ggrepel)
test<- subset(cc4vscc1, cc1_log2fc< -3 & cc4_log2fc< -3 )
genes_to_label <- c("ADRA2C","AGTR1","CD36","FABP4","GREM2","HP","MFAP4","TIMP4","WNT11",
                    "AACSP1","GHRH","GREM1","DNTT","PRSS16","PSMB11","RAG2") # 需要标注的基因名
p + geom_text_repel(
  data = subset(df, Accession %in% genes_to_label),
  aes(label = Accession),
  size = 3,
  max.overlaps = 100
)
ggsave("cc4vscc1.pdf", dpi = 600, height = 6, width = 8, units = "in")
##Enrich
library(org.Hs.eg.db)
ego_cc1<- enrichGO(subset(cc1_de, subset = rank(-condition2_condition1_log2fc) <= 100)$Accession, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP")
ego_cc1<- simplify(ego_cc1)
head(ego_cc1)
library(msigdbr)
C2_GSEA<- msigdbr(species = "Homo sapiens", category = "C2") %>% dplyr::select(gs_name, gene_symbol) %>% as.data.frame()
GOBP_GSEA <- msigdbr(species = "Homo sapiens", collection = "C5",subcollection="BP")%>% dplyr::select(gs_name, db_gene_symbol) %>% as.data.frame()
H_GSEA = msigdbr(species = "Homo sapiens",collection = "H",) %>% dplyr::select(gs_name, gene_symbol) %>% as.data.frame()##hallmark genesets
cc1_de_list<- cc1_de$condition2_condition1_log2fc
names(cc1_de_list)<- cc1_de$Accession
cc1_de_list =  sort(cc1_de_list, decreasing = TRUE)
cc1_gsea<- GSEA(cc1_de_list, TERM2GENE = H_GSEA, pvalueCutoff = 0.05)
cc1_gsea_result<- data.frame(cc1_gsea)
head(cc1_gsea_result)
cc2_de_list<- cc2_de$condition2_condition1_log2fc
names(cc2_de_list)<- make.names(cc2_de$Accession,unique = TRUE)
cc2_de_list =  sort(cc2_de_list, decreasing = TRUE)
cc2_gsea<- GSEA(cc2_de_list, TERM2GENE = H_GSEA, pvalueCutoff = 0.05)
cc2_gsea_result<- data.frame(cc2_gsea)
head(cc2_gsea_result)
ego_cc2<- enrichGO(subset(cc2_de, subset = rank(-condition2_condition1_log2fc) <= 100)$Accession, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP")
ego_cc2<- simplify(ego_cc2)
head(ego_cc2)
cc3_de_list<- cc3_de$condition2_condition1_log2fc
names(cc3_de_list)<- make.names(cc3_de$Accession,unique = TRUE)
cc3_de_list =  sort(cc3_de_list, decreasing = TRUE)
cc3_gsea<- GSEA(cc3_de_list, TERM2GENE = H_GSEA, pvalueCutoff = 0.05)
cc3_gsea_result<- data.frame(cc3_gsea)
head(cc3_gsea_result)
ego_cc3<- enrichGO(subset(cc3_de, subset = rank(-condition2_condition1_log2fc) <= 100)$Accession, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP")
ego_cc3<- simplify(ego_cc3)
head(ego_cc3)
cc4_de_list<- cc4_de$condition2_condition1_log2fc
names(cc4_de_list)<- make.names(cc4_de$Accession,unique = TRUE)
cc4_de_list =  sort(cc4_de_list, decreasing = TRUE)
cc4_gsea<- GSEA(cc4_de_list, TERM2GENE = H_GSEA, pvalueCutoff = 0.05)
cc4_gsea_result<- data.frame(cc4_gsea)
ego_cc4<- enrichGO(subset(cc4_de, condition2_condition1_log2fc>0)$Accession, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP")
ego_cc4<- enrichGO(subset(cc4_de, subset = rank(-condition2_condition1_log2fc) <= 100)$Accession, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP")
ego_cc4<- simplify(ego_cc4)
head(ego_cc4)
cc5_de_list<- cc5_de$condition2_condition1_log2fc
names(cc5_de_list)<- make.names(cc5_de$Accession,unique = TRUE)
cc5_de_list =  sort(cc5_de_list, decreasing = TRUE)
cc5_gsea<- GSEA(cc5_de_list, TERM2GENE = GOBP_GSEA, pvalueCutoff = 0.05)
cc5_gsea_result<- data.frame(cc5_gsea)
ego_cc5<- enrichGO(subset(cc5_de, subset = rank(-condition2_condition1_log2fc) <= 100)$Accession, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP")
ego_cc5<- simplify(ego_cc5)
head(ego_cc5)

library(clusterProfiler)
T_ego_ccmerged<- merge_result(list(T_cc1=ego_cc1, T_cc2=ego_cc2, T_cc3=ego_cc3, T_cc4=ego_cc4, T_cc5=ego_cc5))
dotplot(T_ego_ccmerged, showCategory = 5)
ggsave("rna_ego_ccmerged.pdf", dpi = 600, height = 30, width = 20, units = "cm")
write.csv(data.frame(T_ego_ccmerged), file = "rnacc_go.csv")

gsea_merged<- merge_result(list(T_cc1=cc1_gsea, T_cc2=cc2_gsea, T_cc3=cc3_gsea, T_cc4=cc4_gsea,
                                T_cc5=cc5_gsea))
ccgsea<- data.frame(gsea_merged)
ccgsea$Description <- sub("^HALLMARK_", "", ccgsea$Description)
top_terms <- ccgsea %>%
  group_by(Cluster) %>%
  slice_min(order_by = p.adjust, n = 5) %>%  # 每组取 top 20
  ungroup()
# 为了保证 x 轴顺序好看
top_terms$Description <- factor(top_terms$Description,
                                levels = unique(top_terms$Description))
ggplot(top_terms, aes(x = Cluster, y = Description)) +
  geom_point(aes(size = -log10(p.adjust), color = NES)) +
  scale_color_gradient2(low = "#335493", mid = "gray", high = "#B7410E", midpoint = 0) +
  scale_size_continuous(range = c(1, 6)) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(
    x = "Cluster",
    y = "Pathway",
    color = "NES",
    size  = "-log10(FDR)"
  )
ggsave("rna_gsea_ccmerged.pdf", dpi = 600, height = 8, width =8, units = "in")
library(tidyr)
nes_mat <- ccgsea %>%
  select(Description, Cluster, NES) %>%
  pivot_wider(names_from = Cluster, values_from = NES)
# 把 Description 设成行名
nes_mat2 <- as.data.frame(nes_mat)
rownames(nes_mat2) <- nes_mat2$Description
nes_mat2$Description <- NULL
nes_mat2[is.na(nes_mat2)] <- 0
pdf("rna_gsea_heatmap.pdf", width = 12, height = 5)  # 设置输出文件名与图大小
pheatmap(t(nes_mat2),cluster_rows = FALSE,
         color = colorRampPalette(c("blue","white","red"))(50),
         clustering_distance_rows = "correlation",
         clustering_distance_cols = "correlation",
         main = "NES of pathways across groups",angle_col = 45)
dev.off()
save.image(file = "TET_rna_2025Nov.RData")
saveRDS(object = rna_cc_matrix, file = "train_expr.rds")
saveRDS(object = rna_cc_meta[,c("consensusClassK5_rna","ACTB")], file = "train_subtype.rds")


cc1_cc4_de_list<- cc1_cc4_dee$condition2_condition1_log2fc
names(cc1_cc4_de_list)<- make.names(cc1_cc4_dee$Accession,unique = TRUE)
cc1_cc4_de_list =  sort(cc1_cc4_de_list, decreasing = TRUE)
cc1_cc4_gsea<- GSEA(cc1_cc4_de_list, TERM2GENE = H_GSEA, pvalueCutoff = 0.05)
cc1_cc4_gseaBP<- GSEA(cc1_cc4_de_list, TERM2GENE = GOBP_GSEA, pvalueCutoff = 0.05)
cc1_cc4_gsea_result<- data.frame(cc1_cc4_gsea)
geneSetID<-sample(cc1_cc4_gsea_result$ID, size=5)
dotplot(cc1_cc4_gseaBP, showCategory=10, split=".sign")+facet_grid(~.sign)
#演示1-直接取前10term，修改下默认颜色
ks_plot_gsea(data = cc1_cc4_gseaBP,
             term = cc1_cc4_gseaBP@result$Description[1:5],
             labels_size=F,
             up_rankColor = '#C21B00',
             down_rankColor = "#2D8313")
library(GseaVis)
color<- colorRampPalette(c("#8075ad","#f5edf0","#f5da73","#ffb800"))(100)
ridgeplot(cc1_cc4_gseaBP, showCategory =20) +scale_fill_gradientn(colors = color,name ="p.adjust")+
  labs(title ="GSEA Ridgeplot")+theme(axis.text.y = element_text(size =8))+ 
  theme(axis.text.x = element_text(size =8))
ggsave("c4vsc1.pdf", dpi = 600, height = 20, width = 12, units = "cm")

##plot selected by LAH
library(data.table)
library(ggplot2)
library(reshape2)
library(ggthemes)
library(clusterProfiler)
f <- fread('rna_CC_GO.csv')
#paths <- f$Description[f$Cluster == 'cc1']
#paths <- c(paths, f$Description[f$Cluster == 'cc5'])
paths <- f$Description
f <- as.data.frame(f)
rownames(f) <- f$Description

subf <- f[paths, ]
subf[['gr']] <- sapply(subf$GeneRatio, function(x){
  s <- unlist(strsplit(x, '/'))
  as.numeric(s[1]) / as.numeric(s[2])
})
pathway_order <- rownames(subf)
library(stringr)
subf <- subf %>%
  mutate(Description = factor(Description, levels = rev(pathway_order))) 
ggplot(subf, aes(x = Cluster, y = Description)) +
  geom_point(aes(size = gr, color = p.adjust)) +
  scale_size(range = c(2, 8)) + 
  scale_color_gradient(low = "red", high = "blue") + 
  theme_few() +
  scale_y_discrete(labels=function(x) str_wrap(x, width=40))+
  labs(size = "Gene Ratio", color = "Adjusted p-value") +
  theme(axis.text.x = element_text( size = 15),
        axis.text.y = element_text( size = 10),
        axis.title = element_blank())
ggsave("rna_go_ccselected.png", dpi = 600, height = 30, width = 20, units = "cm")

#MOVICS
library(MOVICS)
load("TET_rna_2025Nov.RData")
prot.expr<- protein_limma1
mRNA.expr<- rna_cc_50pct
prot.expr<- prot.expr[,which(colnames(prot.expr) %in% colnames(mRNA.expr))]
mRNA.expr<- mRNA.expr[,which(colnames(mRNA.expr) %in% colnames(prot.expr))]
mRNA.expr<- data.frame(mRNA.expr[,match(colnames(mRNA.expr), colnames(prot.expr))])
# scenario 1: 处理缺失值
sum(is.na(prot.expr))
dim(prot.expr) # check data dimension
prot.expr_nonna <- getElites(dat       = prot.expr,
                       method    = "mad",
                       na.action = "impute", # 使用knn进行插补
                       elite.pct = 1)
dim(prot.expr_nonna$elite.dat)
prot.expr_nonna$elite.dat[1:3,1:3]# NA values have been imputed
mo.data<- list(mRNA.exp = mRNA.expr, prot.exp = prot.expr_nonna$elite.dat)
#确定最佳亚型数量——这一步很慢
optk.tets <- getClustNum(data        = mo.data, # 4种组学数据
                         is.binary   = c(F,F), #前3个不是二分类的，最后一个是
                         try.N.clust = 2:8, # 尝试亚型数量，从2到8
                         fig.name    = "CLUSTER NUMBER OF TETs")#保存的文件名

#根据单一算法分型
#根据贝叶斯方法进行分型
#perform iClusterBayes (may take a while)
iClusterBayes.res <- getiClusterBayes(data        = mo.data,
                                      N.clust     = 5,
                                      type        = c("gaussian","gaussian"),
                                      n.burnin    = 1800,
                                      n.draw      = 1200,
                                      prior.gamma = c(0.5, 0.5),
                                      sdev        = 0.05,
                                      thin        = 3)
#同时进行多种分型算法
#perform multi-omics integrative clustering with the rest of 9 algorithms
moic.res.list <- getMOIC(data        = mo.data,
                         methodslist = list("SNF", "PINSPlus", "NEMO", "COCA", "LRAcluster", "ConsensusClustering", "IntNMF", "CIMLR", "MoCluster"), # 9种算法
                         N.clust     = 5,
                         type        = c("gaussian", "gaussian"))
moic.res.list <- append(moic.res.list, list("iClusterBayes" = iClusterBayes.res))
# 保存下结果
save(moic.res.list, file = "TET_multi.rda")
#整合多种分型结果
load(file = "TET_multi.rda")
cmoic.tet <- getConsensusMOIC(moic.res.list = moic.res.list,
                               fig.name      = "CONSENSUS HEATMAP",
                               distance      = "euclidean",
                               linkage       = "average")

#查看分型质量
getSilhouette(sil      = cmoic.tet$sil, # a sil object returned by getConsensusMOIC()
              fig.path = getwd(),
              fig.name = "SILHOUETTE",
              height   = 5.5,
              width    = 5)
save.image(file="TET_multi.RData")
#多组学分型热图
load("TET_multi.RData")
# β值矩阵转换为M值矩阵
indata <- mo.data
# 对数据进行标准化
plotdata <- getStdiz(data       = indata,
                     halfwidth  = c(2,2), # no truncation for mutation
                     centerFlag = c(T,T), # no center for mutation
                     scaleFlag  = c(T,T)) # no scale for mutation
#每个组学选前10个分子进行标注
feat   <- iClusterBayes.res$feat.res
feat1  <- feat[which(feat$dataset == "mRNA.exp"),][1:1000,"feature"] 
plotdata$mRNA.exp<- plotdata$mRNA.exp[which(rownames(plotdata$mRNA.exp) %in% feat1),]
feat2  <- feat[which(feat$dataset == "prot.exp"),][1:1000,"feature"]
plotdata$prot.exp<- plotdata$prot.exp[which(rownames(plotdata$prot.exp) %in% feat2),]
anno1<- feat[which(feat$dataset == "mRNA.exp"),][1:10,"feature"] 
anno2<- feat[which(feat$dataset == "prot.exp"),][1:10,"feature"]
annRow <- list(anno1, anno2)
# 为每个组学的热图自定义颜色，不定义也可
mRNA.col   <- c("#00FF00", "#008000", "#000000", "#800000", "#FF0000")
prot.col <- c("#6699CC", "white"  , "#FF3C38")
col.list   <- list(mRNA.col, prot.col)
# comprehensive heatmap (may take a while)
getMoHeatmap(data          = plotdata,
             row.title     = c("mRNA","proteomics"),
             is.binary     = c(F,F),
             legend.name   = c("mRNA.FPKM","proteomics.LFQ"),
             clust.res     = iClusterBayes.res$clust.res, # cluster results
             clust.dend    = NULL, # no dendrogram
             show.rownames = c(F,F), # specify for each omics data
             show.colnames = FALSE, # show no sample names
             annRow        = annRow, # mark selected features
             color         = col.list,
             annCol        = NULL, # no annotation for samples
             annColors     = NULL, # no annotation color
             width         = 10, # width of each subheatmap
             height        = 5, # height of each subheatmap
             fig.name      = "COMPREHENSIVE HEATMAP OF ICLUSTERBAYES")
##COCA法的结果展示
# comprehensive heatmap (may take a while)
getMoHeatmap(data          = plotdata,
             row.title     = c("mRNA","proteomics"),
             is.binary     = c(F,F), # the 4th data is mutation which is binary
             legend.name   = c("mRNA.FPKM","proteomics.LFQ"),
             clust.res     = moic.res.list$COCA$clust.res, # cluster results
             clust.dend    = moic.res.list$COCA$clust.dend, # show dendrogram for samples
             color         = col.list,
             width         = 10, # width of each subheatmap
             height        = 5, # height of each subheatmap
             fig.name      = "COMPREHENSIVE HEATMAP OF COCA")
#增加临床信息
# extract PAM50, pathologic stage and age for sample annotation
annCol<- anno_rowr[which(rownames(anno_rowr) %in% colnames(plotdata$mRNA.exp)),]
annCol<- subset(annCol, select=-c(concensus_cluster_prot))
# generate corresponding colors for sample annotation
annColors= list(Group=c(B1="#7fb2d3",
                        B2="#8dd3c9",
                        B3="#ffb55f",
                        TET="#fc7f71", 
                        Others="#f1f1f1"),
                concensus_cluster_rna = c(cc1 ="#f5dfb9",
                                          cc2 ="#f4cd8c",
                                          cc3 ="#e19764",
                                          cc4 ="#985a4b",
                                          cc5 ="#773124"),
                Subtype = c(CS1 = "#009E73",
                            CS2 = "#D81B60",
                            CS3 = "#0072B2",
                            CS4 = "#9C6ADE",
                            CS5 = "#F2CF5B"))

# comprehensive heatmap (may take a while)
getMoHeatmap(data          = plotdata,
             row.title     = c("mRNA","proteomics"),
             is.binary     = c(F,F), # the 4th data is mutation which is binary
             legend.name   = c("mRNA.FPKM","proteomics.LFQ"),
             clust.res     = cmoic.tet$clust.res, # consensusMOIC results
             clust.dend    = NULL, # show no dendrogram for samples
             show.rownames = c(F,F), # specify for each omics data
             show.colnames = FALSE, # show no sample names
             show.row.dend = c(F,F), # show no dendrogram for features
             annRow        = NULL, # no selected features
             color         = col.list,
             annCol        = annCol, # annotation for samples
             annColors     = annColors, # annotation color
             width         = 10, # width of each subheatmap
             height        = 5, # height of each subheatmap
             fig.name      = "COMPREHENSIVE HEATMAP OF CONSENSUSMOIC")
# mutational frequency comparison
mut.brca <- compMut(moic.res     = cmoic.brca,
                    mut.matrix   = brca.tcga$mut.status, # 0/1矩阵
                    doWord       = TRUE, # 生成Word文档
                    doPlot       = TRUE, # draw OncoPrint
                    freq.cutoff  = 0.05, # 保留在至少5%的样本中突变的基因
                    p.adj.cutoff = 0.05, # 保留padj<0.05的基因
                    innerclust   = TRUE, # 在每个亚型中进行聚类
                    annCol       = annCol, # same annotation for heatmap
                    annColors    = annColors, # same annotation color for heatmap
                    width        = 6, 
                    height       = 2,
                    fig.name     = "ONCOPRINT FOR SIGNIFICANT MUTATIONS",
                    tab.name     = "INDEPENDENT TEST BETWEEN SUBTYPE AND MUTATION")
# 差异分析,使用IntNMF结果
# run DEA with edgeR
runDEA(dea.method = "edger",
       expr       = mRNA.expr, # raw count data
       moic.res   = moic.res.list$IntNMF,
       prefix     = "TET") # prefix of figure name
# run DEA with DESeq2
runDEA(dea.method = "deseq2",
       expr       = mRNA.expr, # deseq2也需要count
       moic.res   = moic.res.list$IntNMF,
       prefix     = "TET")
# run DEA with limma
prot.exprr<- data.matrix(prot.expr_nonna$elite.dat)
runDEA(dea.method = "limma",
       expr       = mo.data$prot.exp, # normalized expression data
       moic.res   = moic.res.list$IntNMF, #或者cmoic.tet
       prefix     = "TET")
# choose edgeR result to identify subtype-specific up-regulated biomarkers
marker.up <- runMarker(moic.res      = moic.res.list$IntNMF,#cmoic.tet,
                       dea.method    = "edger", # name of DEA method
                       prefix        = "TET", # MUST be the same of argument in runDEA()
                       dat.path      = getwd(), # path of DEA files
                       res.path      = getwd(), # path to save marker files
                       p.cutoff      = 0.05, # p cutoff to identify significant DEGs
                       p.adj.cutoff  = 0.05, # padj cutoff to identify significant DEGs
                       dirct         = "up", # direction of dysregulation in expression
                       n.marker      = 100, # number of biomarkers for each subtype
                       doplot        = TRUE, # generate diagonal heatmap
                       norm.expr     = mRNA.expr, # use normalized expression as heatmap input
                       annCol        = annCol, # sample annotation in heatmap
                       annColors     = annColors, # colors for sample annotation
                       show_rownames = FALSE, # show no rownames (biomarker name)
                       fig.name      = "UPREGULATED BIOMARKER HEATMAP")
# choose limma result to identify subtype-specific up-regulated biomarkers
marker.up <- runMarker(moic.res      = moic.res.list$IntNMF,#cmoic.tet,
                       dea.method    = "limma", # name of DEA method
                       prefix        = "TET", # MUST be the same of argument in runDEA()
                       dat.path      = getwd(), # path of DEA files
                       res.path      = getwd(), # path to save marker files
                       p.cutoff      = 0.1, # p cutoff to identify significant DEGs
                       p.adj.cutoff  = 0.1, # padj cutoff to identify significant DEGs
                       dirct         = "up", # direction of dysregulation in expression
                       n.marker      = 10, # number of biomarkers for each subtype
                       doplot        = TRUE, # generate diagonal heatmap
                       norm.expr     = mRNA.expr, # use normalized expression as heatmap input
                       annCol        = annCol, # sample annotation in heatmap
                       annColors     = annColors, # colors for sample annotation
                       show_rownames = FALSE, # show no rownames (biomarker name)
                       fig.name      = "UPREGULATED BIOMARKER HEATMAP")
# check the upregulated biomarkers
head(marker.up$templates)
multi_up_markers<- marker.up$templates
multi_up_markers <- multi_up_markers[!grepl("^LINC", multi_up_markers$probe), ]
multi_cc1_up<- subset(multi_up_markers, class=="CS1")
multi_cc1_ego<- enrichGO(multi_cc1_up$probe, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP")
multi_cc2_up<- subset(multi_up_markers, class=="CS2")
multi_cc2_ego<- enrichGO(multi_cc2_up$probe, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP")
multi_cc3_up<- subset(multi_up_markers, class=="CS3")
multi_cc3_ego<- enrichGO(multi_cc3_up$probe, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP")
multi_cc4_up<- subset(multi_up_markers, class=="CS4")
multi_cc4_ego<- enrichGO(multi_cc4_up$probe, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP")
multi_cc5_up<- subset(multi_cc5_up, class=="CS5")
multi_cc5_ego<- enrichGO(multi_cc5_up$probe, OrgDb = "org.Hs.eg.db", 
                         keyType = "SYMBOL", ont = "BP", qvalueCutoff = 1)
ego_multiccmerged<- merge_result(list(cc1=multi_cc1_ego, cc2=multi_cc2_ego, 
                                      cc3=multi_cc3_ego, cc4=multi_cc4_ego, 
                                      cc5=multi_cc5_ego))
p<- dotplot(ego_multiccmerged, showCategory = 5)
ggsave("tet_multi_ego_ccmerged.png", dpi = 600, height = 30, width = 20, units = "cm")
write.csv(data.frame(ego_ccmerged), file = "rnacc_go.csv")

# choose limma result to identify subtype-specific down-regulated biomarkers
marker.dn <- runMarker(moic.res      = moic.res.list$IntNMF,
                       dea.method    = "limma",
                       prefix        = "TET",
                       dirct         = "down",
                       n.marker      = 50, # switch to 50
                       doplot        = TRUE,
                       norm.expr     = mo.data$prot.exp,
                       annCol        = annCol,
                       annColors     = annColors,
                       fig.name      = "DOWNREGULATED BIOMARKER HEATMAP")
# run GSEA to identify up-regulated GO pathways using results from edgeR
# MUST locate ABSOLUTE path of msigdb file
MSIGDB.FILE <- system.file("extdata", "c5.bp.v7.1.symbols.xls", package = "MOVICS", mustWork = TRUE)
gsea.up <- runGSEA(moic.res     = cmoic.tet,
                   dea.method   = "edger", # name of DEA method
                   prefix       = "TET", # MUST be the same of argument in runDEA()
                   dat.path     = getwd(), # path of DEA files
                   res.path     = getwd(), # path to save GSEA files
                   msigdb.path  = MSIGDB.FILE, # MUST be the ABSOLUTE path of msigdb file
                   norm.expr    = data.matrix(mRNA.expr),
                   dirct        = "up", # direction of dysregulation in pathway
                   p.cutoff     = 0.05, # p cutoff to identify significant pathways
                   p.adj.cutoff = 0.25, # padj cutoff to identify significant pathways
                   gsva.method  = "gsva", # method to calculate single sample enrichment score
                   norm.method  = "mean", # normalization method to calculate subtype-specific enrichment score
                   fig.name     = "UPREGULATED PATHWAY HEATMAP")
print(gsea.up$gsea.list$CS1[1:6,3:6])
head(round(gsea.up$grouped.es,3))
## GSVA
# MUST locate ABSOLUTE path of gene set file
GSET.FILE <- 
  system.file("extdata", "gene sets of interest.gmt", package = "MOVICS", mustWork = TRUE)
# run GSVA to estimate single sample enrichment score based on given gene set of interest
gsva.res <- 
  runGSVA(moic.res      = cmoic.tet,
          norm.expr     = mRNA.expr,
          gset.gmt.path = GSET.FILE, # ABSOLUTE path of gene set file
          gsva.method   = "gsva", # method to calculate single sample enrichment score
          annCol        = annCol,
          annColors     = annColors,
          fig.path      = getwd(),
          fig.name      = "GENE SETS OF INTEREST HEATMAP",
          height        = 5,
          width         = 8)
# run NTP in Yau cohort by using up-regulated biomarkers
yau.ntp.pred <- runNTP(expr       = brca.yau$mRNA.expr,
                       templates  = marker.up$templates, # the template has been already prepared in runMarker()
                       scaleFlag  = TRUE, # scale input data (by default)
                       centerFlag = TRUE, # center input data (by default)
                       doPlot     = TRUE, # to generate heatmap
                       fig.name   = "NTP HEATMAP FOR YAU") 
##Co
