rm(list = ls()) 
suppressMessages(library(Seurat))
library(org.Hs.eg.db)
library(clusterProfiler)
library(BiocManager)
library(limma)
library(dplyr)
library(ggplot2)
library(stringr)
load("data_prepare.Rdata")
#####数据整合#####
##以VariableFeatures为基础寻找锚点
scRNA.anchors <- FindIntegrationAnchors(object.list = scRNAlist)
##利用锚点整合数据##
scRNA <- IntegrateData(anchorset = scRNA.anchors)

dim(scRNA)
table(scRNA@meta.data$orig.ident)
table(scRNA@meta.data$group)
##常规流程##
scRNA <- ScaleData(scRNA, features = VariableFeatures(scRNA))
scRNA <- RunPCA(scRNA, features = VariableFeatures(scRNA))
scRNA <- JackStraw(scRNA,reduction = "pca",dims = 30)
scRNA <- ScoreJackStraw(scRNA,dims = 1:30)
#### PCA拐点定量识别 ####
pct <- scRNA[["pca"]]@stdev / sum(scRNA[["pca"]]@stdev) * 100 ; cumu <- cumsum(pct)
pc.use <- min(which(cumu > 90& pct < 5)[1],
              sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1),
                   decreasing = T)[1] + 1)
####可视化量化识别的拐点 ####
ElbowPlot(scRNA)$data %>% ggplot() +
  geom_point(aes(x = dims,y = stdev)) +
  geom_vline(xintercept =  pc.use, color = "darkred")+
  theme_bw() + labs(title = "Elbow plot:quantitative approach")
#20个PC即可#
pc.num=1:30
DefaultAssay(scRNA) <- "integrated"
scRNA <- RunUMAP(scRNA, dims = pc.num)
scRNA <- FindNeighbors(scRNA, dims = pc.num) 
#循环筛选#
for (i in c(0.01,0.2, 0.3, 0.4, 0.5, 0.8, 1)) {
  scRNA <- FindClusters(scRNA, resolution = i)
  print(DimPlot(scRNA, reduction = "umap") + labs(title = paste0("resolution: ", i)))
}

########################==数据质控==#################################
sce <- scRNA  #以后的分析使用整合的数据进行
##切换数据集
DefaultAssay(scRNA) <- "RNA"

# ##计算线粒体/核糖体和红细胞基因比例
scRNA[["percent.mt"]] <- PercentageFeatureSet(scRNA, pattern = "^mt-")
scRNA[["percent.rb"]] <- PercentageFeatureSet(scRNA, pattern = "^Rp[sl]")
##设置质控标准
#因为是细胞核测序无线粒体和核糖体基因
minGene=500
maxGene=5000
pctMT=0.25
dim(scRNA)
head(scRNA)
#####
##数据质控
scRNA <- subset(scRNA, subset = nFeature_RNA > minGene 
                # & nFeature_RNA < maxGene
                & percent.mt < pctMT)
dim(scRNA)
########################==去除环境RNA==#################################
library(decontX)
##矩阵融合#
scRNA <- JoinLayers(scRNA)
counts <- scRNA@assays[["RNA"]]@layers[["counts"]]
decontX_results <- decontX(counts) 
scRNA$Contamination = decontX_results$contamination
# 可视化
library(ggplot2)
FeaturePlot(scRNA, 
            features = 'Contamination', 
            raster=FALSE       # 细胞过多时候需要加这个参数
) + 
  scale_color_viridis_c()+
  theme_bw()+
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank())+
  xlab('scVI_UMAP_1')+
  ylab('scVI_UMAP_2')
scRNA2 = scRNA[,scRNA$Contamination < 0.2]
dim(scRNA2)
##保存数据
saveRDS(scRNA,'scRNA_org.rds')
saveRDS(scRNA2,'scRNA_clean.rds')
