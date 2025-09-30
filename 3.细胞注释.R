rm(list = ls()) 
suppressMessages(library(Seurat))
library(BiocManager)
library(limma)
library(dplyr)
library(ggplot2)
library("openxlsx")
####读取数据####
sce=readRDS("scRNA_clean.rds")
####细胞注释####
#####################查看数据#######################
head(sce)
p1 = DimPlot(sce,group.by ='orig.ident',reduction = "umap",raster=F);p1
p2 = DimPlot(sce,group.by ='group',reduction = "umap",raster=F);p2
pdf('../results/UMAP_sample.pdf',width = 12,height = 6)
p1+p2
dev.off()
table(sce$orig.ident,sce$seurat_clusters)
####找群####
DefaultAssay(sce) <- "RNA"
sce <- FindClusters(sce, resolution = 0.2)
p3=DimPlot(sce, reduction = "umap", label=T)
p3

pdf('../results/seurat_clusters_0.2.pdf',width = 5,height = 4)
p3
dev.off()
#####################细胞标志物#####################
DefaultAssay(sce) <- "RNA"
################### neurons################### 
neuron =c("Syt1","Snap25",'Grin1')
DotPlot(sce, features = neuron)
########  0 2 3 4 6 7 8 9 13 15? 16? 18? 19 21 22? 25 26? 
####Excitatory neurons####

Excitatory =c("Slc17a7","Camk2a","Lmo4",'Rbfox3','Nrgn')
DotPlot(sce, features = Excitatory)
######## 0 2 3 4 7 8 9 15 16 19 21 22 25

###################Inhibitory neurons
Inhibitory=c("Syt1","Gad1","Gad2")
DotPlot(sce, features = Inhibitory)
######### 13 6 群

###################Astrocytes 
Astrocytes=c("Aqp4","Gja1",'Gfap')
DotPlot(sce, features = Astrocytes)
#########1 10 17 群为群为 Astrocytes

###################Microglia 
Microglia =c("P2ry12","Tmem119",'Cd74','Csf1r','C3')
DotPlot(sce, features = Microglia )
#########12 16  群为 Microglia 

################### Oligodendrocyte 
Oligodendrocyte=c("Mbp","Mobp",'Plp1',"Mag","P2ry12")
DotPlot(sce, features = Oligodendrocyte)
#########5 15 17 20 群为Oligodendrocyte

################### Endothelial 
Endothelial=c("Flt1","Cldn5",'Pecam1')
DotPlot(sce, features = Endothelial)
#########24   

################### OPCs oligodendrocyte precursors cells
OPCs=c("Pdgfra","Cspg4")
DotPlot(sce, features = OPCs)
#########  23 

################### Ependymal cells
Ependymal=c("Slc6a20a","Slc16a12",'Slc22a8','Slco1a4','Paqr5')
DotPlot(sce, features = Ependymal)
#########  14 22

# ################### Cajal-Retzius cells
Cajal=c("Trp73","Reln",'Cacna2d2','Hs3st5','Ndnf')
DotPlot(sce, features = Cajal)
#########18

# ################### Fibroblast
Fibroblast=c("Col1a1","Col1a2",'Col5a1','Loxl1','Lum','Fbln1','Fbln2','Cd34','Pdgfra')
DotPlot(sce, features = Fibroblast)
#########11


####################每群特征基因####################
## 对每个类别细胞都找到自己的marker基因## 
sce.markers <- FindAllMarkers(object = sce, only.pos = TRUE, 
                              min.pct = 0.25, 
                              thresh.use = 0.25)

library(dplyr)
sce.markers %>% group_by(cluster) %>% top_n(2, avg_log2FC)
top10 <- sce.markers %>% group_by(cluster) %>% top_n(10, avg_log2FC)
top20 <- sce.markers %>% group_by(cluster) %>% top_n(20, avg_log2FC)
####################自动注释####################
library(SingleR)
library(Seurat)
library(celldex)
expdata <- GetAssayData(sce, layer ="data")
hpca.se <- celldex::MouseRNAseqData()
cell_singleR <- SingleR(test = expdata, ref = hpca.se, labels = hpca.se$label.main )
sce@meta.data$celltype_singleR <-cell_singleR$labels
DimPlot(sce, group.by = c("seurat_clusters", "celltype_singleR"),reduction = "umap")
table(sce$celltype_singleR,sce$seurat_clusters)

#存疑的 SingleR 和 手工注释
#11 Fibroblast    
#15 Oligodenrocyte 
#16 Microglia
#17 Oligodendrocyte

###############################最后确定###############################


## 0  Excitatory-      ## 1  Astrocytes-       ## 2  Excitatory-  ## 3  Excitatory-
## 4  Excitatory-      ## 5  Oligodendrocyte-  ## 6  Inhibitory-  ## 7  Excitatory-
## 8  Excitatory-      ## 9  Excitatory-       ## 10 Astrocytes-  ## 11 Fibroblast
## 12 Microglia-       ## 13 Inhibitory-       ## 14 Ependymal    ## 15 Oligodenrocyte?  
## 16 Microglia-       ## 17 Oligodendrocyte   ## 18 Cajal        ## 19 Excitatory-
## 20 Oligodendrocyte- ## 21 Excitatory-       ## 22 Ependymal    ## 23 OPCs
## 24 Endothelial-     ## 25 Excitatory-       ## 26 Excitatory-          


######################################################################
celltype=data.frame(ClusterID=0:26,celltype= '') 
#定义细胞亚群
celltype[celltype$ClusterID %in% c(0,2,3,4,7,8,9,19,21,25,26),2]='Excitatory_Neurons'  
celltype[celltype$ClusterID %in% c(1,10),2]='Astrocytes' 
celltype[celltype$ClusterID %in% c(5,15,17,20),2]="Oligodendrocytes" 
celltype[celltype$ClusterID %in% c(6,13),2]='Inhibitory_Neurons'  
celltype[celltype$ClusterID %in% c(11),2]='Fibroblasts'  
celltype[celltype$ClusterID %in% c(12,16),2]='Microglia'  
celltype[celltype$ClusterID %in% c(14,22),2]='Ependymocytes'
celltype[celltype$ClusterID %in% c(18),2]="Cajal-Retzius" 
celltype[celltype$ClusterID %in% c(23),2]='OPCs'
celltype[celltype$ClusterID %in% c(24),2]='Endo'
celltype
##注释##
scRNA=sce
scRNA@meta.data$celltype = "NA"
for(i in 1:nrow(celltype)){
  scRNA@meta.data[which(scRNA@meta.data$seurat_clusters== celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
table(scRNA@meta.data$celltype,scRNA$group)
table(scRNA@meta.data$celltype,scRNA$orig.ident)
dim(scRNA)
##个数及比例##
protal = as.data.frame(table(scRNA@meta.data$celltype))
protal$ratio = paste(round(protal$Freq/sum(protal$Freq)*100,1),'%',sep = '')
protal

###############################Marker可视化#############################
####选Marker####
Marker = c(
  "Syt1","Snap25",#neron
  "Slc17a7","Camk2a",#Excitatory
  "Gad1","Gad2",#inhibitory
  "Aqp4","Gja1",#Astrocytes
  "P2ry12","Tmem119",#Microglia 
  "Mbp","Mobp",# Oligodendrocyte 
  "Pdgfra","Cspg4",# OPCs 
  "Flt1",'Pecam1',# Endothelial 
  "Slc6a20a",'Paqr5',# Ependymocyte
  "Trp73","Reln",# Cajal-Retzius cells
  "Col1a1","Col1a2")# Fibroblast
####细胞类型排序####
scRNA$celltype =factor(scRNA$celltype,levels = c(
  'Excitatory_Neurons','Inhibitory_Neurons',
  'Astrocytes','Microglia','Oligodendrocytes','OPCs','Endo',
  'Ependymocytes','Cajal-Retzius','Fibroblasts'
))

####画图####
p <- DotPlot(scRNA, features = Marker,
             cluster.idents = F,
             dot.scale = 8,
             dot.min = 0.05,
             assay='RNA' ,group.by = 'celltype')+
  labs(x=NULL,y=NULL)+
  theme_bw()+
  theme(axis.text.x = element_text(face = 'bold',angle = 90,vjust = 0.5)) +
  theme(axis.text.y = element_text(face = 'bold')) +
  
  theme(panel.grid =element_blank())+theme(axis.title = element_blank())+
  scale_color_gradientn(values=seq(0,1,.2),
                        colours=c("#FFA541","#e9c46a","#B2DD8B","#34A02C"))
p

pdf('../results/Markers_dot.pdf',width = 8,height = 4)
p
dev.off()


###############################图谱可视化#############################
#定义函数
get_metadata<-function(obj, color){
  metadata<-obj@meta.data
  metadata$Cluster<-obj@active.ident
  metadata$UMAP1<-as.numeric(obj@reductions$umap@cell.embeddings[,1])
  metadata$UMAP2<-as.numeric(obj@reductions$umap@cell.embeddings[,2])
  color_df<-data.frame(Cluster=levels(obj), Colors=color)
  cellnames<-rownames(metadata)
  metadata$cells<-rownames(metadata)
  metadata<-merge(metadata, color_df, by='Cluster')
  rownames(metadata)<-metadata$cells
  metadata<-metadata[cellnames,]
}

table(Idents(scRNA))
Idents(scRNA)=scRNA$celltype
#颜色使用
col_use<-c("#34A02C",#Excitatory_Neurons 
           "#B2DD8B",#Inhibitory_Neurons         
           "#DC161A",#Astrocytes          
           "#C8B3D3",#Microglia 
           "#FFA541",#Oligodendrocytes               
           "#B45729",#OPCs                
           "#365BA7",#Endo      
           "#F9D4B1",#Ependymocytes
           "#ed6a5a",#Cajal-Retzius
           '#84A49E')#Fibroblasts
#获取UMAP对象#
umap<-get_metadata(scRNA, color = col_use)
#画图
p <- ggplot(umap,aes(x= UMAP1 , y = UMAP2 ,color = celltype)) +  
  geom_point(size =0.1, alpha =1)  +  
  labs(colour='Major cell type:')+
  scale_color_manual(values = col_use)+
  xlab('UMAP 1')+
  ylab('UMAP 2')+
  guides(color = guide_legend(override.aes = list(size=5)))+
  theme(panel.border = element_rect(fill=NA,color="black", size=1))+
  theme(title = element_text(size = 14,face = 'bold'),
    plot.title = element_text(hjust = 0.5),
    legend.text = element_text(size = 12),
    panel.background = element_blank(),panel.grid = element_blank())

p

#保存
pdf('../results/UMAP.pdf',width = 10,height = 8)
p
dev.off()
######################################################################
saveRDS(scRNA,'scRNA_annotate.rds')
