rm(list = ls()) 
suppressMessages(library(Seurat))
library(BiocManager)
library(data.table)
library(harmony)
library(Seurat)
library(DoubletFinder)
#####数据读取#####
Ctrl1 = Read10X(data.dir = '../raw_data/c1_the_left_side/')
Ctrl2 = Read10X(data.dir = '../raw_data/c6_the_left_side/')
Ctrl3 = Read10X(data.dir = '../raw_data/c8_the_left_side/')

meth1 = Read10X(data.dir = '../raw_data/m10_the_left_side/')
meth2 = Read10X(data.dir = '../raw_data/m6_the_left_side/')
meth3 = Read10X(data.dir = '../raw_data/m8_the_left_side/')


#####创建对象#####
meth1<-CreateSeuratObject(counts = meth1,
                         project = 'meth1',
                         min.cells = 3,
                         min.features = 500)
meth2<-CreateSeuratObject(counts = meth2,
                          project = 'meth2',
                          min.cells = 3,
                          min.features = 500)
meth3<-CreateSeuratObject(counts = meth3,
                          project = 'meth3',
                          min.cells = 3,
                          min.features = 500)
Ctrl1<-CreateSeuratObject(counts = Ctrl1,
                         project = 'Ctrl1',
                         min.cells = 3,
                         min.features = 500)
Ctrl2<-CreateSeuratObject(counts = Ctrl2,
                          project = 'Ctrl2',
                          min.cells = 3,
                          min.features = 500)
Ctrl3<-CreateSeuratObject(counts = Ctrl3,
                          project = 'Ctrl3',
                          min.cells = 3,
                          min.features = 500)

dim(meth1)
dim(meth2)
dim(meth3)
dim(Ctrl1)
dim(Ctrl2)
dim(Ctrl3)
#数据初步处理#
meth1[["group"]]="Meth"
meth2[["group"]]="Meth"
meth3[["group"]]="Meth"
Ctrl1[["group"]]="Con"
Ctrl2[["group"]]="Con"
Ctrl3[["group"]]="Con"
scRNAlist<-list(meth1,meth2,meth3,Ctrl1,Ctrl2,Ctrl3)
#######Seurat对象合并及预处理#####
for (i in 1:length(scRNAlist)) {
  scRNAlist[[i]] <- NormalizeData(scRNAlist[[i]])
  scRNAlist[[i]] <- FindVariableFeatures(scRNAlist[[i]], selection.method = "vst")
  scRNAlist[[i]]<- ScaleData(scRNAlist[[i]])
  scRNAlist[[i]]<- RunPCA(scRNAlist[[i]], features = VariableFeatures(object = scRNAlist[[i]]), npcs = 50)
  scRNAlist[[i]]<- FindNeighbors(scRNAlist[[i]], dims = 1:30)
  scRNAlist[[i]]<- FindClusters(scRNAlist[[i]], resolution = 0.5)
  scRNAlist[[i]]<- RunUMAP(scRNAlist[[i]], dims = 1:30)
  scRNAlist[[i]]<- RunTSNE(scRNAlist[[i]], dims = 1:30, perplexity=50)
  doublet_rate<-0.018+8.4e-06*ncol(scRNAlist[[i]])
  ndoublets<-doublet_rate*ncol(scRNAlist[[i]])
  scRNAlist[[i]]<-doubletFinder(scRNAlist[[i]],PCs = 1:30, nExp = ndoublets, pK = 0.09)
  scRNAlist[[i]]<-SetIdent(scRNAlist[[i]], value = paste0('DF.classifications_0.25_0.09_', ndoublets))
  scRNAlist[[i]]<-subset(scRNAlist[[i]], idents = 'Singlet')
}

###保存数据
save(scRNAlist,file = "data_prepare.Rdata")

