#0.1 mRNA/lncRNA处理####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/01_data/01_NN/lncRNA/")
library(dplyr)
library(tidyverse)
#featureCounts_result.txt文件最后1列添加基因长度length
exp1 <- read.table("featureCounts_result.txt",row.names = 1,header=T,check.names = F)
exp <- read.table("featureCounts_fixed_result.txt",row.names = 1,header=T,check.names = F)
exp$Length <- exp1$Length
group <- read.csv("../group.csv",row.names = 1,check.names = F)
#group <- arrange(group,desc(group))
#write.table(group,file="NN0105_group.txt",sep="\t",row.names=T,quote=F)
#mRNA筛选
library(edgeR)
count <- exp[,-ncol(exp)]
Gene <- read.table("D:/work/文件/工具/基因集/Ensembl_Gene_info.txt",sep="\t",row.names = 1,header=T)
table(Gene$Gene.type)
mRNA_info <- Gene %>% filter(`Gene.type` == "protein_coding")
table(mRNA_info$Gene.type)
mRNA_info <- mRNA_info[,c(2,3)];mRNA_info[mRNA_info == ""]<-NA;mRNA_info <- na.omit(mRNA_info)
colnames(mRNA_info)[1] <- "Symbol"
mRNA_info <- mRNA_info[!duplicated(mRNA_info$Symbol), ]
count <- count[rownames(count)%in%mRNA_info$Symbol,]

count <- count[rowSums(cpm(count) > 0.5 ) >= ncol(count)*0.5,] #cpm定义
count <- count[rowSums(count>0)>ncol(count)*0.8,]
#count <- count[rowSums(count>10)>ncol(count)*0.8,]
range(count)
count <- count[,rownames(group)]
write.table(count,file="mRNA_count.txt",sep="\t",row.names=T,quote=F)
write.csv(count,file="mRNA_count.csv",row.names=T,quote=F)

#lncRNA筛选
library(edgeR)
count_lnc <- exp[,-ncol(exp)]
# Gene <- read.table("D:/work/文件/工具/基因集/Ensembl_Gene_info.txt",sep="\t",row.names = 1,header=T)
# table(Gene$Gene.type)
# lnc_info <- Gene %>% filter(`Gene.type` == "lncRNA")
# table(lnc_info$Gene.type)
# lnc_info <- lnc_info[,c(2,3)];lnc_info[lnc_info == ""]<-NA;lnc_info <- na.omit(lnc_info)
# colnames(lnc_info)[1] <- "Symbol"
# lnc_info <- lnc_info[!duplicated(lnc_info$Symbol), ]
# count_lnc <- count_lnc[rownames(count_lnc)%in%lnc_info$Symbol,]
lnc_info <- read.csv("D:/work/文件/工具/gtf注释文件/GRCh37.87_lncRNA.csv",check.names = F)
lnc_info <- lnc_info[!duplicated(lnc_info$gene_name), ]
count_lnc <- count_lnc[rownames(count_lnc)%in%lnc_info$gene_name,]

#count_lnc <- count_lnc[rowSums(cpm(count_lnc) > 0.5 ) >= ncol(count_lnc)*0.5,] #cpm定义
count_lnc1 <- count_lnc[rowSums(count_lnc>0)>ncol(count_lnc)*0.8,]
#count_lnc <- count_lnc[rowSums(count_lnc>10)>ncol(count_lnc)*0.8,]
range(count_lnc)
count_lnc1 <- count_lnc1[,rownames(group)]
write.table(count_lnc1,file="lncRNA_count.txt",sep="\t",row.names=T,quote=F)
write.csv(count_lnc1,file="lncRNA_count.csv",row.names=T,quote=F)

#lncRNA筛选(hg38)
library(edgeR)
count_lnc <- exp[,-ncol(exp)]
Gene <- read.table("D:/work/文件/工具/基因集/Ensembl_Gene_info.txt",sep="\t",row.names = 1,header=T)
table(Gene$Gene.type)
lnc_info <- Gene %>% filter(`Gene.type` == "lncRNA")
table(lnc_info$Gene.type)
lnc_info <- lnc_info[,c(2,3)];lnc_info[lnc_info == ""]<-NA;lnc_info <- na.omit(lnc_info)
colnames(lnc_info)[1] <- "Symbol"
lnc_info <- lnc_info[!duplicated(lnc_info$Symbol), ]
count_lnc <- count_lnc[rownames(count_lnc)%in%lnc_info$Symbol,]
# lnc_info <- read.csv("D:/work/文件/工具/gtf注释文件/GRCh37.87_lncRNA.csv",check.names = F)
# lnc_info <- lnc_info[!duplicated(lnc_info$gene_name), ]
# count_lnc <- count_lnc[rownames(count_lnc)%in%lnc_info$gene_name,]

#count_lnc <- count_lnc[rowSums(cpm(count_lnc) > 0.5 ) >= ncol(count_lnc)*0.5,] #cpm定义
count_lnc1 <- count_lnc[rowSums(count_lnc>0)>ncol(count_lnc)*0.7,]
#count_lnc <- count_lnc[rowSums(count_lnc>10)>ncol(count_lnc)*0.8,]
range(count_lnc)
count_lnc1 <- count_lnc1[,rownames(group)]
write.table(count_lnc1,file="lncRNA_count_hg38.txt",sep="\t",row.names=T,quote=F)
write.csv(count_lnc1,file="lncRNA_count_hg38.csv",row.names=T,quote=F)


#Count转FPKM
count1 <- exp[,1:(dim(exp)[2]-1)]
gene_num <- dim(exp)[1]
sample_num <- dim(exp)[2]-2

i <- 1

repeat{
  mapped_reads <- sum(exp[1:gene_num,i])#计算每个样本的mapped reads数
  FPKM <- exp[1:gene_num,i]/(10^-9*mapped_reads*exp[1:gene_num,dim(exp)[2]])#计算FPKM值
  FPKM <- pmax(FPKM,0)#去掉矫正带来的负值
  count1 = data.frame(count1[1:gene_num,],FPKM)#添加到count表格后面i
  i <- i + 1
  
  if(i > sample_num+1){
    break
  }
}

FPKM <- count1[,-c(1:ncol(exp)-1)] #去掉前面的count值，保留后面的FPKM值
colnames(FPKM) <- colnames(exp[1:ncol(count)])
range(FPKM)
FPKM <- FPKM[,rownames(group)]
FPKM1 <- log2(FPKM+1)
range(FPKM1)
write.table(FPKM1,file="mRNA&lncRNA_FPKM.txt",sep="\t",row.names=T,quote=F)
write.csv(FPKM1,file="mRNA&lncRNA_FPKM.csv",row.names=T,quote=F)

save.image("../../../02_result/Rdata/00_NN_lncRNA_mRNA.Rdata")
load("../../../02_result/Rdata/00_NN_lncRNA_mRNA.Rdata")
#0.2 miRNA处理####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/01_data/01_NN/miRNA/")
library(dplyr)
library(tidyverse)
library(xlsx)
#featureCounts_result.txt文件最后1列添加基因长度length
exp <- read.table("mature_matrix.txt",row.names = 1,header=T,check.names = F)
group <- read.csv("../group.csv",row.names = 1,check.names = F)
colnames(exp)
exp <- exp%>%dplyr::select(-length,length)
exp <- exp[-nrow(exp),]
colnames(exp)[1:16] <- rownames(group)


library(edgeR)
count <- exp[,-ncol(exp)]

count <- count[rowSums(cpm(count) > 0.5 ) >= ncol(count)*0.5,] #cpm定义
count <- count[rowSums(count>0)>ncol(count)*0.8,]
#count <- count[rowSums(count>10)>ncol(count)*0.8,]
range(count)
count <- count[,rownames(group)]
write.table(count,file="miRNA_count.txt",sep="\t",row.names=T,quote=F)
write.csv(count,file="miRNA_count.csv",row.names=T,quote=F)


#Count转FPKM
count1 <- exp[,1:(dim(exp)[2]-1)]
gene_num <- dim(exp)[1]
sample_num <- dim(exp)[2]-2

i <- 1

repeat{
  mapped_reads <- sum(exp[1:gene_num,i])#计算每个样本的mapped reads数
  FPKM <- exp[1:gene_num,i]/(10^-9*mapped_reads*exp[1:gene_num,dim(exp)[2]])#计算FPKM值
  FPKM <- pmax(FPKM,0)#去掉矫正带来的负值
  count1 = data.frame(count1[1:gene_num,],FPKM)#添加到count表格后面i
  i <- i + 1
  
  if(i > sample_num+1){
    break
  }
}

FPKM <- count1[,-c(1:ncol(exp)-1)] #去掉前面的count值，保留后面的FPKM值
colnames(FPKM) <- colnames(exp[1:ncol(count)])
range(FPKM)
FPKM <- FPKM[,rownames(group)]
FPKM1 <- log2(FPKM+1)
range(FPKM1)
write.table(FPKM1,file="miRNA_FPKM.txt",sep="\t",row.names=T,quote=F)
write.csv(FPKM1,file="miRNA_FPKM.csv",row.names=T,quote=F)

save.image("../../../02_result/Rdata/00_NN_miRNA.Rdata")
#load("../../../02_result/Rdata/00_NN_lncRNA_mRNA.Rdata")
#0.3 circRNA处理####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/01_data/01_NN/circRNA/")
library(dplyr)
library(tidyverse)
#featureCounts_result.txt文件最后1列添加基因长度length
exp <- read.table("circRNA_matrix.txt",row.names = 1,header=T,check.names = F)
exp1 <- exp[,-ncol(exp)]
exp2 <- exp[,-(ncol(exp)-1)]
colnames(exp2)
exp1$circ <- rownames(exp1)
exp1 <- exp1%>%as.tibble()%>%separate_rows("tissues", sep = ",")
exp2 <- exp2%>%as.tibble()%>%separate_rows("tiss_counts", sep = ",")
exp3 <- cbind(exp1,exp2)%>%dplyr::select(circ,1,2,3,4,9)
colnames(exp3)
exp4 <- spread(exp3, key = tissues, value = tiss_counts)
exp4[is.na(exp4)] <- 0
exp4$Length <- exp4$End-exp4$Start
rownames(exp4) <- exp4[,1]
exp <- exp4[,-c(1:4)]
exp[,c(1:16)] <- as.numeric(unlist(exp[,c(1:16)]))
group <- read.csv("../group.csv",row.names = 1,check.names = F)
#group <- arrange(group,desc(group))
#write.table(group,file="NN0105_group.txt",sep="\t",row.names=T,quote=F)
library(edgeR)
count <- exp[,-ncol(exp)]

#count <- count[rowSums(cpm(count) > 0.5 ) >= ncol(count)*0.5,] #cpm定义
count <- count[rowSums(count>0)>ncol(count)*0.7,]
#count <- count[rowSums(count>10)>ncol(count)*0.8,]
range(count)
count <- count[,rownames(group)]
write.table(count,file="circRNA_count.txt",sep="\t",row.names=T,quote=F)
write.csv(count,file="circRNA_count.csv",row.names=T,quote=F)


#Count转FPKM
count1 <- exp[,1:(dim(exp)[2]-1)]
gene_num <- dim(exp)[1]
sample_num <- dim(exp)[2]-2

i <- 1

repeat{
  mapped_reads <- sum(exp[1:gene_num,i])#计算每个样本的mapped reads数
  FPKM <- exp[1:gene_num,i]/(10^-9*mapped_reads*exp[1:gene_num,dim(exp)[2]])#计算FPKM值
  FPKM <- pmax(FPKM,0)#去掉矫正带来的负值
  count1 = data.frame(count1[1:gene_num,],FPKM)#添加到count表格后面i
  i <- i + 1
  
  if(i > sample_num+1){
    break
  }
}

FPKM <- count1[,-c(1:ncol(exp)-1)] #去掉前面的count值，保留后面的FPKM值
colnames(FPKM) <- colnames(exp[1:ncol(count)])
range(FPKM)
FPKM <- FPKM[,rownames(group)]
FPKM1 <- log2(FPKM+1)
range(FPKM1)
write.table(FPKM1,file="circRNA_FPKM.txt",sep="\t",row.names=T,quote=F)
write.csv(FPKM1,file="circRNA_FPKM.csv",row.names=T,quote=F)

save.image("../../../02_result/Rdata/00_NN_circRNA.Rdata")
#load("../../../02_result/Rdata/00_NN_lncRNA_mRNA.Rdata")
#0.4 GSE27876处理####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/01_data/02_GSE27876/")
library(GEOquery)
library(dplyr)
library(tidyverse)
GSE27876 <- getGEO("GSE27876", destdir = ".", getGPL = F)
exp <- exprs(GSE27876[[1]]) %>% as.data.frame() # 表达矩阵
range(exp)
boxplot(exp)
phe <- pData(GSE27876[[1]]) %>% as.data.frame() # 表型信息
#ann <- as(featureData(GSE27876[[1]]), "data.frame") # 平台注释文件
#ann1 <- gpl_df %>% select(ID, Symbol) # ID & Symbol
ann <- read.csv("GPL6480-9577.txt",sep="\t",header=1,row.names = 1,check.names = F)
# ann1 <- ann %>% 
#   select(ID,gene_assignment) %>% 
#   filter(gene_assignment != "---") %>% 
#   separate(gene_assignment,c("drop","Symbol"),sep=" // ") %>% 
#   select(-drop)
#ann <- gpl%>%select("Gene Symbol")
# colnames(ann1)
# rownames(ann1) <- ann1[,1]
# ann1 <- na.omit(ann1)

#分组
#phe_group <- subset(phe_group,characteristics_ch1.1=="anxiety: no")
table(phe$`patient group:ch1`)
phe_group <- phe[,c(1,37)]
phe_group <- na.omit(phe_group)
phe_group <- phe_group%>%mutate(group=if_else(substr(phe_group$`disease state:ch1`,1,2)=="no","Control","asthma"))%>%dplyr::select(group)

#phe_group <- arrange(phe_group,desc(group))
table(phe_group$group)
write.csv(phe_group,file="GSE27876_group.csv",quote=F,row.names =T)

#匹配Symbol
exp1 <- exp[,rownames(phe_group)]
exp1 <- na.omit(exp1)
exp1 <- merge(ann,exp1,by="row.names")
exp1 <- exp1[,-1] 
exp1[exp1 == ""]<-NA
exp1 <- na.omit(exp1)
# exp1 <- exp1 %>% as_tibble() %>%
#   separate_rows("Gene Symbol", sep = " /// ")
colnames(exp1)[1] <- "Symbol"
data <- aggregate(.~Symbol,exp1,mean)#相同基因取平均
rownames(data) <- data[,1]
data <- data[,-1]
range(data)
data <- log2(data+1)
range(data)
# Gene <- read.table("D:/work/文件/工具/基因集/Ensembl_Gene_info.txt",sep="\t",row.names = 1,header=T)
# table(Gene$Gene.type)
# mRNA_info <- Gene %>% filter(`Gene.type` == "protein_coding")
# table(mRNA_info$Gene.type)
# mRNA_info <- mRNA_info[,c(2,3)];mRNA_info[mRNA_info == ""]<-NA;mRNA_info <- na.omit(mRNA_info)
# colnames(mRNA_info)[1] <- "Symbol"
# mRNA_info <- mRNA_info[!duplicated(mRNA_info$Symbol), ]
# write.csv(mRNA_info,"protein_coding_Gene.csv",row.names = T)
#data1 <- data[rownames(data)%in%mRNA_info$Symbol,]
#data1 <- log2(data+1)
#data1 <- data[rowSums(data>0)>ncol(data)*0.8,]
#data1 <- data1[rowMeans(data1)>4,]

write.table(data,file="GSE27876_symbol_matrix.txt",sep="\t",row.names=T,quote=F)
write.csv(data,file="GSE27876_symbol_matrix.csv",row.names=T,quote=F)
#GEO_exp <- read.csv("expression_GSE27876.csv",row.names = 1)
save.image(file = "../../02_result/Rdata/00_02_GSE27876.Rdata")
load("../../02_result/Rdata/00_02_GSE27876.Rdata")

#1.1 mRNA差异分析####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/01_DEG/")
dir.create("./mRNA")
library(DESeq2)
library(pheatmap)
library(ggplot2)
rm(list=ls())

count <- read.csv("../../01_data/01_NN/lncRNA/mRNA_count.csv",check.names = F,row.names = 1)
group <- read.csv("../../01_data/01_NN/group.csv",check.names = F,row.names = 1 )
table(group$group)
Control_num<-8
Case_num<-8
count <- count[,rownames(group)]
all(colnames(count) == rownames(group))
table(group$group)
group$group <- factor(group$group,levels = c("Control","MPP")) #定义组间对比，后/前
count <- round(count, digits = 0)
dds <-  DESeqDataSetFromMatrix(countData = count,colData = group,design = ~ group)
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
resultsNames(dds)
res <- results(dds)
result_mRNA = res
result_mRNA <- na.omit(result_mRNA)
result_mRNA <- as.data.frame(result_mRNA)
write.csv(result_mRNA,file="./mRNA/DEG_mRNA_information.csv",row.names = T,quote=F)
#result_mRNA <- read.csv("DEG_information.csv",row.names = 1,check.names = F)
#各种阈值筛选
#logFC1,padj0.05  13
diffSig_mRNA = result_mRNA[(result_mRNA$padj < 0.05 & (result_mRNA$log2FoldChange>1 | result_mRNA$log2FoldChange<(-1))),]
write.csv(diffSig_mRNA,file="./mRNA/diffSig_mRNA_FC1_padj0.05.csv",quote=F)
#logFC1,pvalue0.05  271
diffSig_mRNA = result_mRNA[(result_mRNA$pvalue < 0.05 & (result_mRNA$log2FoldChange>1 | result_mRNA$log2FoldChange<(-1))),]
write.csv(diffSig_mRNA,file="./mRNA/diffSig_mRNA_FC1_pvalue0.05.csv",quote=F)
#FC0.5_padj0.05  16
diffSig_mRNA = result_mRNA[(result_mRNA$padj < 0.05 & (result_mRNA$log2FoldChange>0.5 | result_mRNA$log2FoldChange<(-0.5))),]
write.csv(diffSig_mRNA,file="./mRNA/diffSig_mRNA_FC0.5_padj0.05.csv",quote=F)
#FC0.5_pvalue0.05  936
diffSig_mRNA = result_mRNA[(result_mRNA$pvalue < 0.05 & (result_mRNA$log2FoldChange>0.5 | result_mRNA$log2FoldChange<(-0.5))),]
write.csv(diffSig_mRNA,file="./mRNA/diffSig_mRNA_FC0.5_pvalue0.05.csv",quote=F)

logFoldChange <- 0.5
P.Value <- 0.05  
adj.P.Val <- 0.05
#result_mRNA <- read.table("DEG_PCa_information.txt",sep="\t",row.names = 1,header=T)
diffSig_mRNA = result_mRNA[(result_mRNA$pvalue < adj.P.Val & (result_mRNA$log2FoldChange>logFoldChange | result_mRNA$log2FoldChange<(-logFoldChange))),]
write.csv(diffSig_mRNA,file="diffSig_FC1_padj0.05.csv",row.names = T,quote=F)
up_mRNA = result_mRNA[(result_mRNA$pvalue < adj.P.Val & (result_mRNA$log2FoldChange>logFoldChange)),]
down_mRNA = result_mRNA[(result_mRNA$pvalue < adj.P.Val & result_mRNA$log2FoldChange<(-logFoldChange)),]

#火山图
library(ggsci)
library(ggrepel)
library(dplyr)
DEGs_file<-result_mRNA  #差异基因统计信息
DEGs_file$color <- ifelse(DEGs_file$pvalue <adj.P.Val & abs(DEGs_file$log2FoldChange)>= logFoldChange,
                          ifelse(DEGs_file$log2FoldChange> logFoldChange,'Up expression','Down expression'),'Non significant')
color <- c('Up expression' = "#FF7F00",'Non significant' = "gray",'Down expression' = "#91D1C2FF")
shape <- c('Up expression' = 24,'Non significant' = 4,'Down expression' = 25)
# top_de <- filter(DEGs_file,abs(log2FoldChange)>2)
diffSig_mRNA <- diffSig_mRNA[order(diffSig_mRNA$log2FoldChange),]
top_de <- rbind(subset(diffSig_mRNA)[1:5,], subset(diffSig_mRNA)[(nrow(diffSig_mRNA)-2):nrow(diffSig_mRNA),])
top_de$color <- ifelse(top_de$pvalue <adj.P.Val & abs(top_de$log2FoldChange)>= logFoldChange,
                       ifelse(top_de$log2FoldChange> logFoldChange,'Up expression','Down expression'),'Non significant')

pdf(file="mRNA/fig1-1A.DEG_volcano_symbol.pdf",width=10,height=8,onefile=FALSE)
p <- ggplot(DEGs_file, aes(log2FoldChange, -log10(pvalue), col = color,shape=color))+  
  geom_point(size=4)+
  theme_bw()+
  scale_shape_manual(values = shape)+
  scale_color_manual(values = color)+ 
  #ylim(c(-5,500))+
  labs(title="DEGs_volcano",x="log2(Fold Change)",y="-log10(Pvalue)")+
  geom_hline(yintercept = -log10(adj.P.Val), lty=4,col="grey",lwd=0.6)+  #lty：设置水平线的类型（直线，虚线），lwd“设置水平线宽度
  geom_vline(xintercept = c(-logFoldChange, logFoldChange), lty=4,col="grey",lwd=0.6)+
  theme(plot.margin=unit(rep(3,4),'lines'), #plot.margin:图片边缘添加一点空间。边距的顺序是上（top）、右（right）、下（bottom）、左（left）
        plot.title = element_text(size = 14, face =  "bold",hjust=0.5),
        text = element_text(size = 12),
        axis.title.x = element_text(face="bold",size=16),
        axis.title.y = element_text(face="bold",size=16),
        axis.text.x=element_text(size = 14,angle=0),
        axis.text.y=element_text(size = 14,angle=0),
        legend.text = element_text(face = "bold",size = 10,margin = margin(r=5)))+
  geom_label_repel(data = top_de,aes(label=rownames(top_de)),show.legend = FALSE) #show.legend = FALSE删除对图例的影响
print(p)
dev.off()

#热图
library('ComplexHeatmap')
library('circlize')
exp <- read.csv("../../01_data/01_NN/lncRNA/mRNA&lncRNA_FPKM.csv",check.names = F,row.names = 1)
#red_de_expr <- count[rownames(count) %in% rownames(diffSig_mRNA),]
exp <- exp[,rownames(group)]
red_de_expr <- exp[rownames(exp) %in% rownames(diffSig_mRNA),] 
diffSig_mRNA <- diffSig_mRNA[order(diffSig_mRNA$log2FoldChange),]
Diff <- rbind(subset(diffSig_mRNA)[1:20,], subset(diffSig_mRNA)[(nrow(diffSig_mRNA)-19):nrow(diffSig_mRNA),])
de_expr <- exp[rownames(exp) %in% rownames(Diff),]
de_expr <- de_expr[rownames(Diff),]
#de_expr <- red_de_expr[rownames(diffSig_mRNA),]
range(de_expr)
de_expr <- log2(de_expr+1)
#de_expr <- log2(de_expr+1)
#de_expr <- log2(de_expr+1)
madt<-as.matrix(de_expr)
madt2<-t(scale(t(madt)))
range(madt2)
#重新定义热图颜色梯度：
mycol=colorRamp2(c(-2.5, 1, 3.5),c("blue", "white", "red"))

#绘制基础环形热图：
pdf(file="mRNA/fig1-1B.DEmRNA_circpheatmap.pdf",width=7,height=6,onefile=FALSE)
circos.heatmap(madt2,col=mycol)
circos.clear()#绘制完成后需要使用此函数完全清除布局
#加基因名
circos.par(gap.after=c(50))
circos.heatmap(madt2,col=mycol,dend.side="inside",rownames.side="outside",
               rownames.col="black",
               rownames.cex=0.9,
               rownames.font=1,
               cluster=F)
#circos.clear()


circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 1) { # the last sector
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 0,
                CELL_META$cell.xlim[2] + convert_x(3, "mm"),8,
                col = "#FF7F00", border = NA)
    circos.text(CELL_META$cell.xlim[2] + convert_x(2, "mm"), 4,
                "MPP", cex = 0.4, facing = "clockwise")
    
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 8,
                CELL_META$cell.xlim[2] + convert_x(3, "mm"), 16,
                col = "#91D1C2FF", border = NA)
    circos.text(CELL_META$cell.xlim[2] + convert_x(2, "mm"), 12,
                "Control", cex = 0.4, facing = "clockwise")
  }
}, bg.border = NA) #这个是样本多的时候 大概的加一个分组的label  


lg=Legend(title="Exp",col_fun=mycol,direction = c("vertical"))
grid.draw(lg)
circos.clear()
dev.off()
save.image("../Rdata/02_01_mRNA_DEG.Rdata")
load("../Rdata/02_01_mRNA_DEG.Rdata")
# #1.2 lncRNA差异分析（hg19匹配，与starbase对应不上，不用这个）####
# setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/01_DEG/")
# dir.create("./lncRNA")
# library(DESeq2)
# library(pheatmap)
# library(ggplot2)
# rm(list=ls())
# logFoldChange <- 0.5
# P.Value <- 0.05  
# adj.P.Val <- 0.05
# count <- read.csv("../../01_data/01_NN/lncRNA/lncRNA_count.csv",check.names = F,row.names = 1)
# group <- read.csv("../../01_data/01_NN/group.csv",check.names = F,row.names = 1 )
# table(group$group)
# Control_num<-8
# Case_num<-8
# count <- count[,rownames(group)]
# all(colnames(count) == rownames(group))
# table(group$group)
# group$group <- factor(group$group,levels = c("Control","MPP")) #定义组间对比，后/前
# count <- round(count, digits = 0)
# dds <-  DESeqDataSetFromMatrix(countData = count,colData = group,design = ~ group)
# dds <- estimateSizeFactors(dds)
# dds <- DESeq(dds)
# resultsNames(dds)
# res <- results(dds)
# result_lncRNA = res
# result_lncRNA <- na.omit(result_lncRNA)
# result_lncRNA <- as.data.frame(result_lncRNA)
# write.csv(result_lncRNA,file="./lncRNA/DEG_lncRNA_information.csv",row.names = T,quote=F)
# #result_lncRNA <- read.csv("DEG_information.csv",row.names = 1,check.names = F)
# #各种阈值筛选
# #logFC1,padj0.05  1
# diffSig_lncRNA = result_lncRNA[(result_lncRNA$padj < 0.05 & (result_lncRNA$log2FoldChange>1 | result_lncRNA$log2FoldChange<(-1))),]
# nrow(diffSig_lncRNA)
# write.csv(diffSig_lncRNA,file="./lncRNA/diffSig_lncRNA_FC1_padj0.05.csv",quote=F)
# #logFC1,pvalue0.05  75
# diffSig_lncRNA = result_lncRNA[(result_lncRNA$pvalue < 0.05 & (result_lncRNA$log2FoldChange>1 | result_lncRNA$log2FoldChange<(-1))),]
# nrow(diffSig_lncRNA)
# write.csv(diffSig_lncRNA,file="./lncRNA/diffSig_lncRNA_FC1_pvalue0.05.csv",quote=F)
# #FC0.5_padj0.05  1
# diffSig_lncRNA = result_lncRNA[(result_lncRNA$padj < 0.05 & (result_lncRNA$log2FoldChange>0.5 | result_lncRNA$log2FoldChange<(-0.5))),]
# nrow(diffSig_lncRNA)
# write.csv(diffSig_lncRNA,file="./lncRNA/diffSig_lncRNA_FC0.5_padj0.05.csv",quote=F)
# #FC0.5_pvalue0.05  109
# diffSig_lncRNA = result_lncRNA[(result_lncRNA$pvalue < 0.05 & (result_lncRNA$log2FoldChange>0.5 | result_lncRNA$log2FoldChange<(-0.5))),]
# nrow(diffSig_lncRNA)
# write.csv(diffSig_lncRNA,file="./lncRNA/diffSig_lncRNA_FC0.5_pvalue0.05.csv",quote=F)
# logFoldChange <- 0.5
# P.Value <- 0.05  
# adj.P.Val <- 0.05
# #result_mRNA <- read.table("DEG_PCa_information.txt",sep="\t",row.names = 1,header=T)
# diffSig_mRNA = result_mRNA[(result_mRNA$pvalue < adj.P.Val & (result_mRNA$log2FoldChange>logFoldChange | result_mRNA$log2FoldChange<(-logFoldChange))),]
# write.csv(diffSig_mRNA,file="diffSig_FC1_padj0.05.csv",row.names = T,quote=F)
# up_mRNA = result_mRNA[(result_mRNA$pvalue < adj.P.Val & (result_mRNA$log2FoldChange>logFoldChange)),]
# down_mRNA = result_mRNA[(result_mRNA$pvalue < adj.P.Val & result_mRNA$log2FoldChange<(-logFoldChange)),]
# 
# #火山图
# library(ggsci)
# library(ggrepel)
# library(dplyr)
# DEGs_file<-result_mRNA  #差异基因统计信息
# DEGs_file$color <- ifelse(DEGs_file$pvalue <adj.P.Val & abs(DEGs_file$log2FoldChange)>= logFoldChange,
#                           ifelse(DEGs_file$log2FoldChange> logFoldChange,'Up expression','Down expression'),'Non significant')
# color <- c('Up expression' = "#FF7F00",'Non significant' = "gray",'Down expression' = "#91D1C2FF")
# shape <- c('Up expression' = 24,'Non significant' = 4,'Down expression' = 25)
# # top_de <- filter(DEGs_file,abs(log2FoldChange)>2)
# diffSig_mRNA <- diffSig_mRNA[order(diffSig_mRNA$log2FoldChange),]
# top_de <- rbind(subset(diffSig_mRNA)[1:5,], subset(diffSig_mRNA)[(nrow(diffSig_mRNA)-2):nrow(diffSig_mRNA),])
# top_de$color <- ifelse(top_de$pvalue <adj.P.Val & abs(top_de$log2FoldChange)>= logFoldChange,
#                        ifelse(top_de$log2FoldChange> logFoldChange,'Up expression','Down expression'),'Non significant')
# 
# pdf(file="mRNA/fig1-1A.DEG_volcano_symbol.pdf",width=10,height=8,onefile=FALSE)
# p <- ggplot(DEGs_file, aes(log2FoldChange, -log10(pvalue), col = color,shape=color))+  
#   geom_point(size=4)+
#   theme_bw()+
#   scale_shape_manual(values = shape)+
#   scale_color_manual(values = color)+ 
#   #ylim(c(-5,500))+
#   labs(title="DEGs_volcano",x="log2(Fold Change)",y="-log10(Pvalue)")+
#   geom_hline(yintercept = -log10(adj.P.Val), lty=4,col="grey",lwd=0.6)+  #lty：设置水平线的类型（直线，虚线），lwd“设置水平线宽度
#   geom_vline(xintercept = c(-logFoldChange, logFoldChange), lty=4,col="grey",lwd=0.6)+
#   theme(plot.margin=unit(rep(3,4),'lines'), #plot.margin:图片边缘添加一点空间。边距的顺序是上（top）、右（right）、下（bottom）、左（left）
#         plot.title = element_text(size = 14, face =  "bold",hjust=0.5),
#         text = element_text(size = 12),
#         axis.title.x = element_text(face="bold",size=16),
#         axis.title.y = element_text(face="bold",size=16),
#         axis.text.x=element_text(size = 14,angle=0),
#         axis.text.y=element_text(size = 14,angle=0),
#         legend.text = element_text(face = "bold",size = 10,margin = margin(r=5)))+
#   geom_label_repel(data = top_de,aes(label=rownames(top_de)),show.legend = FALSE) #show.legend = FALSE删除对图例的影响
# print(p)
# dev.off()
# 
# #热图
# library('ComplexHeatmap')
# library('circlize')
# exp <- read.csv("../../01_data/01_NN/lncRNA/mRNA&lncRNA_FPKM.csv",check.names = F,row.names = 1)
# #red_de_expr <- count[rownames(count) %in% rownames(diffSig_mRNA),]
# exp <- exp[,rownames(group)]
# red_de_expr <- exp[rownames(exp) %in% rownames(diffSig_mRNA),] 
# diffSig_mRNA <- diffSig_mRNA[order(diffSig_mRNA$log2FoldChange),]
# Diff <- rbind(subset(diffSig_mRNA)[1:20,], subset(diffSig_mRNA)[(nrow(diffSig_mRNA)-19):nrow(diffSig_mRNA),])
# de_expr <- exp[rownames(exp) %in% rownames(Diff),]
# de_expr <- de_expr[rownames(Diff),]
# #de_expr <- red_de_expr[rownames(diffSig_mRNA),]
# range(de_expr)
# de_expr <- log2(de_expr+1)
# #de_expr <- log2(de_expr+1)
# #de_expr <- log2(de_expr+1)
# madt<-as.matrix(de_expr)
# madt2<-t(scale(t(madt)))
# range(madt2)
# #重新定义热图颜色梯度：
# mycol=colorRamp2(c(-2.5, 1, 3.5),c("blue", "white", "red"))
# 
# #绘制基础环形热图：
# pdf(file="mRNA/fig1-1B.DEmRNA_circpheatmap.pdf",width=7,height=6,onefile=FALSE)
# circos.heatmap(madt2,col=mycol)
# circos.clear()#绘制完成后需要使用此函数完全清除布局
# #加基因名
# circos.par(gap.after=c(50))
# circos.heatmap(madt2,col=mycol,dend.side="inside",rownames.side="outside",
#                rownames.col="black",
#                rownames.cex=0.9,
#                rownames.font=1,
#                cluster=F)
# #circos.clear()
# 
# 
# circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
#   if(CELL_META$sector.numeric.index == 1) { # the last sector
#     circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 0,
#                 CELL_META$cell.xlim[2] + convert_x(3, "mm"),8,
#                 col = "#FF7F00", border = NA)
#     circos.text(CELL_META$cell.xlim[2] + convert_x(2, "mm"), 4,
#                 "MPP", cex = 0.25, facing = "clockwise")
#     
#     circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 8,
#                 CELL_META$cell.xlim[2] + convert_x(3, "mm"), 16,
#                 col = "#91D1C2FF", border = NA)
#     circos.text(CELL_META$cell.xlim[2] + convert_x(2, "mm"), 12,
#                 "Control", cex = 0.25, facing = "clockwise")
#   }
# }, bg.border = NA) #这个是样本多的时候 大概的加一个分组的label  
# 
# 
# lg=Legend(title="Exp",col_fun=mycol,direction = c("vertical"))
# grid.draw(lg)
# circos.clear()
# dev.off()
# save.image("../Rdata/02_02_lncRNA_DEG.Rdata")

#1.2 lncRNA差异分析hg38####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/01_DEG/")
dir.create("./lncRNA/hg38")
library(DESeq2)
library(pheatmap)
library(ggplot2)
rm(list=ls())
#count <- read.csv("../../01_data/01_NN/lncRNA/lncRNA_count.csv",check.names = F,row.names = 1)
count <- read.csv("../../01_data/01_NN/lncRNA/lncRNA_count_hg38.csv",check.names = F,row.names = 1)
group <- read.csv("../../01_data/01_NN/group.csv",check.names = F,row.names = 1 )
table(group$group)
Control_num<-8
Case_num<-8
count <- count[,rownames(group)]
all(colnames(count) == rownames(group))
table(group$group)
group$group <- factor(group$group,levels = c("Control","MPP")) #定义组间对比，后/前
count <- round(count, digits = 0)
dds <-  DESeqDataSetFromMatrix(countData = count,colData = group,design = ~ group)
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
resultsNames(dds)
res <- results(dds)
result_lncRNA = res
result_lncRNA <- na.omit(result_lncRNA)
result_lncRNA <- as.data.frame(result_lncRNA)
write.csv(result_lncRNA,file="./lncRNA/DEG_lncRNA_hg38_information.csv",row.names = T,quote=F)
#result_lncRNA <- read.csv("DEG_information.csv",row.names = 1,check.names = F)
#各种阈值筛选
#logFC1,padj0.05  1
diffSig_lncRNA = result_lncRNA[(result_lncRNA$padj < 0.05 & (result_lncRNA$log2FoldChange>1 | result_lncRNA$log2FoldChange<(-1))),]
nrow(diffSig_lncRNA)
write.csv(diffSig_lncRNA,file="./lncRNA/hg38/diffSig_lncRNA_FC1_padj0.05.csv",quote=F)
#logFC1,pvalue0.05  25
diffSig_lncRNA = result_lncRNA[(result_lncRNA$pvalue < 0.05 & (result_lncRNA$log2FoldChange>1 | result_lncRNA$log2FoldChange<(-1))),]
nrow(diffSig_lncRNA)
write.csv(diffSig_lncRNA,file="./lncRNA/hg38/diffSig_lncRNA_FC1_pvalue0.05.csv",quote=F)
#FC0.5_padj0.05  1
diffSig_lncRNA = result_lncRNA[(result_lncRNA$padj < 0.05 & (result_lncRNA$log2FoldChange>0.5 | result_lncRNA$log2FoldChange<(-0.5))),]
nrow(diffSig_lncRNA)
write.csv(diffSig_lncRNA,file="./lncRNA/hg38/diffSig_lncRNA_FC0.5_padj0.05.csv",quote=F)
#FC0.5_pvalue0.05  55
diffSig_lncRNA = result_lncRNA[(result_lncRNA$pvalue < 0.05 & (result_lncRNA$log2FoldChange>0.5 | result_lncRNA$log2FoldChange<(-0.5))),]
nrow(diffSig_lncRNA)
write.csv(diffSig_lncRNA,file="./lncRNA/hg38/diffSig_lncRNA_FC0.5_pvalue0.05.csv",quote=F)

logFoldChange <- 0.5
P.Value <- 0.05  
adj.P.Val <- 0.05
#result_mRNA <- read.table("DEG_PCa_information.txt",sep="\t",row.names = 1,header=T)
diffSig_lncRNA = result_lncRNA[(result_lncRNA$pvalue < adj.P.Val & (result_lncRNA$log2FoldChange>logFoldChange | result_lncRNA$log2FoldChange<(-logFoldChange))),]
write.csv(diffSig_lncRNA,file="diffSig_FC1_padj0.05.csv",row.names = T,quote=F)
up_lncRNA = result_lncRNA[(result_lncRNA$pvalue < adj.P.Val & (result_lncRNA$log2FoldChange>logFoldChange)),]
down_lncRNA = result_lncRNA[(result_lncRNA$pvalue < adj.P.Val & result_lncRNA$log2FoldChange<(-logFoldChange)),]

#火山图
library(ggsci)
library(ggrepel)
library(dplyr)
DEGs_file<-result_lncRNA  #差异基因统计信息
DEGs_file$color <- ifelse(DEGs_file$pvalue <adj.P.Val & abs(DEGs_file$log2FoldChange)>= logFoldChange,
                          ifelse(DEGs_file$log2FoldChange> logFoldChange,'Up expression','Down expression'),'Non significant')
color <- c('Up expression' = "#FF7F00",'Non significant' = "gray",'Down expression' = "#91D1C2FF")
shape <- c('Up expression' = 24,'Non significant' = 4,'Down expression' = 25)
# top_de <- filter(DEGs_file,abs(log2FoldChange)>2)
diffSig_lncRNA <- diffSig_lncRNA[order(diffSig_lncRNA$log2FoldChange),]
top_de <- rbind(subset(diffSig_lncRNA)[1:5,], subset(diffSig_lncRNA)[(nrow(diffSig_lncRNA)-4):nrow(diffSig_lncRNA),])
top_de$color <- ifelse(top_de$pvalue <adj.P.Val & abs(top_de$log2FoldChange)>= logFoldChange,
                       ifelse(top_de$log2FoldChange> logFoldChange,'Up expression','Down expression'),'Non significant')

pdf(file="lncRNA/fig1-2A.DE-lncRNA_volcano_symbol.pdf",width=10,height=8,onefile=FALSE)
p <- ggplot(DEGs_file, aes(log2FoldChange, -log10(pvalue), col = color,shape=color))+  
  geom_point(size=4)+
  theme_bw()+
  scale_shape_manual(values = shape)+
  scale_color_manual(values = color)+ 
  #ylim(c(-5,500))+
  labs(title="DEGs_volcano",x="log2(Fold Change)",y="-log10(Pvalue)")+
  geom_hline(yintercept = -log10(adj.P.Val), lty=4,col="grey",lwd=0.6)+  #lty：设置水平线的类型（直线，虚线），lwd“设置水平线宽度
  geom_vline(xintercept = c(-logFoldChange, logFoldChange), lty=4,col="grey",lwd=0.6)+
  theme(plot.margin=unit(rep(3,4),'lines'), #plot.margin:图片边缘添加一点空间。边距的顺序是上（top）、右（right）、下（bottom）、左（left）
        plot.title = element_text(size = 14, face =  "bold",hjust=0.5),
        text = element_text(size = 12),
        axis.title.x = element_text(face="bold",size=16),
        axis.title.y = element_text(face="bold",size=16),
        axis.text.x=element_text(size = 14,angle=0),
        axis.text.y=element_text(size = 14,angle=0),
        legend.text = element_text(face = "bold",size = 10,margin = margin(r=5)))+
  geom_label_repel(data = top_de,aes(label=rownames(top_de)),show.legend = FALSE) #show.legend = FALSE删除对图例的影响
print(p)
dev.off()

#热图
library('ComplexHeatmap')
library('circlize')
exp <- read.csv("../../01_data/01_NN/lncRNA/mRNA&lncRNA_FPKM.csv",check.names = F,row.names = 1)
#red_de_expr <- count[rownames(count) %in% rownames(diffSig_mRNA),]
exp <- exp[,rownames(group)]
red_de_expr <- exp[rownames(exp) %in% rownames(diffSig_lncRNA),] 
diffSig_lncRNA <- diffSig_lncRNA[order(diffSig_lncRNA$log2FoldChange),]
Diff <- rbind(subset(diffSig_lncRNA)[1:20,], subset(diffSig_lncRNA)[(nrow(diffSig_lncRNA)-19):nrow(diffSig_lncRNA),])
de_expr <- exp[rownames(exp) %in% rownames(Diff),]
de_expr <- de_expr[rownames(Diff),]
#de_expr <- red_de_expr[rownames(diffSig_lncRNA),]
range(de_expr)
de_expr <- log2(de_expr+1)
#de_expr <- log2(de_expr+1)
#de_expr <- log2(de_expr+1)
madt<-as.matrix(de_expr)
madt2<-t(scale(t(madt)))
range(madt2)
#重新定义热图颜色梯度：
mycol=colorRamp2(c(-2.5, 1, 3.5),c("blue", "white", "red"))

#绘制基础环形热图：
pdf(file="lncRNA/fig1-2B.DElncRNA_circpheatmap.pdf",width=7,height=6,onefile=FALSE)
circos.heatmap(madt2,col=mycol)
circos.clear()#绘制完成后需要使用此函数完全清除布局
#加基因名
circos.par(gap.after=c(50))
circos.heatmap(madt2,col=mycol,dend.side="inside",rownames.side="outside",
               rownames.col="black",
               rownames.cex=0.9,
               rownames.font=1,
               cluster=F)
#circos.clear()


circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 1) { # the last sector
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 0,
                CELL_META$cell.xlim[2] + convert_x(3, "mm"),8,
                col = "#FF7F00", border = NA)
    circos.text(CELL_META$cell.xlim[2] + convert_x(2, "mm"), 4,
                "MPP", cex = 0.4, facing = "clockwise")
    
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 8,
                CELL_META$cell.xlim[2] + convert_x(3, "mm"), 16,
                col = "#91D1C2FF", border = NA)
    circos.text(CELL_META$cell.xlim[2] + convert_x(2, "mm"), 12,
                "Control", cex = 0.4, facing = "clockwise")
  }
}, bg.border = NA) #这个是样本多的时候 大概的加一个分组的label  


lg=Legend(title="Exp",col_fun=mycol,direction = c("vertical"))
grid.draw(lg)
circos.clear()
dev.off()
save.image("../Rdata/02_02_lncRNA_DEG.Rdata")
load("../Rdata/02_02_lncRNA_DEG.Rdata")
#1.3 circRNA差异分析####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/01_DEG/")
dir.create("./circRNA")
library(DESeq2)
library(pheatmap)
library(ggplot2)
rm(list=ls())
logFoldChange <- 0.5
P.Value <- 0.05  
adj.P.Val <- 0.05
count <- read.csv("../../01_data/01_NN/circRNA/circRNA_count.csv",check.names = F,row.names = 1)
group <- read.csv("../../01_data/01_NN/group.csv",check.names = F,row.names = 1 )
table(group$group)
Control_num<-8
Case_num<-8
count <- count[,rownames(group)]
all(colnames(count) == rownames(group))
table(group$group)
group$group <- factor(group$group,levels = c("Control","MPP")) #定义组间对比，后/前
count <- round(count, digits = 0)
dds <-  DESeqDataSetFromMatrix(countData = count,colData = group,design = ~ group)
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
resultsNames(dds)
res <- results(dds)
result_circRNA = res
result_circRNA <- na.omit(result_circRNA)
result_circRNA <- as.data.frame(result_circRNA)
write.csv(result_circRNA,file="./circRNA/DEG_circRNA_information.csv",row.names = T,quote=F)
#result_circRNA <- read.csv("DEG_information.csv",row.names = 1,check.names = F)
#各种阈值筛选
#logFC1,padj0.05  0
diffSig_circRNA = result_circRNA[(result_circRNA$padj < 0.05 & (result_circRNA$log2FoldChange>1 | result_circRNA$log2FoldChange<(-1))),]
nrow(diffSig_circRNA)
write.csv(diffSig_circRNA,file="./circRNA/diffSig_circRNA_FC1_padj0.05.csv",quote=F)
#logFC1,pvalue0.05  32
diffSig_circRNA = result_circRNA[(result_circRNA$pvalue < 0.05 & (result_circRNA$log2FoldChange>1 | result_circRNA$log2FoldChange<(-1))),]
nrow(diffSig_circRNA)
write.csv(diffSig_circRNA,file="./circRNA/diffSig_circRNA_FC1_pvalue0.05.csv",quote=F)
#FC0.5_padj0.05  0
diffSig_circRNA = result_circRNA[(result_circRNA$padj < 0.05 & (result_circRNA$log2FoldChange>0.5 | result_circRNA$log2FoldChange<(-0.5))),]
nrow(diffSig_circRNA)
write.csv(diffSig_circRNA,file="./circRNA/diffSig_circRNA_FC0.5_padj0.05.csv",quote=F)
#FC0.5_pvalue0.05  42
diffSig_circRNA = result_circRNA[(result_circRNA$pvalue < 0.05 & (result_circRNA$log2FoldChange>0.5 | result_circRNA$log2FoldChange<(-0.5))),]
nrow(diffSig_circRNA)
write.csv(diffSig_circRNA,file="./circRNA/diffSig_circRNA_FC0.5_pvalue0.05.csv",quote=F)

logFoldChange <- 0.5
P.Value <- 0.05  
adj.P.Val <- 0.05
#result_circRNA <- read.table("DEG_PCa_information.txt",sep="\t",row.names = 1,header=T)
diffSig_circRNA = result_circRNA[(result_circRNA$pvalue < adj.P.Val & (result_circRNA$log2FoldChange>logFoldChange | result_circRNA$log2FoldChange<(-logFoldChange))),]
#write.csv(diffSig_circRNA,file="diffSig_FC1_padj0.05.csv",row.names = T,quote=F)
up_circRNA = result_circRNA[(result_circRNA$pvalue < adj.P.Val & (result_circRNA$log2FoldChange>logFoldChange)),]
down_circRNA = result_circRNA[(result_circRNA$pvalue < adj.P.Val & result_circRNA$log2FoldChange<(-logFoldChange)),]

#火山图
library(ggsci)
library(ggrepel)
library(dplyr)
DEGs_file<-result_circRNA  #差异基因统计信息
DEGs_file$color <- ifelse(DEGs_file$pvalue<adj.P.Val & abs(DEGs_file$log2FoldChange)>= logFoldChange,
                          ifelse(DEGs_file$log2FoldChange> logFoldChange,'Up expression','Down expression'),'Non significant')
color <- c('Up expression' = "#FF7F00",'Non significant' = "gray",'Down expression' = "#91D1C2FF")
shape <- c('Up expression' = 24,'Non significant' = 4,'Down expression' = 25)
# top_de <- filter(DEGs_file,abs(log2FoldChange)>2)
diffSig_circRNA <- diffSig_circRNA[order(diffSig_circRNA$log2FoldChange),]
top_de <- rbind(subset(diffSig_circRNA)[1:5,], subset(diffSig_circRNA)[(nrow(diffSig_circRNA)-4):nrow(diffSig_circRNA),])
top_de$color <- ifelse(top_de$pvalue<adj.P.Val & abs(top_de$log2FoldChange)>= logFoldChange,
                       ifelse(top_de$log2FoldChange> logFoldChange,'Up expression','Down expression'),'Non significant')

pdf(file="circRNA/fig1-3A.DE-circRNA_volcano_symbol.pdf",width=10,height=8,onefile=FALSE)
p <- ggplot(DEGs_file, aes(log2FoldChange, -log10(pvalue), col = color,shape=color))+  
  geom_point(size=4)+
  theme_bw()+
  scale_shape_manual(values = shape)+
  scale_color_manual(values = color)+ 
  #ylim(c(-5,500))+
  labs(title="DEGs_volcano",x="log2(Fold Change)",y="-log10(Pvalue)")+
  geom_hline(yintercept = -log10(adj.P.Val), lty=4,col="grey",lwd=0.6)+  #lty：设置水平线的类型（直线，虚线），lwd“设置水平线宽度
  geom_vline(xintercept = c(-logFoldChange, logFoldChange), lty=4,col="grey",lwd=0.6)+
  theme(plot.margin=unit(rep(3,4),'lines'), #plot.margin:图片边缘添加一点空间。边距的顺序是上（top）、右（right）、下（bottom）、左（left）
        plot.title = element_text(size = 14, face =  "bold",hjust=0.5),
        text = element_text(size = 12),
        axis.title.x = element_text(face="bold",size=16),
        axis.title.y = element_text(face="bold",size=16),
        axis.text.x=element_text(size = 14,angle=0),
        axis.text.y=element_text(size = 14,angle=0),
        legend.text = element_text(face = "bold",size = 10,margin = margin(r=5)))+
  geom_label_repel(data = top_de,aes(label=rownames(top_de)),show.legend = FALSE) #show.legend = FALSE删除对图例的影响
print(p)
dev.off()

#热图
library('ComplexHeatmap')
library('circlize')
exp <- read.csv("../../01_data/01_NN/circRNA/circRNA_FPKM.csv",check.names = F,row.names = 1)
#red_de_expr <- count[rownames(count) %in% rownames(diffSig_circRNA),]
exp <- exp[,rownames(group)]
red_de_expr <- exp[rownames(exp) %in% rownames(diffSig_circRNA),] 
diffSig_circRNA <- diffSig_circRNA[order(diffSig_circRNA$log2FoldChange),]
Diff <- rbind(subset(diffSig_circRNA)[1:15,], subset(diffSig_circRNA)[(nrow(diffSig_circRNA)-14):nrow(diffSig_circRNA),])
de_expr <- exp[rownames(exp) %in% rownames(diffSig_circRNA),] 
de_expr <- de_expr[rownames(Diff),]
#de_expr <- red_de_expr[rownames(diffSig_circRNA),]
range(de_expr)
de_expr <- log2(de_expr+1)
#de_expr <- log2(de_expr+1)
#de_expr <- log2(de_expr+1)
madt<-as.matrix(de_expr)
madt2<-t(scale(t(madt)))
range(madt2)
#重新定义热图颜色梯度：
mycol=colorRamp2(c(-3.7, -0.5, 2.5),c("blue", "white", "red"))

#绘制基础环形热图：
pdf(file="circRNA/fig1-3B.DE-circRNA_circpheatmap.pdf",width=7,height=6,onefile=FALSE)
circos.heatmap(madt2,col=mycol)
circos.clear()#绘制完成后需要使用此函数完全清除布局
#加基因名
circos.par(gap.after=c(50))
circos.heatmap(madt2,col=mycol,dend.side="inside",rownames.side="outside",
               rownames.col="black",
               rownames.cex=0.9,
               rownames.font=1,
               cluster=F)
#circos.clear()


circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 1) { # the last sector
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 0,
                CELL_META$cell.xlim[2] + convert_x(3, "mm"),8,
                col = "#FF7F00", border = NA)
    circos.text(CELL_META$cell.xlim[2] + convert_x(2, "mm"), 4,
                "MPP", cex = 0.4, facing = "clockwise")
    
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 8,
                CELL_META$cell.xlim[2] + convert_x(3, "mm"), 16,
                col = "#91D1C2FF", border = NA)
    circos.text(CELL_META$cell.xlim[2] + convert_x(2, "mm"), 12,
                "Control", cex = 0.4, facing = "clockwise")
  }
}, bg.border = NA) #这个是样本多的时候 大概的加一个分组的label  


lg=Legend(title="Exp",col_fun=mycol,direction = c("vertical"))
grid.draw(lg)
circos.clear()
dev.off()
save.image("../Rdata/02_02_circRNA_DEG.Rdata")
load("../Rdata/02_02_circRNA_DEG.Rdata")
#1.4 miRNA差异分析####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/01_DEG/")
dir.create("./miRNA")
library(DESeq2)
library(pheatmap)
library(ggplot2)
rm(list=ls())

count <- read.csv("../../01_data/01_NN/miRNA/miRNA_count.csv",check.names = F,row.names = 1)
group <- read.csv("../../01_data/01_NN/group.csv",check.names = F,row.names = 1 )
table(group$group)
Control_num<-8
Case_num<-8
count <- count[,rownames(group)]
all(colnames(count) == rownames(group))
table(group$group)
group$group <- factor(group$group,levels = c("Control","MPP")) #定义组间对比，后/前
count <- round(count, digits = 0)
dds <-  DESeqDataSetFromMatrix(countData = count,colData = group,design = ~ group)
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
resultsNames(dds)
res <- results(dds)
result_miRNA = res
result_miRNA <- na.omit(result_miRNA)
result_miRNA <- as.data.frame(result_miRNA)
write.csv(result_miRNA,file="./miRNA/DEG_miRNA_information.csv",row.names = T,quote=F)
#result_miRNA <- read.csv("DEG_information.csv",row.names = 1,check.names = F)
#各种阈值筛选
#logFC1,padj0.05  1
diffSig_miRNA = result_miRNA[(result_miRNA$padj < 0.05 & (result_miRNA$log2FoldChange>1 | result_miRNA$log2FoldChange<(-1))),]
nrow(diffSig_miRNA)
write.csv(diffSig_miRNA,file="./miRNA/diffSig_miRNA_FC1_padj0.05.csv",quote=F)
#logFC1,pvalue0.05  52
diffSig_miRNA = result_miRNA[(result_miRNA$pvalue < 0.05 & (result_miRNA$log2FoldChange>1 | result_miRNA$log2FoldChange<(-1))),]
nrow(diffSig_miRNA)
write.csv(diffSig_miRNA,file="./miRNA/diffSig_miRNA_FC1_pvalue0.05.csv",quote=F)
#FC0.5_padj0.05  5
diffSig_miRNA = result_miRNA[(result_miRNA$padj < 0.05 & (result_miRNA$log2FoldChange>0.5 | result_miRNA$log2FoldChange<(-0.5))),]
nrow(diffSig_miRNA)
write.csv(diffSig_miRNA,file="./miRNA/diffSig_miRNA_FC0.5_padj0.05.csv",quote=F)
#FC0.5_pvalue0.05  107
diffSig_miRNA = result_miRNA[(result_miRNA$pvalue < 0.05 & (result_miRNA$log2FoldChange>0.5 | result_miRNA$log2FoldChange<(-0.5))),]
nrow(diffSig_miRNA)
write.csv(diffSig_miRNA,file="./miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv",quote=F)

logFoldChange <- 0.5
P.Value <- 0.05  
adj.P.Val <- 0.05
#result_miRNA <- read.table("DEG_PCa_information.txt",sep="\t",row.names = 1,header=T)
diffSig_miRNA = result_miRNA[(result_miRNA$pvalue < adj.P.Val & (result_miRNA$log2FoldChange>logFoldChange | result_miRNA$log2FoldChange<(-logFoldChange))),]
#write.csv(diffSig_miRNA,file="diffSig_FC1_padj0.05.csv",row.names = T,quote=F)
up_miRNA = result_miRNA[(result_miRNA$pvalue < adj.P.Val & (result_miRNA$log2FoldChange>logFoldChange)),]
down_miRNA = result_miRNA[(result_miRNA$pvalue < adj.P.Val & result_miRNA$log2FoldChange<(-logFoldChange)),]

#火山图
library(ggsci)
library(ggrepel)
library(dplyr)
DEGs_file<-result_miRNA  #差异基因统计信息
DEGs_file$color <- ifelse(DEGs_file$pvalue<adj.P.Val & abs(DEGs_file$log2FoldChange)>= logFoldChange,
                          ifelse(DEGs_file$log2FoldChange> logFoldChange,'Up expression','Down expression'),'Non significant')
color <- c('Up expression' = "#FF7F00",'Non significant' = "gray",'Down expression' = "#91D1C2FF")
shape <- c('Up expression' = 24,'Non significant' = 4,'Down expression' = 25)
# top_de <- filter(DEGs_file,abs(log2FoldChange)>2)
diffSig_miRNA <- diffSig_miRNA[order(diffSig_miRNA$log2FoldChange),]
top_de <- rbind(subset(diffSig_miRNA)[1:5,], subset(diffSig_miRNA)[(nrow(diffSig_miRNA)-4):nrow(diffSig_miRNA),])
top_de$color <- ifelse(top_de$pvalue<adj.P.Val & abs(top_de$log2FoldChange)>= logFoldChange,
                       ifelse(top_de$log2FoldChange> logFoldChange,'Up expression','Down expression'),'Non significant')

pdf(file="miRNA/fig1-4A.DE-miRNA_volcano_symbol.pdf",width=10,height=8,onefile=FALSE)
p <- ggplot(DEGs_file, aes(log2FoldChange, -log10(pvalue), col = color,shape=color))+  
  geom_point(size=4)+
  theme_bw()+
  scale_shape_manual(values = shape)+
  scale_color_manual(values = color)+ 
  #ylim(c(-5,500))+
  labs(title="DEGs_volcano",x="log2(Fold Change)",y="-log10(Pvalue)")+
  geom_hline(yintercept = -log10(adj.P.Val), lty=4,col="grey",lwd=0.6)+  #lty：设置水平线的类型（直线，虚线），lwd“设置水平线宽度
  geom_vline(xintercept = c(-logFoldChange, logFoldChange), lty=4,col="grey",lwd=0.6)+
  theme(plot.margin=unit(rep(3,4),'lines'), #plot.margin:图片边缘添加一点空间。边距的顺序是上（top）、右（right）、下（bottom）、左（left）
        plot.title = element_text(size = 14, face =  "bold",hjust=0.5),
        text = element_text(size = 12),
        axis.title.x = element_text(face="bold",size=16),
        axis.title.y = element_text(face="bold",size=16),
        axis.text.x=element_text(size = 14,angle=0),
        axis.text.y=element_text(size = 14,angle=0),
        legend.text = element_text(face = "bold",size = 10,margin = margin(r=5)))+
  geom_label_repel(data = top_de,aes(label=rownames(top_de)),show.legend = FALSE) #show.legend = FALSE删除对图例的影响
print(p)
dev.off()

#热图
library('ComplexHeatmap')
library('circlize')
exp <- read.csv("../../01_data/01_NN/miRNA/miRNA_FPKM.csv",check.names = F,row.names = 1)
#red_de_expr <- count[rownames(count) %in% rownames(diffSig_circRNA),]
exp <- exp[,rownames(group)]
red_de_expr <- exp[rownames(exp) %in% rownames(diffSig_miRNA),] 
diffSig_miRNA <- diffSig_miRNA[order(diffSig_miRNA$log2FoldChange),]
Diff <- rbind(subset(diffSig_miRNA)[1:20,], subset(diffSig_miRNA)[(nrow(diffSig_miRNA)-19):nrow(diffSig_miRNA),])
de_expr <- exp[rownames(exp) %in% rownames(diffSig_miRNA),] 
de_expr <- de_expr[rownames(Diff),]
#de_expr <- red_de_expr[rownames(diffSig_miRNA),]
range(de_expr)
de_expr <- log2(de_expr+1)
#de_expr <- log2(de_expr+1)
#de_expr <- log2(de_expr+1)
madt<-as.matrix(de_expr)
madt2<-t(scale(t(madt)))
range(madt2)
#重新定义热图颜色梯度：
mycol=colorRamp2(c(-2.2, 0.3, 2.7),c("blue", "white", "red"))

#绘制基础环形热图：
pdf(file="miRNA/fig1-4B.DE-miRNA_circpheatmap.pdf",width=7,height=6,onefile=FALSE)
circos.heatmap(madt2,col=mycol)
circos.clear()#绘制完成后需要使用此函数完全清除布局
#加基因名
circos.par(gap.after=c(50))
circos.heatmap(madt2,col=mycol,dend.side="inside",rownames.side="outside",
               rownames.col="black",
               rownames.cex=0.9,
               rownames.font=1,
               cluster=F)
#circos.clear()


circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 1) { # the last sector
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 0,
                CELL_META$cell.xlim[2] + convert_x(3, "mm"),8,
                col = "#FF7F00", border = NA)
    circos.text(CELL_META$cell.xlim[2] + convert_x(2, "mm"), 4,
                "MPP", cex = 0.4, facing = "clockwise")
    
    circos.rect(CELL_META$cell.xlim[2] + convert_x(1, "mm"), 8,
                CELL_META$cell.xlim[2] + convert_x(3, "mm"), 16,
                col = "#91D1C2FF", border = NA)
    circos.text(CELL_META$cell.xlim[2] + convert_x(2, "mm"), 12,
                "Control", cex = 0.4, facing = "clockwise")
  }
}, bg.border = NA) #这个是样本多的时候 大概的加一个分组的label  


lg=Legend(title="Exp",col_fun=mycol,direction = c("vertical"))
grid.draw(lg)
circos.clear()
dev.off()
save.image("../Rdata/02_02_miRNA_DEG.Rdata")
load("../Rdata/02_02_miRNA_DEG.Rdata")
#2.1 DE-mRNA####
library(org.Hs.eg.db)
library(clusterProfiler)
library(pathview)
library(enrichplot)
library(dplyr)
library(DOSE)
library(stringr)
library(tidyr)
library(tidyverse)
rm(list = ls())
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/02_Enrich/")
##读取数据并处理
inter_Gene  <-  read.csv("../01_DEG/mRNA/diffSig_mRNA_FC0.5_pvalue0.05.csv",row.names = 1,check.names = F)  #差异基因信息
inter_gene <- rownames(inter_Gene)
Gene = clusterProfiler::bitr(inter_gene,fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")  #将SYMBOL转换为ENTREZID
Gene <- na.omit(Gene)  #去除未能成功转换的
#GO富集分析
ego<-enrichGO(gene=Gene$ENTREZID, 
              OrgDb=org.Hs.eg.db, 
              keyType='ENTREZID', 
              ont="ALL", 
              pAdjustMethod="none", 
              pvalueCutoff=0.05, 
              qvalueCutoff=1, 
              readable=TRUE)
ego <- setReadable(ego, 'org.Hs.eg.db', 'ENTREZID')
ego1 <- as.data.frame(ego) #788
write.csv(as.data.frame(ego),"01_mRNA/GO_DE-mRNA_enrich.csv",row.names =F)
sum(ego$ONTOLOGY=="BP") #618
sum(ego$ONTOLOGY=="CC") #94
sum(ego$ONTOLOGY=="MF") #76

#棒棒糖图
library(ggpubr)

dat <- read.csv("01_mRNA/GO_DE-mRNA_enrich.csv")
#dat <- enrich_circle_data #[,c(1:4)]
colnames(dat)
colnames(dat)[1] <- 'group'
# 挑选前25行数据绘制
# dat <- dat %>% filter(row_number() <= 25)
# # 挑选P值最小的前25行数据绘制
# dat <- dat %>% arrange(pvalue) %>% filter(row_number() <= 25)
# 挑选每组的前8个
dat <- dat %>%
  dplyr::group_by(group) %>%
  filter(row_number() <= 8)
dat$group <- as.factor(dat$group) # 固定顺序
# dat$Description[21]
# dat[dat=="oxidoreductase activity, acting on paired donors, with oxidation of a pair of donors resulting in the reduction of molecular oxygen to two molecules of water"] <- "oxidoreductase activity"
# dat[dat=="oxidoreductase activity, acting on NAD(P)H, heme protein as acceptor"] <- "oxidoreductase activity,acting on NAD(P)H"
# dat[dat=="oxidoreductase activity, acting on paired donors, with incorporation or reduction of molecular oxygen"] <- "oxidoreductase activity,acting on paired donors"

#dat <- dat %>% dplyr::group_by(group)  %>% arrange(desc(Count)) %>% arrange(group) # 将数据根据分组进行排序

top.mar=0.2
right.mar=0.2
bottom.mar=0.2
left.mar=0.2

#隐藏坐标轴轴，并对字体样式、颜色、刻度长度等进行限定；
mytheme1<-theme_classic()+
  theme(text=element_text(family = "sans",colour ="gray30",size = 12),
        axis.line = element_blank(),
        axis.ticks = element_line(size = 0.6,colour = "gray30"),
        axis.ticks.length = unit(1.5,units = "mm"),
        plot.margin=unit(x=c(top.mar,right.mar,bottom.mar,left.mar),
                         units="inches"))
mycolor <- c("#4DBBD5FF","#8491B4FF","#F39B7FFF","#ff5a20","#ff1620","#752995")
scolor <- mycolor[3:5]


colnames(dat)
p5 <- ggdotchart(dat, x = "Description", y = "Count",
                 color = "group",
                 dot.size=6,
                 palette = mycolor,
                 add = "segments",
                 sorting = "descending",
                 group ="group",
                 label = "Count",
                 font.label = list(color = "white",face = "bold",
                                   size = 9,
                                   vjust = 0.5),
                 xlab = "",
                 ylab = "Count",
                 x.text.col=TRUE,
                 add.params = list(color = "group", size = 1),
                 ggtheme = mytheme1)+
  scale_x_discrete(limits=dat$Description)+ #对x轴按照之前样品的顺序排序
  theme(axis.text.x=element_text(size = 14))
pdf(file = "01_mRNA/fig1-1A.GO_DE-mRNA_plot.pdf",width=9,height=9,onefile=FALSE)
ggpar(p5,legend.title = "")
dev.off()

# #圈图
# library(GOplot)
# eko=read.table("GO_venn_enrich.csv", header = T,sep=",",check.names=F)       #读取kegg富集结果文件
# ko=data.frame(Category = "All",ID = eko$ID,Term = eko$Description, Genes = gsub("/", ", ", eko$geneID), adj_pval = eko$p.adjust)
# ko1 <- ko[c(1:8),]
# 
# DEG <- read.csv("../1.DEG/diffSig_FC1_padj0.05.csv",row.names = 1, header = T,check.names=F)
# DEG1 <- DEG%>%rownames_to_column("SYMBOL")
# symbol <- merge(Gene,DEG1,by="SYMBOL",all.x=T)%>%dplyr::select(SYMBOL,logFC,ENTREZID)
# 
# colnames(symbol)[1] <- "gene"
# genelist <- data.frame(ID = symbol$gene, logFC = symbol$logFC)
# genelist <- genelist[!duplicated(genelist$ID), ]
# genelist$logFC <- as.numeric(genelist$logFC)
# #rownames(genelist)=genelist[,1]
# 
# circ <- circle_dat(ko1, genelist)
# head(circ)
# 
# pdf(file="fig3-2B.GO_circ.pdf",width = 11,height = 5)
# GOCircle(circ,rad1=2.5,rad2=3.5,label.size=4,nsub=7)
# dev.off()


##KEGG富集分析
R.utils::setOption("clusterProfiler.download.method", "auto") 
kegg <- enrichKEGG(gene=Gene$ENTREZID, 
                   organism = 'hsa',
                   keyType = 'kegg',
                   pvalueCutoff =0.05, 
                   qvalueCutoff=1,
                   pAdjustMethod = 'none'
)
kegg <- setReadable(kegg, 'org.Hs.eg.db', 'ENTREZID')
kegg1 <- as.data.frame(kegg) #30
write.csv(as.data.frame(kegg),"01_mRNA/KEGG_DE-mRNA_enrich.csv",row.names =F)

#1.方块图
library(treemap)
data <- read.csv("01_mRNA/KEGG_DE-mRNA_enrich.csv",  header = T)
data <- arrange(data,pvalue)
data1 <- data[c(1:15),]
pdf(file = "01_mRNA/fig2-1B.KEGG_DEmRNA_treemap_plot.pdf",width=8,height=6,onefile=FALSE)
treemap(data1,
        index="Description", #指定分组的列
        vSize="Count", #指定面积大小的列
        vColor="pvalue", #指定颜色深浅的列
        type="value", #指定颜色填充数据的类型
        palette='-Reds',
        #palette='Set3',
        fontsize.labels=c(10, 10), #设置标签字体大小
        align.labels=list(c("center", "center"), c("left", "top")), #设置标签对齐的方式
        border.col="black", #设置边框的颜色
        border.lwds=c(2,2)#设置边框的线条的宽度
)
dev.off()
save.image("../Rdata/02_02_mRNA_Enrich.Rdata")

# #八卦图
# library(GOplot)
# ego=read.table("GO_venn_enrich.csv", header = T,sep=",",check.names=F)       #读取kegg富集结果文件
# ko=data.frame(Category = "All",ID = ego$ID,Term = ego$Description, Genes = gsub("/", ", ", ego$geneID), adj_pval = ego$p.adjust)
# ko1 <- ko[c(1:8),]
# 
# DEG <- read.csv("../1.DEG/diffSig_FC1_padj0.05.csv",row.names = 1, header = T,check.names=F)
# DEG1 <- DEG%>%rownames_to_column("SYMBOL")
# symbol <- merge(Gene,DEG1,by="SYMBOL",all.x=T)%>%dplyr::select(SYMBOL,logFC,ENTREZID)
# 
# colnames(symbol)[1] <- "gene"
# genelist <- data.frame(ID = symbol$gene, logFC = symbol$logFC)
# genelist <- genelist[!duplicated(genelist$ID), ]
# genelist$logFC <- as.numeric(genelist$logFC)
# #rownames(genelist)=genelist[,1]
# 
# circ <- circle_dat(ko1, genelist)
# head(circ)

# pdf(file="fig3-2B.GO_circ.pdf",width = 11,height = 5)
# GOCircle(circ,rad1=2.5,rad2=3.5,label.size=4,nsub=7)
# dev.off()
# 
# #小弦图
# library(enrichplot)
# pdf(file="01_mRNA/fig2-1B.KEGG_DEmRNA_circ.pdf",width = 10,height = 8)
# cnetplot(kegg,showCategory = 5,
#          circular = TRUE,
#          colorEdge = TRUE,
#          node_label ="all", ## category | gene | all | none
#          #cex_category = 5,
#          cex_gene = 0.5,
#          #layout = "gem",
#          cex_label_category = 1
# )
# dev.off()

# #KEGG弦图
# #BiocManager::install("GOplot")
# library(GOplot)
# eko=read.table("KEGG_venn_enrich.csv", header = T,sep=",",check.names=F)       #读取kegg富集结果文件
# ko=data.frame(Category = "All",ID = eko$ID,Term = eko$Description, Genes = gsub("/", ", ", eko$geneID), adj_pval = eko$p.adjust)
# ko1 <- ko[c(1:8),]
# #ko1 <- ko[c(9,12,13,5,14,17),]
# 
# 
# 
# #DEG <- read.csv("../2.DEG/diffSig_FC0.5_padj0.05.csv",row.names = 1, header = T,check.names=F)
# #colnames(DEG)[2] <- "logFC"
# #DEG1 <- DEG%>%rownames_to_column("SYMBOL")
# # DEG1 <- DEG
# # DEG1$SYMBOL <- rownames(DEG1)
# # DEG1 <- DEG1%>%select(SYMBOL,everything())
# Gene1 <- ko1 %>% as_tibble() %>% 
#   separate_rows("Genes", sep = ", ")
# Gene1 <- Gene1[!duplicated(Gene1$Genes), ]%>%select(Genes)
# Gene2 <- Gene[which(Gene$SYMBOL%in%Gene1$Genes),]
# Gene2$logFC <- 0
# #Gene2 <- merge(Gene1,Gene,by="row.names");
# #symbol <- merge(Gene2,DEG1,by="SYMBOL",all.x=T)%>%dplyr::select(SYMBOL,logFC=log2FoldChange,ENTREZID)
# symbol <- Gene2%>%dplyr::select(SYMBOL,logFC,ENTREZID)
# 
# colnames(symbol)[1] <- "gene"
# genelist <- data.frame(ID = symbol$gene, logFC = symbol$logFC)
# genelist <- genelist[!duplicated(genelist$ID), ]
# genelist$logFC <- as.numeric(genelist$logFC)
# #rownames(genelist)=genelist[,1]
# 
# circ <- circle_dat(ko1, genelist)
# termNum = nrow(ko1)                                     #限定term数目
# geneNum = nrow(genelist)                        #限定基因数目
# 
# chord <- chord_dat(circ, genelist[1:geneNum,], ko1$Term)
# chord <- as.data.frame(chord)
# chord$logFC <- "0"
# mycolor <- c("#4DBBD5FF","#F39B7FFF","#F781BF","#752995","#8491B4FF","#3C5488FF","#00A087FF","#A65628") #,"#8491B4FF","#752995","#00A087FF","#A65628","#F781BF","#752995","#E64B35FF","#00A087FF"
# pdf(file="fig3-2B.KEGG_circ.pdf",width = 6,height = 7.2)
# GOChord(chord, 
#         space = 0.01,           #基因之间的间距
#         gene.order = 'logFC',    #按照logFC值对基因排序
#         gene.space = 0.25,       #基因名跟圆圈的相对距离
#         gene.size = 4,           #基因名字体大小 
#         border.size = 0.1,       #线条粗细
#         process.label = 7.5,
#         ribbon.col=mycolor
# )     #term字体大小
# dev.off()
#2.2 DE-lncRNA####
library(psych)
library(ggcor)
library(org.Hs.eg.db)
library(clusterProfiler)
library(pathview)
library(enrichplot)
library(dplyr)
library(DOSE)
library(stringr)
library(tidyr)
library(tidyverse)
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/02_Enrich/")
dir.create("02_lncRNA")
lnc_exp <- read.csv("../../01_data/01_NN/lncRNA/mRNA&lncRNA_FPKM.csv",row.names =1,check.names = F)
DEmRNA <- read.csv("../01_DEG/mRNA/diffSig_mRNA_FC0.5_pvalue0.05.csv",row.names =1,check.names = F)
DElncRNA <- read.csv("../01_DEG/lncRNA/diffSig_lncRNA_FC0.5_pvalue0.05.csv",row.names =1,check.names = F)

DEmRNA_exp <- data.frame(t(lnc_exp[rownames(lnc_exp)%in%rownames(DEmRNA),]),check.names = F)
DElncRNA_exp <- data.frame(t(lnc_exp[rownames(lnc_exp)%in%rownames(DElncRNA),]),check.names = F)

cor1 <- corr.test(DEmRNA_exp, DElncRNA_exp,method="spearman")
cor2 <- cor1%>% as_cor_tbl() %>%  dplyr::select(DEmRNA = .row.names, DElncRNA = .col.names, r, p.value)
write.csv(cor2,"02_lncRNA/DElncRNA_DEmRNA_cor.csv",row.names = F)

cor0.8 <- subset(cor2,abs(r)>0.8&p.value<0.05)
length(table(cor0.8$DEmRNA)) #492個
length(table(cor0.8$DElncRNA)) #46個
write.csv(cor0.8,"02_lncRNA/DElncRNA_DEmRNA_cor0.8.csv",row.names = F)

DEmRNA_cor <- cor0.8%>% distinct(DEmRNA)
write.csv(DEmRNA_cor,"02_lncRNA/DEmRNA(DElncRNAcor).csv",row.names = F)

##读取数据并处理
inter_gene <- DEmRNA_cor$DEmRNA
Gene = clusterProfiler::bitr(inter_gene,fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")  #将SYMBOL转换为ENTREZID
Gene <- na.omit(Gene)  #去除未能成功转换的
#GO富集分析
ego<-enrichGO(gene=Gene$ENTREZID, 
              OrgDb=org.Hs.eg.db, 
              keyType='ENTREZID', 
              ont="ALL", 
              pAdjustMethod="none", 
              pvalueCutoff=0.05, 
              qvalueCutoff=1, 
              readable=TRUE)
ego <- setReadable(ego, 'org.Hs.eg.db', 'ENTREZID')
ego1 <- as.data.frame(ego) #542
write.csv(as.data.frame(ego),"02_lncRNA/GO_DE-lncRNA_enrich.csv",row.names =F)
sum(ego$ONTOLOGY=="BP") #415
sum(ego$ONTOLOGY=="CC") #74
sum(ego$ONTOLOGY=="MF") #53

#棒棒糖图
library(ggpubr)

dat <- read.csv("02_lncRNA/GO_DE-lncRNA_enrich.csv")
#dat <- enrich_circle_data #[,c(1:4)]
colnames(dat)
colnames(dat)[1] <- 'group'
# 挑选前25行数据绘制
# dat <- dat %>% filter(row_number() <= 25)
# # 挑选P值最小的前25行数据绘制
# dat <- dat %>% arrange(pvalue) %>% filter(row_number() <= 25)
# 挑选每组的前8个
dat <- dat %>%
  dplyr::group_by(group) %>%
  filter(row_number() <= 8)
dat$group <- as.factor(dat$group) # 固定顺序
# dat$Description[21]
# dat[dat=="oxidoreductase activity, acting on paired donors, with oxidation of a pair of donors resulting in the reduction of molecular oxygen to two molecules of water"] <- "oxidoreductase activity"
# dat[dat=="oxidoreductase activity, acting on NAD(P)H, heme protein as acceptor"] <- "oxidoreductase activity,acting on NAD(P)H"
# dat[dat=="oxidoreductase activity, acting on paired donors, with incorporation or reduction of molecular oxygen"] <- "oxidoreductase activity,acting on paired donors"

#dat <- dat %>% dplyr::group_by(group)  %>% arrange(desc(Count)) %>% arrange(group) # 将数据根据分组进行排序

top.mar=0.2
right.mar=0.2
bottom.mar=0.2
left.mar=0.2

#隐藏坐标轴轴，并对字体样式、颜色、刻度长度等进行限定；
mytheme1<-theme_classic()+
  theme(text=element_text(family = "sans",colour ="gray30",size = 12),
        axis.line = element_blank(),
        axis.ticks = element_line(size = 0.6,colour = "gray30"),
        axis.ticks.length = unit(1.5,units = "mm"),
        plot.margin=unit(x=c(top.mar,right.mar,bottom.mar,left.mar),
                         units="inches"))
mycolor <- c("#4DBBD5FF","#8491B4FF","#F39B7FFF","#ff5a20","#ff1620","#752995")
scolor <- mycolor[3:5]


colnames(dat)
p5 <- ggdotchart(dat, x = "Description", y = "Count",
                 color = "group",
                 dot.size=6,
                 palette = mycolor,
                 add = "segments",
                 sorting = "descending",
                 group ="group",
                 label = "Count",
                 font.label = list(color = "white",face = "bold",
                                   size = 9,
                                   vjust = 0.5),
                 xlab = "",
                 ylab = "Count",
                 x.text.col=TRUE,
                 add.params = list(color = "group", size = 1),
                 ggtheme = mytheme1)+
  scale_x_discrete(limits=dat$Description)+ #对x轴按照之前样品的顺序排序
  theme(axis.text.x=element_text(size = 14))
pdf(file = "02_lncRNA/fig2-2A.GO_DE-lncRNA_plot.pdf",width=9,height=9,onefile=FALSE)
ggpar(p5,legend.title = "")
dev.off()

# #圈图
# library(GOplot)
# eko=read.table("GO_venn_enrich.csv", header = T,sep=",",check.names=F)       #读取kegg富集结果文件
# ko=data.frame(Category = "All",ID = eko$ID,Term = eko$Description, Genes = gsub("/", ", ", eko$geneID), adj_pval = eko$p.adjust)
# ko1 <- ko[c(1:8),]
# 
# DEG <- read.csv("../1.DEG/diffSig_FC1_padj0.05.csv",row.names = 1, header = T,check.names=F)
# DEG1 <- DEG%>%rownames_to_column("SYMBOL")
# symbol <- merge(Gene,DEG1,by="SYMBOL",all.x=T)%>%dplyr::select(SYMBOL,logFC,ENTREZID)
# 
# colnames(symbol)[1] <- "gene"
# genelist <- data.frame(ID = symbol$gene, logFC = symbol$logFC)
# genelist <- genelist[!duplicated(genelist$ID), ]
# genelist$logFC <- as.numeric(genelist$logFC)
# #rownames(genelist)=genelist[,1]
# 
# circ <- circle_dat(ko1, genelist)
# head(circ)
# 
# pdf(file="fig3-2B.GO_circ.pdf",width = 11,height = 5)
# GOCircle(circ,rad1=2.5,rad2=3.5,label.size=4,nsub=7)
# dev.off()


##KEGG富集分析
R.utils::setOption("clusterProfiler.download.method", "auto") 
kegg <- enrichKEGG(gene=Gene$ENTREZID, 
                   organism = 'hsa',
                   keyType = 'kegg',
                   pvalueCutoff =0.05, 
                   qvalueCutoff=1,
                   pAdjustMethod = 'none'
)
kegg <- setReadable(kegg, 'org.Hs.eg.db', 'ENTREZID')
kegg1 <- as.data.frame(kegg) #15
write.csv(as.data.frame(kegg),"02_lncRNA/KEGG_DE-lncRNA_enrich.csv",row.names =F)

# #1.方块图
# library(treemap)
# data <- read.csv("01_mRNA/KEGG_DE-mRNA_enrich.csv",  header = T)
# data <- arrange(data,pvalue)
# data1 <- data[c(1:15),]
# pdf(file = "01_mRNA/fig2-1B.KEGG_DEmRNA_treemap_plot.pdf",width=8,height=6,onefile=FALSE)
# treemap(data1,
#         index="Description", #指定分组的列
#         vSize="Count", #指定面积大小的列
#         vColor="pvalue", #指定颜色深浅的列
#         type="value", #指定颜色填充数据的类型
#         palette='-Reds',
#         #palette='Set3',
#         fontsize.labels=c(10, 10), #设置标签字体大小
#         align.labels=list(c("center", "center"), c("left", "top")), #设置标签对齐的方式
#         border.col="black", #设置边框的颜色
#         border.lwds=c(2,2)#设置边框的线条的宽度
# )
# dev.off()


#小弦图
library(enrichplot)
pdf(file="02_lncRNA/fig2-2B.KEGG_DElncRNA_circ.pdf",width = 11,height = 8)
cnetplot(kegg,showCategory = 5,
         circular = TRUE,
         colorEdge = TRUE,
         node_label ="all", ## category | gene | all | none
         #cex_category = 5,
         cex_gene = 0.5,
         #layout = "gem",
         cex_label_category = 1
)
dev.off()
save.image("../Rdata/02_02_lncRNA_Enrich.Rdata")
# #八卦图
# library(GOplot)
# ego=read.table("GO_venn_enrich.csv", header = T,sep=",",check.names=F)       #读取kegg富集结果文件
# ko=data.frame(Category = "All",ID = ego$ID,Term = ego$Description, Genes = gsub("/", ", ", ego$geneID), adj_pval = ego$p.adjust)
# ko1 <- ko[c(1:8),]
# 
# DEG <- read.csv("../1.DEG/diffSig_FC1_padj0.05.csv",row.names = 1, header = T,check.names=F)
# DEG1 <- DEG%>%rownames_to_column("SYMBOL")
# symbol <- merge(Gene,DEG1,by="SYMBOL",all.x=T)%>%dplyr::select(SYMBOL,logFC,ENTREZID)
# 
# colnames(symbol)[1] <- "gene"
# genelist <- data.frame(ID = symbol$gene, logFC = symbol$logFC)
# genelist <- genelist[!duplicated(genelist$ID), ]
# genelist$logFC <- as.numeric(genelist$logFC)
# #rownames(genelist)=genelist[,1]
# 
# circ <- circle_dat(ko1, genelist)
# head(circ)

# pdf(file="fig3-2B.GO_circ.pdf",width = 11,height = 5)
# GOCircle(circ,rad1=2.5,rad2=3.5,label.size=4,nsub=7)
# dev.off()
# 


# #KEGG弦图
# #BiocManager::install("GOplot")
# library(GOplot)
# eko=read.table("KEGG_venn_enrich.csv", header = T,sep=",",check.names=F)       #读取kegg富集结果文件
# ko=data.frame(Category = "All",ID = eko$ID,Term = eko$Description, Genes = gsub("/", ", ", eko$geneID), adj_pval = eko$p.adjust)
# ko1 <- ko[c(1:8),]
# #ko1 <- ko[c(9,12,13,5,14,17),]
# 
# 
# 
# #DEG <- read.csv("../2.DEG/diffSig_FC0.5_padj0.05.csv",row.names = 1, header = T,check.names=F)
# #colnames(DEG)[2] <- "logFC"
# #DEG1 <- DEG%>%rownames_to_column("SYMBOL")
# # DEG1 <- DEG
# # DEG1$SYMBOL <- rownames(DEG1)
# # DEG1 <- DEG1%>%select(SYMBOL,everything())
# Gene1 <- ko1 %>% as_tibble() %>% 
#   separate_rows("Genes", sep = ", ")
# Gene1 <- Gene1[!duplicated(Gene1$Genes), ]%>%select(Genes)
# Gene2 <- Gene[which(Gene$SYMBOL%in%Gene1$Genes),]
# Gene2$logFC <- 0
# #Gene2 <- merge(Gene1,Gene,by="row.names");
# #symbol <- merge(Gene2,DEG1,by="SYMBOL",all.x=T)%>%dplyr::select(SYMBOL,logFC=log2FoldChange,ENTREZID)
# symbol <- Gene2%>%dplyr::select(SYMBOL,logFC,ENTREZID)
# 
# colnames(symbol)[1] <- "gene"
# genelist <- data.frame(ID = symbol$gene, logFC = symbol$logFC)
# genelist <- genelist[!duplicated(genelist$ID), ]
# genelist$logFC <- as.numeric(genelist$logFC)
# #rownames(genelist)=genelist[,1]
# 
# circ <- circle_dat(ko1, genelist)
# termNum = nrow(ko1)                                     #限定term数目
# geneNum = nrow(genelist)                        #限定基因数目
# 
# chord <- chord_dat(circ, genelist[1:geneNum,], ko1$Term)
# chord <- as.data.frame(chord)
# chord$logFC <- "0"
# mycolor <- c("#4DBBD5FF","#F39B7FFF","#F781BF","#752995","#8491B4FF","#3C5488FF","#00A087FF","#A65628") #,"#8491B4FF","#752995","#00A087FF","#A65628","#F781BF","#752995","#E64B35FF","#00A087FF"
# pdf(file="fig3-2B.KEGG_circ.pdf",width = 6,height = 7.2)
# GOChord(chord, 
#         space = 0.01,           #基因之间的间距
#         gene.order = 'logFC',    #按照logFC值对基因排序
#         gene.space = 0.25,       #基因名跟圆圈的相对距离
#         gene.size = 4,           #基因名字体大小 
#         border.size = 0.1,       #线条粗细
#         process.label = 7.5,
#         ribbon.col=mycolor
# )     #term字体大小
# dev.off()

#2.3 DE-circRNA####
library(psych)
library(ggcor)
library(org.Hs.eg.db)
library(clusterProfiler)
library(pathview)
library(enrichplot)
library(dplyr)
library(DOSE)
library(stringr)
library(tidyr)
library(tidyverse)
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/02_Enrich/")
dir.create("03_circRNA")
mRNA_exp <- read.csv("../../01_data/01_NN/lncRNA/mRNA&lncRNA_FPKM.csv",row.names =1,check.names = F)
circ_exp <- read.csv("../../01_data/01_NN/circRNA/circRNA_FPKM.csv",row.names =1,check.names = F)
DEmRNA <- read.csv("../01_DEG/mRNA/diffSig_mRNA_FC0.5_pvalue0.05.csv",row.names =1,check.names = F)
DEcircRNA <- read.csv("../01_DEG/circRNA/diffSig_circRNA_FC0.5_pvalue0.05.csv",row.names =1,check.names = F)

DEmRNA_exp <- data.frame(t(mRNA_exp[rownames(mRNA_exp)%in%rownames(DEmRNA),]),check.names = F)
DEcircRNA_exp <- data.frame(t(circ_exp[rownames(circ_exp)%in%rownames(DEcircRNA),]),check.names = F)

cor1 <- corr.test(DEmRNA_exp, DEcircRNA_exp,method="spearman")
cor2 <- cor1%>% as_cor_tbl() %>%  dplyr::select(DEmRNA = .row.names, DEcircRNA = .col.names, r, p.value)
write.csv(cor2,"03_circRNA/DEcircRNA_DEmRNA_cor.csv",row.names = F)

cor0.8 <- subset(cor2,abs(r)>0.8&p.value<0.05)
length(table(cor0.8$DEmRNA)) #134個
length(table(cor0.8$DEcircRNA)) #26個
write.csv(cor0.8,"03_circRNA/DEcircRNA_DEmRNA_cor0.8.csv",row.names = F)

DEmRNA_cor <- cor0.8%>% distinct(DEmRNA)
write.csv(DEmRNA_cor,"03_circRNA/DEmRNA(DEcircRNAcor).csv",row.names = F)

##读取数据并处理
inter_gene <- DEmRNA_cor$DEmRNA
Gene = clusterProfiler::bitr(inter_gene,fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")  #将SYMBOL转换为ENTREZID
Gene <- na.omit(Gene)  #去除未能成功转换的
#GO富集分析
ego<-enrichGO(gene=Gene$ENTREZID, 
              OrgDb=org.Hs.eg.db, 
              keyType='ENTREZID', 
              ont="ALL", 
              pAdjustMethod="none", 
              pvalueCutoff=0.05, 
              qvalueCutoff=1, 
              readable=TRUE)
ego <- setReadable(ego, 'org.Hs.eg.db', 'ENTREZID')
ego1 <- as.data.frame(ego) #256
write.csv(as.data.frame(ego),"03_circRNA/GO_DE-circRNA_enrich.csv",row.names =F)
sum(ego$ONTOLOGY=="BP") #199
sum(ego$ONTOLOGY=="CC") #23
sum(ego$ONTOLOGY=="MF") #34

#棒棒糖图
library(ggpubr)

dat <- read.csv("03_circRNA/GO_DE-circRNA_enrich.csv")
#dat <- enrich_circle_data #[,c(1:4)]
colnames(dat)
colnames(dat)[1] <- 'group'
# 挑选前25行数据绘制
# dat <- dat %>% filter(row_number() <= 25)
# # 挑选P值最小的前25行数据绘制
# dat <- dat %>% arrange(pvalue) %>% filter(row_number() <= 25)
# 挑选每组的前8个
dat <- dat %>%
  dplyr::group_by(group) %>%
  filter(row_number() <= 8)
dat$group <- as.factor(dat$group) # 固定顺序
# dat$Description[21]
# dat[dat=="oxidoreductase activity, acting on paired donors, with oxidation of a pair of donors resulting in the reduction of molecular oxygen to two molecules of water"] <- "oxidoreductase activity"
# dat[dat=="oxidoreductase activity, acting on NAD(P)H, heme protein as acceptor"] <- "oxidoreductase activity,acting on NAD(P)H"
# dat[dat=="oxidoreductase activity, acting on paired donors, with incorporation or reduction of molecular oxygen"] <- "oxidoreductase activity,acting on paired donors"

#dat <- dat %>% dplyr::group_by(group)  %>% arrange(desc(Count)) %>% arrange(group) # 将数据根据分组进行排序

top.mar=0.2
right.mar=0.2
bottom.mar=0.2
left.mar=0.2

#隐藏坐标轴轴，并对字体样式、颜色、刻度长度等进行限定；
mytheme1<-theme_classic()+
  theme(text=element_text(family = "sans",colour ="gray30",size = 12),
        axis.line = element_blank(),
        axis.ticks = element_line(size = 0.6,colour = "gray30"),
        axis.ticks.length = unit(1.5,units = "mm"),
        plot.margin=unit(x=c(top.mar,right.mar,bottom.mar,left.mar),
                         units="inches"))
mycolor <- c("#4DBBD5FF","#8491B4FF","#F39B7FFF","#ff5a20","#ff1620","#752995")
scolor <- mycolor[3:5]


colnames(dat)
p5 <- ggdotchart(dat, x = "Description", y = "Count",
                 color = "group",
                 dot.size=6,
                 palette = mycolor,
                 add = "segments",
                 sorting = "descending",
                 group ="group",
                 label = "Count",
                 font.label = list(color = "white",face = "bold",
                                   size = 9,
                                   vjust = 0.5),
                 xlab = "",
                 ylab = "Count",
                 x.text.col=TRUE,
                 add.params = list(color = "group", size = 1),
                 ggtheme = mytheme1)+
  scale_x_discrete(limits=dat$Description)+ #对x轴按照之前样品的顺序排序
  theme(axis.text.x=element_text(size = 14))
pdf(file = "03_circRNA/fig2-3A.GO_DE-circRNA_plot.pdf",width=9,height=9,onefile=FALSE)
ggpar(p5,legend.title = "")
dev.off()

# #圈图
# library(GOplot)
# eko=read.table("GO_venn_enrich.csv", header = T,sep=",",check.names=F)       #读取kegg富集结果文件
# ko=data.frame(Category = "All",ID = eko$ID,Term = eko$Description, Genes = gsub("/", ", ", eko$geneID), adj_pval = eko$p.adjust)
# ko1 <- ko[c(1:8),]
# 
# DEG <- read.csv("../1.DEG/diffSig_FC1_padj0.05.csv",row.names = 1, header = T,check.names=F)
# DEG1 <- DEG%>%rownames_to_column("SYMBOL")
# symbol <- merge(Gene,DEG1,by="SYMBOL",all.x=T)%>%dplyr::select(SYMBOL,logFC,ENTREZID)
# 
# colnames(symbol)[1] <- "gene"
# genelist <- data.frame(ID = symbol$gene, logFC = symbol$logFC)
# genelist <- genelist[!duplicated(genelist$ID), ]
# genelist$logFC <- as.numeric(genelist$logFC)
# #rownames(genelist)=genelist[,1]
# 
# circ <- circle_dat(ko1, genelist)
# head(circ)
# 
# pdf(file="fig3-2B.GO_circ.pdf",width = 11,height = 5)
# GOCircle(circ,rad1=2.5,rad2=3.5,label.size=4,nsub=7)
# dev.off()


##KEGG富集分析
R.utils::setOption("clusterProfiler.download.method", "auto") 
kegg <- enrichKEGG(gene=Gene$ENTREZID, 
                   organism = 'hsa',
                   keyType = 'kegg',
                   pvalueCutoff =0.05, 
                   qvalueCutoff=1,
                   pAdjustMethod = 'none'
)
kegg <- setReadable(kegg, 'org.Hs.eg.db', 'ENTREZID')
kegg1 <- as.data.frame(kegg) #53
write.csv(as.data.frame(kegg),"03_circRNA/KEGG_DE-circRNA_enrich.csv",row.names =F)

# #1.方块图
# library(treemap)
# data <- read.csv("01_mRNA/KEGG_DE-mRNA_enrich.csv",  header = T)
# data <- arrange(data,pvalue)
# data1 <- data[c(1:15),]
# pdf(file = "01_mRNA/fig2-1B.KEGG_DEmRNA_treemap_plot.pdf",width=8,height=6,onefile=FALSE)
# treemap(data1,
#         index="Description", #指定分组的列
#         vSize="Count", #指定面积大小的列
#         vColor="pvalue", #指定颜色深浅的列
#         type="value", #指定颜色填充数据的类型
#         palette='-Reds',
#         #palette='Set3',
#         fontsize.labels=c(10, 10), #设置标签字体大小
#         align.labels=list(c("center", "center"), c("left", "top")), #设置标签对齐的方式
#         border.col="black", #设置边框的颜色
#         border.lwds=c(2,2)#设置边框的线条的宽度
# )
# dev.off()


#小弦图
library(enrichplot)
pdf(file="03_circRNA/fig2-3B.KEGG_DEcircRNA_circ.pdf",width = 11,height = 8)
cnetplot(kegg,showCategory = 5,
         circular = TRUE,
         colorEdge = TRUE,
         node_label ="all", ## category | gene | all | none
         #cex_category = 5,
         cex_gene = 0.5,
         #layout = "gem",
         cex_label_category = 1
)
dev.off()
save.image("../Rdata/02_02_circRNA_Enrich.Rdata")
# #八卦图
# library(GOplot)
# ego=read.table("GO_venn_enrich.csv", header = T,sep=",",check.names=F)       #读取kegg富集结果文件
# ko=data.frame(Category = "All",ID = ego$ID,Term = ego$Description, Genes = gsub("/", ", ", ego$geneID), adj_pval = ego$p.adjust)
# ko1 <- ko[c(1:8),]
# 
# DEG <- read.csv("../1.DEG/diffSig_FC1_padj0.05.csv",row.names = 1, header = T,check.names=F)
# DEG1 <- DEG%>%rownames_to_column("SYMBOL")
# symbol <- merge(Gene,DEG1,by="SYMBOL",all.x=T)%>%dplyr::select(SYMBOL,logFC,ENTREZID)
# 
# colnames(symbol)[1] <- "gene"
# genelist <- data.frame(ID = symbol$gene, logFC = symbol$logFC)
# genelist <- genelist[!duplicated(genelist$ID), ]
# genelist$logFC <- as.numeric(genelist$logFC)
# #rownames(genelist)=genelist[,1]
# 
# circ <- circle_dat(ko1, genelist)
# head(circ)

# pdf(file="fig3-2B.GO_circ.pdf",width = 11,height = 5)
# GOCircle(circ,rad1=2.5,rad2=3.5,label.size=4,nsub=7)
# dev.off()
# 


# #KEGG弦图
# #BiocManager::install("GOplot")
# library(GOplot)
# eko=read.table("KEGG_venn_enrich.csv", header = T,sep=",",check.names=F)       #读取kegg富集结果文件
# ko=data.frame(Category = "All",ID = eko$ID,Term = eko$Description, Genes = gsub("/", ", ", eko$geneID), adj_pval = eko$p.adjust)
# ko1 <- ko[c(1:8),]
# #ko1 <- ko[c(9,12,13,5,14,17),]
# 
# 
# 
# #DEG <- read.csv("../2.DEG/diffSig_FC0.5_padj0.05.csv",row.names = 1, header = T,check.names=F)
# #colnames(DEG)[2] <- "logFC"
# #DEG1 <- DEG%>%rownames_to_column("SYMBOL")
# # DEG1 <- DEG
# # DEG1$SYMBOL <- rownames(DEG1)
# # DEG1 <- DEG1%>%select(SYMBOL,everything())
# Gene1 <- ko1 %>% as_tibble() %>% 
#   separate_rows("Genes", sep = ", ")
# Gene1 <- Gene1[!duplicated(Gene1$Genes), ]%>%select(Genes)
# Gene2 <- Gene[which(Gene$SYMBOL%in%Gene1$Genes),]
# Gene2$logFC <- 0
# #Gene2 <- merge(Gene1,Gene,by="row.names");
# #symbol <- merge(Gene2,DEG1,by="SYMBOL",all.x=T)%>%dplyr::select(SYMBOL,logFC=log2FoldChange,ENTREZID)
# symbol <- Gene2%>%dplyr::select(SYMBOL,logFC,ENTREZID)
# 
# colnames(symbol)[1] <- "gene"
# genelist <- data.frame(ID = symbol$gene, logFC = symbol$logFC)
# genelist <- genelist[!duplicated(genelist$ID), ]
# genelist$logFC <- as.numeric(genelist$logFC)
# #rownames(genelist)=genelist[,1]
# 
# circ <- circle_dat(ko1, genelist)
# termNum = nrow(ko1)                                     #限定term数目
# geneNum = nrow(genelist)                        #限定基因数目
# 
# chord <- chord_dat(circ, genelist[1:geneNum,], ko1$Term)
# chord <- as.data.frame(chord)
# chord$logFC <- "0"
# mycolor <- c("#4DBBD5FF","#F39B7FFF","#F781BF","#752995","#8491B4FF","#3C5488FF","#00A087FF","#A65628") #,"#8491B4FF","#752995","#00A087FF","#A65628","#F781BF","#752995","#E64B35FF","#00A087FF"
# pdf(file="fig3-2B.KEGG_circ.pdf",width = 6,height = 7.2)
# GOChord(chord, 
#         space = 0.01,           #基因之间的间距
#         gene.order = 'logFC',    #按照logFC值对基因排序
#         gene.space = 0.25,       #基因名跟圆圈的相对距离
#         gene.size = 4,           #基因名字体大小 
#         border.size = 0.1,       #线条粗细
#         process.label = 7.5,
#         ribbon.col=mycolor
# )     #term字体大小
# dev.off()

#2.4 DE-miRNA####
dir.create("D:/work/2023/2023.09/R2_NN-0129-3/02_result/02_Enrich/")
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/02_Enrich/")
dir.create("./03_miRNA")
#2.4.1 DE-miRNA-DE-mRNA网络####
library(data.table)
starbase<-fread("D:/work/文件/工具/ceRNA/ENCORI_mRNA_miRNA.txt") %>% as.data.frame()
starbase <- starbase[,c(2,4,12)]#,15:22
colnames(starbase)[1:3] <- c("miRNA","mRNA","clipExpNum")
miRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv",check.names = FALSE)
colnames(miRNA)[1] <- "miRNA"
#miRNA <- miRNA[!duplicated(miRNA$miRNA), ]
miRNA <- miRNA%>%dplyr::select(miRNA)
result_starbase <- merge(starbase,miRNA,by="miRNA",all=F)
# miRNA <- rownames(miRNA)
# result_starbase <- starbase[starbase$miRNA%in%rownames(miRNA),]
length(table(result_starbase$miRNA))

result_starbase1 <- result_starbase[result_starbase$clipExpNum>10,]
result_starbase1 <- result_starbase1%>% distinct(miRNA, mRNA,.keep_all = TRUE) #去重复
length(table(result_starbase1$miRNA))
length(table(result_starbase1$mRNA))
write.csv(result_starbase1,file="./03_miRNA/starbase_miRNA_mRNA.csv",row.names=F)

#miTarbase和starbase取交集
miRWalk <- read.csv("03_miRNA/miRWalk_miRNA_Targets.csv")
#table(substr(miRWalk$validated,1,3))
#miRWalk <- subset(miRWalk,substr(miRWalk$validated,1,3)=="MIR") #经过数据库验证的
miRWalk <- miRWalk[,c(1,3)]
colnames(miRWalk) <- c("miRNA","mRNA")
miRWalk <- miRWalk%>% distinct(miRNA, mRNA,.keep_all = TRUE) #去重复
length(table(miRWalk$miRNA))
length(table(miRWalk$mRNA))
starbase<-paste(result_starbase1[,1],result_starbase1[,2],sep="_")
length(table(starbase))
miRWalk1 <- paste(miRWalk[,1],miRWalk[,2],sep="_")
length(table(miRWalk1))
venn_list1<-list(starbase=starbase,miRWalk1=miRWalk1)
total2<-Reduce(f = intersect,x = venn_list1)
total2<-matrix(unlist(strsplit(total2,"_")),,2,byrow = T) %>% as.data.frame()
colnames(total2)<-c("miRNA","mRNA")
total2 <- total2%>% distinct(miRNA, mRNA,.keep_all = TRUE) #去重复
length(unique(total2$mRNA))
length(unique(total2$miRNA))
write.csv(total2,file="03_miRNA/starbase&miRWalk_miRNA_mRNA.csv",row.names=F,quote = F)


DEmRNA <- read.csv("../01_DEG/mRNA/diffSig_mRNA_FC0.5_pvalue0.05.csv")
colnames(DEmRNA)[1] <- c("mRNA")
DEmRNA <- DEmRNA%>%dplyr::select(mRNA,mRNA_FC=log2FoldChange)

mRNA <- merge(DEmRNA,total2,by="mRNA")
mRNA <- mRNA%>%dplyr::select(mRNA,mRNA_FC,miRNA)
mRNA1 <- mRNA %>% distinct(mRNA, miRNA,.keep_all = TRUE) #去除重复
#miRNA <- miRNA[!duplicated(a$symbol),]
length(table(mRNA1$miRNA))
length(table(mRNA1$mRNA))

DEmiRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv")
colnames(DEmiRNA)[1] <- c("miRNA")
DEmiRNA <- DEmiRNA%>%dplyr::select(miRNA,miRNA_FC=log2FoldChange)

miRNA_mRNA <- merge(mRNA1,DEmiRNA,by="miRNA")%>%dplyr::select(miRNA,miRNA_FC,mRNA,mRNA_FC)
write.table(miRNA_mRNA,"03_miRNA/miRNA_mRNA_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
write.csv(miRNA_mRNA,"03_miRNA/miRNA_mRNA_FC.csv",row.names = F,quote = F)

miRNA_mRNA_op <- subset(miRNA_mRNA,(miRNA_mRNA$mRNA_FC>0&miRNA_mRNA$miRNA_FC<0)|(miRNA_mRNA$mRNA_FC<0&miRNA_mRNA$miRNA_FC>0))
length(table(miRNA_mRNA_op$mRNA))
length(table(miRNA_mRNA_op$miRNA))
write.table(miRNA_mRNA_op,"03_miRNA/miRNA_mRNA_op_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
write.csv(miRNA_mRNA_op,"03_miRNA/miRNA_mRNA_op_FC.csv",row.names = F,quote = F)

#2.4.2 Enrich####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/02_Enrich/")
mRNA <- read.csv("04_miRNA/miRNA_mRNA_op_FC.csv")%>% distinct(mRNA)
##读取数据并处理
inter_gene <- mRNA$mRNA
Gene = clusterProfiler::bitr(inter_gene,fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")  #将SYMBOL转换为ENTREZID
Gene <- na.omit(Gene)  #去除未能成功转换的
#GO富集分析
ego<-enrichGO(gene=Gene$ENTREZID, 
              OrgDb=org.Hs.eg.db, 
              keyType='ENTREZID', 
              ont="ALL", 
              pAdjustMethod="none", 
              pvalueCutoff=0.05, 
              qvalueCutoff=1, 
              readable=TRUE)
ego <- setReadable(ego, 'org.Hs.eg.db', 'ENTREZID')
ego1 <- as.data.frame(ego) #370
write.csv(as.data.frame(ego),"04_miRNA/GO_DE-miRNA_enrich.csv",row.names =F)
sum(ego$ONTOLOGY=="BP") #286
sum(ego$ONTOLOGY=="CC") #40
sum(ego$ONTOLOGY=="MF") #44

#棒棒糖图
library(ggpubr)

dat <- read.csv("04_miRNA/GO_DE-miRNA_enrich.csv")
#dat <- enrich_circle_data #[,c(1:4)]
colnames(dat)
colnames(dat)[1] <- 'group'
# 挑选前25行数据绘制
# dat <- dat %>% filter(row_number() <= 25)
# # 挑选P值最小的前25行数据绘制
# dat <- dat %>% arrange(pvalue) %>% filter(row_number() <= 25)
# 挑选每组的前8个
dat <- dat %>%
  dplyr::group_by(group) %>%
  filter(row_number() <= 8)
dat$group <- as.factor(dat$group) # 固定顺序
# dat$Description[21]
# dat[dat=="oxidoreductase activity, acting on paired donors, with oxidation of a pair of donors resulting in the reduction of molecular oxygen to two molecules of water"] <- "oxidoreductase activity"
# dat[dat=="oxidoreductase activity, acting on NAD(P)H, heme protein as acceptor"] <- "oxidoreductase activity,acting on NAD(P)H"
# dat[dat=="oxidoreductase activity, acting on paired donors, with incorporation or reduction of molecular oxygen"] <- "oxidoreductase activity,acting on paired donors"

#dat <- dat %>% dplyr::group_by(group)  %>% arrange(desc(Count)) %>% arrange(group) # 将数据根据分组进行排序

top.mar=0.2
right.mar=0.2
bottom.mar=0.2
left.mar=0.2

#隐藏坐标轴轴，并对字体样式、颜色、刻度长度等进行限定；
mytheme1<-theme_classic()+
  theme(text=element_text(family = "sans",colour ="gray30",size = 12),
        axis.line = element_blank(),
        axis.ticks = element_line(size = 0.6,colour = "gray30"),
        axis.ticks.length = unit(1.5,units = "mm"),
        plot.margin=unit(x=c(top.mar,right.mar,bottom.mar,left.mar),
                         units="inches"))
mycolor <- c("#4DBBD5FF","#8491B4FF","#F39B7FFF","#ff5a20","#ff1620","#752995")
scolor <- mycolor[3:5]


colnames(dat)
p5 <- ggdotchart(dat, x = "Description", y = "Count",
                 color = "group",
                 dot.size=6,
                 palette = mycolor,
                 add = "segments",
                 sorting = "descending",
                 group ="group",
                 label = "Count",
                 font.label = list(color = "white",face = "bold",
                                   size = 9,
                                   vjust = 0.5),
                 xlab = "",
                 ylab = "Count",
                 x.text.col=TRUE,
                 add.params = list(color = "group", size = 1),
                 ggtheme = mytheme1)+
  scale_x_discrete(limits=dat$Description)+ #对x轴按照之前样品的顺序排序
  theme(axis.text.x=element_text(size = 14))
pdf(file = "04_miRNA/fig2-4A.GO_DE-miRNA_plot.pdf",width=9,height=9,onefile=FALSE)
ggpar(p5,legend.title = "")
dev.off()


##KEGG富集分析
R.utils::setOption("clusterProfiler.download.method", "auto") 
kegg <- enrichKEGG(gene=Gene$ENTREZID, 
                   organism = 'hsa',
                   keyType = 'kegg',
                   pvalueCutoff =0.05, 
                   qvalueCutoff=1,
                   pAdjustMethod = 'none'
)
kegg <- setReadable(kegg, 'org.Hs.eg.db', 'ENTREZID')
kegg1 <- as.data.frame(kegg) #27
write.csv(as.data.frame(kegg),"04_miRNA/KEGG_DE-miRNA_enrich.csv",row.names =F)

# #1.方块图
# library(treemap)
# data <- read.csv("01_mRNA/KEGG_DE-mRNA_enrich.csv",  header = T)
# data <- arrange(data,pvalue)
# data1 <- data[c(1:15),]
# pdf(file = "01_mRNA/fig2-1B.KEGG_DEmRNA_treemap_plot.pdf",width=8,height=6,onefile=FALSE)
# treemap(data1,
#         index="Description", #指定分组的列
#         vSize="Count", #指定面积大小的列
#         vColor="pvalue", #指定颜色深浅的列
#         type="value", #指定颜色填充数据的类型
#         palette='-Reds',
#         #palette='Set3',
#         fontsize.labels=c(10, 10), #设置标签字体大小
#         align.labels=list(c("center", "center"), c("left", "top")), #设置标签对齐的方式
#         border.col="black", #设置边框的颜色
#         border.lwds=c(2,2)#设置边框的线条的宽度
# )
# dev.off()


#小弦图
library(enrichplot)
pdf(file="04_miRNA/fig2-4B.KEGG_DEmiRNA_circ.pdf",width = 11,height = 8)
cnetplot(kegg,showCategory = 5,
         circular = TRUE,
         colorEdge = TRUE,
         node_label ="all", ## category | gene | all | none
         #cex_category = 5,
         cex_gene = 0.5,
         #layout = "gem",
         cex_label_category = 1
)
dev.off()
save.image("../Rdata/02_02_miRNA_Enrich.Rdata")
# #3.1-1 DE-miRNA-DE-lncRNA网络(取交集，不行)####
# dir.create("D:/work/2023/2023.09/R2_NN-0129-3/02_result/03_miRNA_lncRNA/")
# setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/03_miRNA_lncRNA/")
# #dir.create("./03_miRNA")
# library(data.table)
# starbase<-fread("D:/work/文件/工具/ceRNA/ENCORI_miRNA_lncRNA.txt") %>% as.data.frame()
# starbase <- starbase[,c(2,4,12)]#,15:22
# colnames(starbase)[1:3] <- c("miRNA","lncRNA","clipExpNum")
# miRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv",check.names = FALSE)
# colnames(miRNA)[1] <- "miRNA"
# #miRNA <- miRNA[!duplicated(miRNA$miRNA), ]
# miRNA <- miRNA%>%dplyr::select(miRNA)
# result_starbase <- merge(starbase,miRNA,by="miRNA",all=F)
# # miRNA <- rownames(miRNA)
# # result_starbase <- starbase[starbase$miRNA%in%rownames(miRNA),]
# length(table(result_starbase$miRNA))
# 
# result_starbase1 <- result_starbase[result_starbase$clipExpNum>10,]
# result_starbase1 <- result_starbase1%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
# length(table(result_starbase1$miRNA))
# length(table(result_starbase1$lncRNA))
# write.csv(result_starbase1,file="starbase_miRNA_lncRNA.csv",row.names=F)
# 
# #miTarbase和starbase取交集
# miRNet <- read.csv("miRNet_miRNA_lncRNA.csv")
# #table(substr(miRNet$validated,1,3))
# #miRNet <- subset(miRNet,substr(miRNet$validated,1,3)=="MIR") #经过数据库验证的
# miRNet <- miRNet[,c(1,3)]
# colnames(miRNet) <- c("miRNA","lncRNA")
# miRNet <- miRNet%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
# length(table(miRNet$miRNA))
# length(table(miRNet$lncRNA))
# starbase<-paste(result_starbase1[,1],result_starbase1[,2],sep="_")
# length(table(starbase))
# miRNet1 <- paste(miRNet[,1],miRNet[,2],sep="_")
# length(table(miRNet1))
# venn_list1<-list(starbase=starbase,miRNet1=miRNet1)
# total2<-Reduce(f = intersect,x = venn_list1)
# total2<-matrix(unlist(strsplit(total2,"_")),,2,byrow = T) %>% as.data.frame()
# colnames(total2)<-c("miRNA","lncRNA")
# total2 <- total2%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
# length(unique(total2$lncRNA))
# length(unique(total2$miRNA))
# write.csv(total2,file="starbase&miRNet_miRNA_lncRNA.csv",row.names=F,quote = F)
# 
# 
# DElncRNA <- read.csv("../01_DEG/lncRNA/diffSig_lncRNA_FC0.5_pvalue0.05.csv")
# colnames(DElncRNA)[1] <- c("lncRNA")
# DElncRNA <- DElncRNA%>%dplyr::select(lncRNA,lncRNA_FC=log2FoldChange)
# 
# lncRNA <- merge(DElncRNA,total2,by="lncRNA")
# lncRNA <- lncRNA%>%dplyr::select(lncRNA,lncRNA_FC,miRNA)
# lncRNA1 <- lncRNA %>% distinct(lncRNA, miRNA,.keep_all = TRUE) #去除重复
# #miRNA <- miRNA[!duplicated(a$symbol),]
# length(table(lncRNA1$miRNA))
# length(table(lncRNA1$lncRNA))
# 
# DEmiRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv")
# colnames(DEmiRNA)[1] <- c("miRNA")
# DEmiRNA <- DEmiRNA%>%dplyr::select(miRNA,miRNA_FC=log2FoldChange)
# 
# miRNA_lncRNA <- merge(lncRNA1,DEmiRNA,by="miRNA")%>%dplyr::select(miRNA,miRNA_FC,lncRNA,lncRNA_FC)
# write.table(miRNA_lncRNA,"miRNA_lncRNA_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
# write.csv(miRNA_lncRNA,"miRNA_lncRNA_FC.csv",row.names = F,quote = F)
# 
# miRNA_lncRNA_op <- subset(miRNA_lncRNA,(miRNA_lncRNA$lncRNA_FC>0&miRNA_lncRNA$miRNA_FC<0)|(miRNA_lncRNA$lncRNA_FC<0&miRNA_lncRNA$miRNA_FC>0))
# length(table(miRNA_lncRNA_op$lncRNA))
# length(table(miRNA_lncRNA_op$miRNA))
# write.table(miRNA_lncRNA_op,"03_miRNA/miRNA_lncRNA_op_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
# write.csv(miRNA_lncRNA_op,"03_miRNA/miRNA_lncRNA_op_FC.csv",row.names = F,quote = F)
# 
# #3.1-2 DE-miRNA-DE-lncRNA网络(只用starbase)####
# dir.create("D:/work/2023/2023.09/R2_NN-0129-3/02_result/03_miRNA_lncRNA/")
# setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/03_miRNA_lncRNA/")
# #dir.create("./03_miRNA")
# library(data.table)
# starbase<-fread("D:/work/文件/工具/ceRNA/ENCORI_miRNA_lncRNA.txt") %>% as.data.frame()
# starbase <- starbase[,c(2,4,10)]#,15:22
# colnames(starbase)[1:3] <- c("miRNA","lncRNA","clipExpNum")
# miRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv",check.names = FALSE)
# colnames(miRNA)[1] <- "miRNA"
# #miRNA <- miRNA[!duplicated(miRNA$miRNA), ]
# miRNA <- miRNA%>%dplyr::select(miRNA)
# result_starbase <- merge(starbase,miRNA,by="miRNA",all=F)
# # miRNA <- rownames(miRNA)
# # result_starbase <- starbase[starbase$miRNA%in%rownames(miRNA),]
# length(table(result_starbase$miRNA))
# 
# result_starbase1 <- result_starbase[result_starbase$clipExpNum>0,]
# result_starbase1 <- result_starbase1%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
# length(table(result_starbase1$miRNA))
# length(table(result_starbase1$lncRNA))
# write.csv(result_starbase1,file="starbase_miRNA_lncRNA.csv",row.names=F)
# 
# # #miTarbase和starbase取交集
# # miRNet <- read.csv("miRNet_miRNA_lncRNA.csv")
# # #table(substr(miRNet$validated,1,3))
# # #miRNet <- subset(miRNet,substr(miRNet$validated,1,3)=="MIR") #经过数据库验证的
# # miRNet <- miRNet[,c(1,3)]
# # colnames(miRNet) <- c("miRNA","lncRNA")
# # miRNet <- miRNet%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
# # length(table(miRNet$miRNA))
# # length(table(miRNet$lncRNA))
# # starbase<-paste(result_starbase1[,1],result_starbase1[,2],sep="_")
# # length(table(starbase))
# # miRNet1 <- paste(miRNet[,1],miRNet[,2],sep="_")
# # length(table(miRNet1))
# # venn_list1<-list(starbase=starbase,miRNet1=miRNet1)
# # total2<-Reduce(f = intersect,x = venn_list1)
# # total2<-matrix(unlist(strsplit(total2,"_")),,2,byrow = T) %>% as.data.frame()
# # colnames(total2)<-c("miRNA","lncRNA")
# # total2 <- total2%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
# # length(unique(total2$lncRNA))
# # length(unique(total2$miRNA))
# # write.csv(total2,file="starbase&miRNet_miRNA_lncRNA.csv",row.names=F,quote = F)
# 
# 
# DElncRNA <- read.csv("../01_DEG/lncRNA/diffSig_lncRNA_FC0.5_pvalue0.05.csv")
# colnames(DElncRNA)[1] <- c("lncRNA")
# DElncRNA <- DElncRNA%>%dplyr::select(lncRNA,lncRNA_FC=log2FoldChange)
# 
# lncRNA <- merge(DElncRNA,result_starbase1,by="lncRNA")
# lncRNA <- lncRNA%>%dplyr::select(lncRNA,lncRNA_FC,miRNA)
# lncRNA1 <- lncRNA %>% distinct(lncRNA, miRNA,.keep_all = TRUE) #去除重复
# #miRNA <- miRNA[!duplicated(a$symbol),]
# length(table(lncRNA1$miRNA))
# length(table(lncRNA1$lncRNA))
# 
# DEmiRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv")
# colnames(DEmiRNA)[1] <- c("miRNA")
# DEmiRNA <- DEmiRNA%>%dplyr::select(miRNA,miRNA_FC=log2FoldChange)
# 
# miRNA_lncRNA <- merge(lncRNA1,DEmiRNA,by="miRNA")%>%dplyr::select(miRNA,miRNA_FC,lncRNA,lncRNA_FC)
# write.table(miRNA_lncRNA,"miRNA_lncRNA_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
# write.csv(miRNA_lncRNA,"miRNA_lncRNA_FC.csv",row.names = F,quote = F)
# 
# miRNA_lncRNA_op <- subset(miRNA_lncRNA,(miRNA_lncRNA$lncRNA_FC>0&miRNA_lncRNA$miRNA_FC<0)|(miRNA_lncRNA$lncRNA_FC<0&miRNA_lncRNA$miRNA_FC>0))
# length(table(miRNA_lncRNA_op$lncRNA))
# length(table(miRNA_lncRNA_op$miRNA))
# write.table(miRNA_lncRNA_op,"miRNA_lncRNA_op_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
# write.csv(miRNA_lncRNA_op,"miRNA_lncRNA_op_FC.csv",row.names = F,quote = F)
# save.image("../Rdata/03_miRNA_lncRNA.Rdata")
# #3.1-3 DE-miRNA-DE-lncRNA网络(只用miRNet)####
# dir.create("D:/work/2023/2023.09/R2_NN-0129-3/02_result/03_miRNA_lncRNA/")
# setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/03_miRNA_lncRNA/")
# dir.create("./miRNet")
# library(data.table)
# # starbase<-fread("D:/work/文件/工具/ceRNA/ENCORI_miRNA_lncRNA.txt") %>% as.data.frame()
# # starbase <- starbase[,c(2,4,10)]#,15:22
# # colnames(starbase)[1:3] <- c("miRNA","lncRNA","clipExpNum")
# # miRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv",check.names = FALSE)
# # colnames(miRNA)[1] <- "miRNA"
# # #miRNA <- miRNA[!duplicated(miRNA$miRNA), ]
# # miRNA <- miRNA%>%dplyr::select(miRNA)
# # result_starbase <- merge(starbase,miRNA,by="miRNA",all=F)
# # # miRNA <- rownames(miRNA)
# # # result_starbase <- starbase[starbase$miRNA%in%rownames(miRNA),]
# # length(table(result_starbase$miRNA))
# # 
# # result_starbase1 <- result_starbase[result_starbase$clipExpNum>0,]
# # result_starbase1 <- result_starbase1%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
# # length(table(result_starbase1$miRNA))
# # length(table(result_starbase1$lncRNA))
# # write.csv(result_starbase1,file="starbase_miRNA_lncRNA.csv",row.names=F)
# 
# # #miTarbase和starbase取交集
# miRNet <- read.csv("1/miRNet_miRNA_lncRNA.csv")
# #table(substr(miRNet$validated,1,3))
# #miRNet <- subset(miRNet,substr(miRNet$validated,1,3)=="MIR") #经过数据库验证的
# miRNet <- miRNet[,c(1,3)]
# colnames(miRNet) <- c("miRNA","lncRNA")
# miRNet <- miRNet%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
# length(table(miRNet$miRNA))
# length(table(miRNet$lncRNA))
# # starbase<-paste(result_starbase1[,1],result_starbase1[,2],sep="_")
# # length(table(starbase))
# # miRNet1 <- paste(miRNet[,1],miRNet[,2],sep="_")
# # length(table(miRNet1))
# # venn_list1<-list(starbase=starbase,miRNet1=miRNet1)
# # total2<-Reduce(f = intersect,x = venn_list1)
# # total2<-matrix(unlist(strsplit(total2,"_")),,2,byrow = T) %>% as.data.frame()
# # colnames(total2)<-c("miRNA","lncRNA")
# # total2 <- total2%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
# # length(unique(total2$lncRNA))
# # length(unique(total2$miRNA))
# # write.csv(total2,file="starbase&miRNet_miRNA_lncRNA.csv",row.names=F,quote = F)
# 
# 
# DElncRNA <- read.csv("../01_DEG/lncRNA/diffSig_lncRNA_FC0.5_pvalue0.05.csv")
# colnames(DElncRNA)[1] <- c("lncRNA")
# DElncRNA <- DElncRNA%>%dplyr::select(lncRNA,lncRNA_FC=log2FoldChange)
# 
# lncRNA <- merge(DElncRNA,miRNet,by="lncRNA")
# lncRNA <- lncRNA%>%dplyr::select(lncRNA,lncRNA_FC,miRNA)
# lncRNA1 <- lncRNA %>% distinct(lncRNA, miRNA,.keep_all = TRUE) #去除重复
# #miRNA <- miRNA[!duplicated(a$symbol),]
# length(table(lncRNA1$miRNA))
# length(table(lncRNA1$lncRNA))
# 
# DEmiRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv")
# colnames(DEmiRNA)[1] <- c("miRNA")
# DEmiRNA <- DEmiRNA%>%dplyr::select(miRNA,miRNA_FC=log2FoldChange)
# 
# miRNA_lncRNA <- merge(lncRNA1,DEmiRNA,by="miRNA")%>%dplyr::select(miRNA,miRNA_FC,lncRNA,lncRNA_FC)
# write.table(miRNA_lncRNA,"miRNet/miRNA_lncRNA_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
# write.csv(miRNA_lncRNA,"miRNet/miRNA_lncRNA_FC.csv",row.names = F,quote = F)
# 
# miRNA_lncRNA_op <- subset(miRNA_lncRNA,(miRNA_lncRNA$lncRNA_FC>0&miRNA_lncRNA$miRNA_FC<0)|(miRNA_lncRNA$lncRNA_FC<0&miRNA_lncRNA$miRNA_FC>0))
# length(table(miRNA_lncRNA_op$lncRNA))
# length(table(miRNA_lncRNA_op$miRNA))
# write.table(miRNA_lncRNA_op,"miRNA_lncRNA_op_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
# write.csv(miRNA_lncRNA_op,"miRNA_lncRNA_op_FC.csv",row.names = F,quote = F)
# save.image("../Rdata/03_miRNA_lncRNA.Rdata")

#3.1-4 DE-miRNA-DE-lncRNA网络(只用starbase,hg38，用这个)####
dir.create("D:/work/2023/2023.09/R2_NN-0129-3/02_result/03_miRNA_lncRNA/")
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/03_miRNA_lncRNA/")
dir.create("./hg38")
library(data.table)
starbase<-fread("D:/work/文件/工具/ceRNA/ENCORI_miRNA_lncRNA.txt") %>% as.data.frame()
starbase <- starbase[,c(2,4,10)]#,15:22
colnames(starbase)[1:3] <- c("miRNA","lncRNA","clipExpNum")
miRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv",check.names = FALSE)
colnames(miRNA)[1] <- "miRNA"
#miRNA <- miRNA[!duplicated(miRNA$miRNA), ]
miRNA <- miRNA%>%dplyr::select(miRNA)
result_starbase <- merge(starbase,miRNA,by="miRNA",all=F)
# miRNA <- rownames(miRNA)
# result_starbase <- starbase[starbase$miRNA%in%rownames(miRNA),]
length(table(result_starbase$miRNA))

result_starbase1 <- result_starbase[result_starbase$clipExpNum>0,]
result_starbase1 <- result_starbase1%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
length(table(result_starbase1$miRNA))
length(table(result_starbase1$lncRNA))
write.csv(result_starbase1,file="hg38/starbase_miRNA_lncRNA.csv",row.names=F)

# #miTarbase和starbase取交集
# miRNet <- read.csv("miRNet_miRNA_lncRNA.csv")
# #table(substr(miRNet$validated,1,3))
# #miRNet <- subset(miRNet,substr(miRNet$validated,1,3)=="MIR") #经过数据库验证的
# miRNet <- miRNet[,c(1,3)]
# colnames(miRNet) <- c("miRNA","lncRNA")
# miRNet <- miRNet%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
# length(table(miRNet$miRNA))
# length(table(miRNet$lncRNA))
# starbase<-paste(result_starbase1[,1],result_starbase1[,2],sep="_")
# length(table(starbase))
# miRNet1 <- paste(miRNet[,1],miRNet[,2],sep="_")
# length(table(miRNet1))
# venn_list1<-list(starbase=starbase,miRNet1=miRNet1)
# total2<-Reduce(f = intersect,x = venn_list1)
# total2<-matrix(unlist(strsplit(total2,"_")),,2,byrow = T) %>% as.data.frame()
# colnames(total2)<-c("miRNA","lncRNA")
# total2 <- total2%>% distinct(miRNA, lncRNA,.keep_all = TRUE) #去重复
# length(unique(total2$lncRNA))
# length(unique(total2$miRNA))
# write.csv(total2,file="starbase&miRNet_miRNA_lncRNA.csv",row.names=F,quote = F)


DElncRNA <- read.csv("../01_DEG/lncRNA/hg38/diffSig_lncRNA_FC0.5_pvalue0.05.csv")
colnames(DElncRNA)[1] <- c("lncRNA")
DElncRNA <- DElncRNA%>%dplyr::select(lncRNA,lncRNA_FC=log2FoldChange)

lncRNA <- merge(DElncRNA,result_starbase1,by="lncRNA")
lncRNA <- lncRNA%>%dplyr::select(lncRNA,lncRNA_FC,miRNA)
lncRNA1 <- lncRNA %>% distinct(lncRNA, miRNA,.keep_all = TRUE) #去除重复
#miRNA <- miRNA[!duplicated(a$symbol),]
length(table(lncRNA1$miRNA))
length(table(lncRNA1$lncRNA))

DEmiRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv")
colnames(DEmiRNA)[1] <- c("miRNA")
DEmiRNA <- DEmiRNA%>%dplyr::select(miRNA,miRNA_FC=log2FoldChange)

miRNA_lncRNA <- merge(lncRNA1,DEmiRNA,by="miRNA")%>%dplyr::select(miRNA,miRNA_FC,lncRNA,lncRNA_FC)
write.table(miRNA_lncRNA,"hg38/miRNA_lncRNA_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
write.csv(miRNA_lncRNA,"hg38/miRNA_lncRNA_FC.csv",row.names = F,quote = F)

miRNA_lncRNA_op <- subset(miRNA_lncRNA,(miRNA_lncRNA$lncRNA_FC>0&miRNA_lncRNA$miRNA_FC<0)|(miRNA_lncRNA$lncRNA_FC<0&miRNA_lncRNA$miRNA_FC>0))
length(table(miRNA_lncRNA_op$lncRNA))
length(table(miRNA_lncRNA_op$miRNA))
write.table(miRNA_lncRNA_op,"hg38/miRNA_lncRNA_op_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
write.csv(miRNA_lncRNA_op,"hg38/miRNA_lncRNA_op_FC.csv",row.names = F,quote = F)
save.image("../Rdata/03_miRNA_lncRNA_hg38.Rdata")
#4. DE-miRNA-DE-circRNA网络(只用starbase)####
dir.create("D:/work/2023/2023.09/R2_NN-0129-3/02_result/04_miRNA_circRNA/")
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/04_miRNA_circRNA/")
#dir.create("./03_miRNA")
library(data.table)
starbase<-fread("D:/work/文件/工具/ceRNA/ENCORI_miRNA_circRNA.txt") %>% as.data.frame()
colnames(starbase)
starbase <- starbase%>%as.tibble()%>%separate_rows("circID", sep = ",")
starbase <- starbase[,c(2,5,11)]#,15:22
colnames(starbase)[1:3] <- c("miRNA","circRNA","clipExpNum")
miRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv",check.names = FALSE)
colnames(miRNA)[1] <- "miRNA"
#miRNA <- miRNA[!duplicated(miRNA$miRNA), ]
miRNA <- miRNA%>%dplyr::select(miRNA)
result_starbase <- merge(starbase,miRNA,by="miRNA",all=F)
# miRNA <- rownames(miRNA)
# result_starbase <- starbase[starbase$miRNA%in%rownames(miRNA),]
length(table(result_starbase$miRNA))

result_starbase1 <- result_starbase[result_starbase$clipExpNum>0,]
result_starbase1 <- result_starbase1%>% distinct(miRNA, circRNA,.keep_all = TRUE) #去重复
length(table(result_starbase1$miRNA))
length(table(result_starbase1$circRNA))
write.csv(result_starbase1,file="starbase_miRNA_circRNA.csv",row.names=F)

# #miTarbase和starbase取交集
# miRNet <- read.csv("miRNet_miRNA_circRNA.csv")
# #table(substr(miRNet$validated,1,3))
# #miRNet <- subset(miRNet,substr(miRNet$validated,1,3)=="MIR") #经过数据库验证的
# miRNet <- miRNet[,c(1,3)]
# colnames(miRNet) <- c("miRNA","circRNA")
# miRNet <- miRNet%>% distinct(miRNA, circRNA,.keep_all = TRUE) #去重复
# length(table(miRNet$miRNA))
# length(table(miRNet$circRNA))
# starbase<-paste(result_starbase1[,1],result_starbase1[,2],sep="_")
# length(table(starbase))
# miRNet1 <- paste(miRNet[,1],miRNet[,2],sep="_")
# length(table(miRNet1))
# venn_list1<-list(starbase=starbase,miRNet1=miRNet1)
# total2<-Reduce(f = intersect,x = venn_list1)
# total2<-matrix(unlist(strsplit(total2,"_")),,2,byrow = T) %>% as.data.frame()
# colnames(total2)<-c("miRNA","circRNA")
# total2 <- total2%>% distinct(miRNA, circRNA,.keep_all = TRUE) #去重复
# length(unique(total2$circRNA))
# length(unique(total2$miRNA))
# write.csv(total2,file="starbase&miRNet_miRNA_circRNA.csv",row.names=F,quote = F)


DEcircRNA <- read.csv("../01_DEG/circRNA/diffSig_circRNA_FC0.5_pvalue0.05.csv")
colnames(DEcircRNA)[1] <- c("circRNA")
DEcircRNA <- DEcircRNA%>%dplyr::select(circRNA,circRNA_FC=log2FoldChange)

circRNA <- merge(DEcircRNA,result_starbase1,by="circRNA")
circRNA <- circRNA%>%dplyr::select(circRNA,circRNA_FC,miRNA)
circRNA1 <- circRNA %>% distinct(circRNA, miRNA,.keep_all = TRUE) #去除重复
#miRNA <- miRNA[!duplicated(a$symbol),]
length(table(circRNA1$miRNA))
length(table(circRNA1$circRNA))

DEmiRNA <- read.csv("../01_DEG/miRNA/diffSig_miRNA_FC0.5_pvalue0.05.csv")
colnames(DEmiRNA)[1] <- c("miRNA")
DEmiRNA <- DEmiRNA%>%dplyr::select(miRNA,miRNA_FC=log2FoldChange)

miRNA_circRNA <- merge(circRNA1,DEmiRNA,by="miRNA")%>%dplyr::select(miRNA,miRNA_FC,circRNA,circRNA_FC)
write.table(miRNA_circRNA,"miRNA_circRNA_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
write.csv(miRNA_circRNA,"miRNA_circRNA_FC.csv",row.names = F,quote = F)

miRNA_circRNA_op <- subset(miRNA_circRNA,(miRNA_circRNA$circRNA_FC>0&miRNA_circRNA$miRNA_FC<0)|(miRNA_circRNA$circRNA_FC<0&miRNA_circRNA$miRNA_FC>0))
length(table(miRNA_circRNA_op$circRNA))
length(table(miRNA_circRNA_op$miRNA))
write.table(miRNA_circRNA_op,"miRNA_circRNA_op_FC.txt",sep="\t",row.names = F,col.names =T,quote = F)
write.csv(miRNA_circRNA_op,"miRNA_circRNA_op_FC.csv",row.names = F,quote = F)

#5. ceRNA####
dir.create("D:/work/2023/2023.09/R2_NN-0129-3/02_result/05_ceRNA/")
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/05_ceRNA/")
mRNA <- read.csv("../02_Enrich/04_miRNA/miRNA_mRNA_op_FC.csv")
lncRNA <- read.csv("../03_miRNA_lncRNA/miRNA_lncRNA_op_FC.csv")
circRNA <- read.csv("../04_miRNA_circRNA/miRNA_circRNA_op_FC.csv")

miRNA <- as.data.frame(intersect(mRNA$miRNA,lncRNA$miRNA));colnames(miRNA) <- "miRNA"
miRNA <- as.data.frame(intersect(miRNA$miRNA,circRNA$miRNA));colnames(miRNA) <- "miRNA"

mRNA1 <- mRNA[mRNA$miRNA%in%miRNA$miRNA,]
length(table(mRNA1$miRNA))
length(table(mRNA1$mRNA))
write.csv(mRNA1,"miRNA_mRNA_select.csv",row.names = F,quote = F)

lncRNA1 <- lncRNA[lncRNA$miRNA%in%miRNA$miRNA,]
length(table(lncRNA1$lncRNA))
write.csv(lncRNA1,"miRNA_lncRNA_select.csv",row.names = F,quote = F)

circRNA1 <- circRNA[circRNA$miRNA%in%miRNA$miRNA,]
length(table(circRNA1$circRNA))
write.csv(circRNA1,"miRNA_circRNA_select.csv",row.names = F,quote = F)

hub_Gene <- mRNA1[!duplicated(mRNA1$mRNA),]
hub_Gene <- hub_Gene$mRNA
write.csv(hub_Gene,"mRNA_Gene.csv",row.names = F)

#6. Machine####
dir.create("D:/work/2023/2023.09/R2_NN-0129-3/02_result/06_Machine")
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/06_Machine")
#6.1 Lasso####
#setwd("D:/work/2023/2023.08/R3_JNZK-336-7/02_result/04_machine")
library(pROC)
library(glmnet)
library(tidyr)
library(tidyverse)
#lasso
exp <- read.csv("../../01_data/01_NN/lncRNA/mRNA&lncRNA_FPKM.csv",row.names=1,check.names = F)
range(exp)
group <- read.csv("../../01_data/01_NN/group.csv",row.names=1,check.names = F)
#exp <- log2(exp+1)
gene <- read.csv("../05_ceRNA/mRNA_Gene.csv")
lasso.v <- exp[gene$x,]
lasso.v <- t(lasso.v)
table(group$group)
group.v <- c(rep("control",8),rep('case',8)) %>% factor(.,levels = c("control","case"),ordered = F)
design.v <- model.matrix(~factor(group.v))    #design之前在DEG时就出现了，这里是因为没有保存所以重新加载一遍
lasso.v<-cbind(design.v[,2],lasso.v)
colnames(lasso.v)[1]<- 'group'
lasso.v <- as.matrix(lasso.v)
#1234
set.seed(222)
fit_stage.v <-cv.glmnet(lasso.v[,-1],lasso.v[,'group'],
                        family="binomial",type.measure="default",nfolds =3, gamma = 1)
fit.v <- fit_stage.v$glmnet.fit
lam = fit_stage.v$lambda.min
pdf(file = "fig6-1A.lasso.Binomial.Deviance.pdf",height = 5,width = 7)
par(mgp = c(2.5,1,0),mar=c(4,5,3,3))
plot(fit_stage.v,xlab='Log Lambda',cex.lab = 1)+
  text(x = log(fit_stage.v$lambda.min)-0.3 ,y = 1.2,
       paste('Lambda.min\n',round(fit_stage.v$lambda.min,3)),cex=1,adj=0.5)+
  text(x = log(fit_stage.v$lambda.1se),y = 1.4,
       paste('Lambda.lse\n',round(fit_stage.v$lambda.1se,3)),cex=1)
dev.off()

pdf(file = "fig6-1B.lasso.voefficients.venalty.pdf",height = 5,width = 7)
#par(mgp = c(4,1,0),mai=c(2,2,1,1))
plot(fit.v, xvar="lambda",cex.lab = 1)+
  abline(v = c(log(fit_stage.v$lambda.min), log(fit_stage.v$lambda.1se)),lty=2)+
  text(x = log(fit_stage.v$lambda.min)+0.1,y =-3,
       paste('Lambda.min\n',round(fit_stage.v$lambda.min,3)),cex=1,adj=0.9)+
  text(x = log(fit_stage.v$lambda.1se)+0.5,y = -3,
       paste('Lambda.lse\n',round(fit_stage.v$lambda.1se,3)),cex=1,adj=0.9)
dev.off()


#获取特征基因
coefficients<-coef(fit_stage.v,s=lam)
Active.Index<-coefficients@i
Active.voefficients<-coefficients@x
Active.name.train <- colnames(lasso.v[,-1])[Active.Index[-1]]
write.csv(Active.voefficients, 'lasso_voefficients.csv', row.names = F, quote = FALSE)
write.csv(Active.name.train, 'lasso_gene.csv',row.names = F,quote = FALSE)

#6.2 SVM####
library("e1071")
library(caret)
source("D:/work/文件/工具/SVM/msvmRFE.r")
#exp <- read.csv("../../data/2_GSE114007/GSE114007_FPKM.csv",row.names=1,check.names = F)
#exp <- log2(exp+1)
#gene <- read.csv("../2.Venn/venn_gene.csv")
# SVM.v <- exp[gene$Symbol,]
# SVM.v <- t(SVM.v)
# #group <- read.csv("../../data/2_GSE114007/GSE114007_group.csv",row.names=1,check.names = F)
# table(group$group)
# group.v <- c(rep("control",35),rep('case',69)) %>% factor(.,levels = c("control","case"),ordered = F)
# design.v <- model.matrix(~factor(group.v))    #design之前在DEG时就出现了，这里是因为没有保存所以重新加载一遍
# SVM.v<-cbind(design.v[,2],SVM.v)
# colnames(SVM.v)[1]<- 'group'
# SVM.v <- as.matrix(SVM.v)
SVM.v <- lasso.v
data.c <-  as.data.frame(SVM.v)
set.seed(1122)
svmRFE(data.c, k=3, halve.above=100)
nfold = 3
nrows = nrow(data.c)
folds = rep(1:nfold, len=nrows)[sample(nrows)]
folds = lapply(1:nfold, function(x) which(folds == x))
results = lapply(folds, svmRFE.wrap, data.c, k=3, halve.above=100)
#save(results,file = "result.c.rda")
top.features = WriteFeatures(results, data.c, save=F)
write.csv(top.features,"SVM_Features.csv",row.names = F)

library("doParallel")
library(parallel)

cl<- makeCluster(5)
registerDoParallel(cl)       #进程注册
#########################这个时间较久，大概1-10分钟左右
set.seed(1122) #222
mydata1c <- foreach(
  i=1:19,          #输入等待请求的参数
  .combine=rbind,  #返回结果的整合
  .packages = c("e1071")
  #多个进程共享的系统环境
) %dopar%  FeatSweep.wrap(i, results, data.c)
stopCluster(cl)
#save(mydata1c,file ='svm-rfe.rdata')
no.info = min(prop.table(table(data.c[,1])))
errors = as.data.frame(mydata1c)
errors = errors$error


pdf(file = "fig6-2.svm_error.pdf",height = 5,width = 7)
PlotErrors(unlist(errors))
dev.off()

fea_gene<-top.features[1:19,1] #上个图最低点的值，标几就选几个基因
write.csv(fea_gene,file="SVM_gene.csv",row.names = F,quote = F)
save.image("../Rdata/06_Machine")
# set.seed(1234)
# cancerdata<- data.c
# cancerdata$group<-as.factor(data.c$group)
# cancerdata<- cancerdata[,c(1,which(colnames(cancerdata) %in% fea_gene))]
# 
# 
# can_svm <- svm(group~.,data = cancerdata, kernel = "linear")
# summary(can_svm)
# train_pre <- as.character(predict(can_svm,cancerdata))
# sprintf('base SVM acc: %f',recall(cancerdata$group,as.factor(train_pre)))
# acc<-table(cancerdata$group,train_pre)
# colnames(acc)<-c("normal","case")
# rownames(acc)<-c("normal","case")
# kable(acc, "html",caption = '<center>**表.S SVM(Training set) **</center>') %>%
#   kable_styling(bootstrap_options = "striped", full_width = F)
# write.table(fea_gene,file="SVM_gene.txt",sep = '\t',
#             row.names = F,quote = F)

#6.3 Boruta####
#install.packages("Boruta")
#https://zhuanlan.zhihu.com/p/601659838?utm_id=0
library(Boruta)

# exp <- read.csv("../../data/2_GSE114007/GSE114007_FPKM.csv",row.names=1,check.names = F)
# #exp <- log2(exp+1)
# gene <- read.csv("../03_Venn/venn_Gene.csv")
exp1 <- exp[gene$x,]
exp1 <- t(exp1)

#group <- read.csv("../../data/2_GSE114007/GSE114007_group.csv",row.names=1,check.names = F)
table(group$group)
group.v <- c(rep(0,8),rep(1,8)) %>% factor(.,levels = c(0,1),ordered = F)

set.seed(1122)
bor <- Boruta(exp1,group.v,doTrace = 2)
print(bor)

pdf(file = "fig6-3.Boruta.pdf",height = 5,width = 7)
plot(bor, las = 2, cex.axis = 0.7) #绿色为重要特征，黄色为不明确重要特征，蓝色方框表示阴影属性的最小、平均和最大Z值
dev.off()

plotImpHistory(bor)
sel <- getSelectedAttributes(bor)

print(sel)
write.csv(sel,"Boruta.csv",row.names = F,quote = F)
save.image("../Rdata/06_Machine.Rdata")
#6.4 取交集####
library(ggvenn)
library(tidyverse)
rm(list = ls())
Lasso <- read.csv("lasso_gene.csv",row.names = 1,check.names = F)%>%row.names()
SVM <- read.csv("SVM_gene.csv",row.names = 1,check.names = F)%>%row.names()
Boruta <- read.csv("Boruta.csv",row.names = 1,check.names = F)%>%row.names()
# dat_up <- list(Lasso=Lasso,`SVM-RFE`=SVM)

dat_up <- list(Lasso=Lasso,`SVM-RFE`=SVM,Boruta=Boruta)
# pdf(file="fig5-4.venn.pdf",width=7,height=5,onefile=FALSE)
# ggvenn(dat_up,show_percentage = F,
#        stroke_color = "white",
#        stroke_size = 0.5,
#        fill_color = c("#E41A1C","#1E90FF","#FFCC00"),
#        set_name_color =c("#E41A1C","#1E90FF","#FFCC00"), 
#        set_name_size = 6,text_size=6)
# dev.off()

library(eulerr)
#plot(euler(dat_up, shape = "ellipse"), quantities = TRUE)

pdf(file="fig6-4.machine_venn_gene.pdf",width=4,height=3.5,onefile=FALSE)
plot(euler(dat_up),
     fill = c("lavenderblush2","lightblue2","#91D1C2FF"), #,"#91D1C2FF"
     #labels = c("Tom", "Greg"), #, "Alberta"
     edges = list(lty = 2:1),
     shape = "ellipse",
     #quantities = list(type = c("percent", "counts")),
     quantities = TRUE
)
dev.off()

venn <- as.data.frame(intersect(Lasso,SVM));colnames(venn) <- "Symbol"
venn <- as.data.frame(intersect(venn$Symbol,Boruta));colnames(venn) <- "Symbol"
write.csv(venn,"machine_venn.csv",row.names = F,quote = F)
#save.image("../Rdata/04_machine.Rdata")
#6.5 训练集ROC曲线####
exp <- read.csv("../../01_data/01_NN/lncRNA/mRNA&lncRNA_FPKM.csv",row.names=1,check.names = F)
#exp <- log2(exp+1)
gene <- read.csv("machine_venn.csv",header = T)
RF.v <- exp[gene$Symbol,]
RF.v <- t(RF.v)
group <- read.csv("../../01_data/01_NN/group.csv",row.names=1,check.names = F)
table(group$group)
group.v <- c(rep("control",8),rep('case',8)) %>% factor(.,levels = c("control","case"),ordered = F)
design.v <- model.matrix(~factor(group.v))    #design之前在DEG时就出现了，这里是因为没有保存所以重新加载一遍
RF.v<-cbind(design.v[,2],RF.v)
colnames(RF.v)[1]<- 'group'
rownames(RF.v) <- rownames(group)
#write.table(RF.v,"input.txt",sep=",",row.names = T,col.names = T)
ROC.v <- as.data.frame(RF.v)

#lasso_gene <- read.table('lasso_gene.txt')
#ROC.v <- as.data.frame(ROC.v)
#ROC.v <- ROC.v%>%select(group,lasso_gene$V1)

roc1 <- roc(ROC.v$group, ROC.v$TICRR)
roc2 <- roc(ROC.v$group, ROC.v$DHCR24)
roc3 <- roc(ROC.v$group, ROC.v$CEACAM19)
roc4 <- roc(ROC.v$group, ROC.v$ERRFI1)
roc5 <- roc(ROC.v$group, ROC.v$SPIRE1)
#roc6 <- roc(ROC.v$group, ROC.v$WASF2)
# roc7 <- roc(ROC.v$group, ROC.v$IL1B)
# roc8 <- roc(ROC.v$group, ROC.v$FCGR2B)
#计算并记录AUC值
rocobj_legend <- c()
rocobj <- roc(group ~ ., data = ROC.v)
for (l in 1:5) {
  auc <- auc(rocobj[[l]])
  legend <- paste0(colnames(ROC.v)[l+1],"_AUC: ",round(auc,3))
  rocobj_legend <- c(rocobj_legend,legend)
}

pdf(file = "fig6-5.train_NN_ROC.pdf",width=6,height=6,onefile=FALSE)
plot(roc1,col="red",legacy.axes=T)
plot(roc2, add=TRUE, col="blue")
plot(roc3, add=TRUE, col="violet")
plot(roc4, add=TRUE, col="green")
plot(roc5, add=TRUE, col="orange")
#plot(roc6, add=TRUE, col="yellow")
# plot(roc7, add=TRUE, col="#4DBBD5FF")
# plot(roc8, add=TRUE, col="#A65628")
#title("GSE100054")
legend("bottomright" ,legend=rocobj_legend,
       col=c("red","blue","violet","green","orange","yellow","#4DBBD5FF","#A65628"),lty=1,cex=1.0,bty="n")
dev.off()

#7.1 GSEA分析####
rm(list = ls()); gc()
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/07.GSEA/")
library(magrittr)
library(stringr)
library(dplyr)
library(org.Hs.eg.db)

#df.deg <- read.table("../1.DEG/diffSig_FC1_padj0.05.csv", header = T)

df.expr <- read.csv("../../01_data/01_NN/lncRNA/mRNA&lncRNA_FPKM.csv", row.names = 1)
range(df.expr)
#df.expr <- log2(df.expr+1)
#df.expr <- df.expr[-1,]
all.gene <- AnnotationDbi::select(org.Hs.eg.db, rownames(df.expr), "ENTREZID", "SYMBOL")
exprSet <- merge(df.expr, all.gene, by.x = "row.names", by.y  = "SYMBOL") %>% 
  dplyr::distinct(ENTREZID, .keep_all = T) %>% na.omit()
rownames(exprSet) <- NULL
exprSet <- exprSet %>% tibble::column_to_rownames(var = "ENTREZID") %>% dplyr::select(-Row.names)


hub_gene <- read.csv("../06_machine/machine_venn.csv",header = T)
hub_gene <- hub_gene$Symbol
hub_gene = AnnotationDbi::select(org.Hs.eg.db, hub_gene, "ENTREZID", "SYMBOL")
entrez.gene <- hub_gene$ENTREZID
df.gene <- exprSet[entrez.gene, ] %>% as.data.frame()
df.gene2 <- cbind(GeneID = hub_gene$SYMBOL, df.gene)
#write.table(df.gene2, file = "01.hub_gene_expr.xls", sep = "\t", quote = F, col.names = T, row.names = F)

library(org.Hs.eg.db)
library(clusterProfiler)
library(msigdbr)
library(ggrepel)
library(enrichplot)
library(aplot)

gsea.plot = function(res.kegg, top.hall, gene){
  gsdata <- do.call(rbind, lapply(top.hall, enrichplot:::gsInfo, object = res.kegg))
  gsdata$Description = factor(gsdata$Description, levels = top.hall)
  p1 = ggplot(gsdata, aes_(x = ~x)) + xlab(NULL) + theme_classic(14) + 
    theme(panel.grid.major = element_line(colour = "grey92"), 
          panel.grid.minor = element_line(colour = "grey92"), 
          panel.grid.major.y = element_blank(), panel.grid.minor.y = element_blank()) + 
    scale_x_continuous(expand = c(0, 0)) +
    scale_color_brewer(palette = "Set1") +
    ggtitle(gene) +
    geom_hline(yintercept = 0, color = "black", size = 0.8) +
    geom_line(aes_(y = ~runningScore, color = ~Description), size = 1) +
    theme(legend.position = "right", legend.title = element_blank(), legend.background = element_rect(fill = "transparent")) +
    ylab("Running Enrichment Score") + 
    theme(axis.text.x = element_blank(), 
          axis.ticks.x = element_blank(), 
          axis.line.x = element_blank(),
          text = element_text(face = "bold", family = "Times"))
  i = 0
  for (term in unique(gsdata$Description)) {
    idx <- which(gsdata$ymin != 0 & gsdata$Description == term)
    gsdata[idx, "ymin"] <- i
    gsdata[idx, "ymax"] <- i + 1
    i <- i + 1 }
  p2 = ggplot(gsdata, aes_(x = ~x)) + geom_linerange(aes_(ymin = ~ymin, ymax = ~ymax, color = ~Description)) + xlab(NULL) + ylab(NULL) + 
    theme_classic(14) + theme(legend.position = "none", 
                              axis.ticks = element_blank(), 
                              axis.text = element_blank(), 
                              axis.line.x = element_blank(),
                              text = element_text(face = "bold", family = "Times")) + 
    scale_x_continuous(expand = c(0,0)) + 
    scale_y_continuous(expand = c(0,0)) + 
    scale_color_brewer(palette = "Set1")
  p = aplot::insert_bottom(p1, p2, height = 0.15)
  return(p)
}


#KEGG
df.m = msigdbr()
df.kegg = subset(df.m, gs_subcat == "CP:KEGG")[c(3,5)];n <- "kegg"
#table(substr(df.m$gs_name,1,5))
# df.m = msigdbr(category = "H")
# df.kegg = df.m[c(3,5)];n <- "hallmark"
df.exp <- exprSet %>% t %>% as.data.frame()

if (!dir.exists("02.GSEA")) {dir.create("02.GSEA")}
if (!dir.exists("03.GSEA_Res")) {dir.create("03.GSEA_Res")}
# i <- 1
lapply(1:nrow(hub_gene), function(i){
  hub = rownames(df.gene2)[i] %>% as.character()
  hub.exp = df.exp[[hub]]
  hub.cor = cor(df.exp, hub.exp, method = "spearman") %>% as.data.frame %>% na.omit
  hub.coreff = hub.cor[[1]]
  names(hub.coreff) = rownames(hub.cor)
  hub.coreff = hub.coreff[order(hub.coreff, decreasing = T)]
  res.kegg = GSEA(hub.coreff, TERM2GENE = df.kegg, pvalueCutoff = 0.05, seed = 1, pAdjustMethod = "none", eps = 0)
  write.csv(res.kegg, file = paste0("03.GSEA_Res/0", i, ".", hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)],"_",n,".csv"),
            row.names = F, quote = F)
  print(hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)])
  print(nrow(res.kegg))
  top.kegg = res.kegg@result
  top.kegg = top.kegg[order(top.kegg$p.adjust, decreasing = F),]$Description[1:5]
  p = gsea.plot(res.kegg, top.kegg, hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)])
  fn1 = paste0("02.GSEA/", sprintf("%02d",i), ".", hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)],"_",n,".png")
  fn2 = paste0("02.GSEA/", sprintf("%02d",i), ".", hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)],"_",n,".pdf")
  ggsave(fn1, p, width = 12, height = 6, units = "in", limitsize = 300)
  ggsave(fn2, p, width = 12, height = 6, units = "in", limitsize = 300)
  return(0)
})

#GO
# library(GSVA)
# library(GSEABase)
df.m = msigdbr()
table(df.m$gs_subcat)
df.BP = subset(df.m, gs_subcat == "GO:BP")[c(3,5)];n <- "GO_BP"
df.exp <- exprSet %>% t %>% as.data.frame()
# df.kegg = subset(df.m, gs_subcat == "CP:KEGG")[c(3,5)];n <- "kegg"
# #table(substr(df.m$gs_name,1,5))
# # df.m = msigdbr(category = "H")
# # df.kegg = df.m[c(3,5)];n <- "hallmark"
#MSiDB <- read.gmt("D:/work/文件/工具/GSEA/c2.cp.kegg.v2022.1.Hs.symbols.gmt");n <- "GO"


if (!dir.exists("02.GSEA")) {dir.create("02.GSEA")}
if (!dir.exists("03.GSEA_Res")) {dir.create("03.GSEA_Res")}
# i <- 1
lapply(1:nrow(hub_gene), function(i){
  hub = rownames(df.gene2)[i] %>% as.character()
  hub.exp = df.exp[[hub]]
  hub.cor = cor(df.exp, hub.exp, method = "spearman") %>% as.data.frame %>% na.omit
  hub.coreff = hub.cor[[1]]
  names(hub.coreff) = rownames(hub.cor)
  hub.coreff = hub.coreff[order(hub.coreff, decreasing = T)]
  res.kegg = GSEA(hub.coreff, TERM2GENE = df.BP, pvalueCutoff = 0.05, seed = 1, pAdjustMethod = "none", eps = 0)
  write.csv(res.kegg, file = paste0("03.GSEA_Res/0", i, ".", hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)],"_",n,".csv"),
            row.names = F, quote = F)
  print(hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)])
  print(nrow(res.kegg))
  top.kegg = res.kegg@result
  top.kegg = top.kegg[order(top.kegg$p.adjust, decreasing = F),]$Description[1:5]
  p = gsea.plot(res.kegg, top.kegg, hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)])
  fn1 = paste0("02.GSEA/", sprintf("%02d",i), ".", hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)],"_",n,".png")
  fn2 = paste0("02.GSEA/", sprintf("%02d",i), ".", hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)],"_",n,".pdf")
  ggsave(fn1, p, width = 12, height = 6, units = "in", limitsize = 300)
  ggsave(fn2, p, width = 12, height = 6, units = "in", limitsize = 300)
  return(0)
})

#KEGG+GO

for (GS in c("GO:CC","GO:MF")) {  #c("CP:KEGG","GO:BP","GO:CC","GO:MF")
  df.m = msigdbr()
  c = substr(GS,1,2);d = substr(GS,4,5)
  df.kegg = subset(df.m, gs_subcat == GS)[c(3,5)];n <- paste0(c,"_",d)
  df.exp <- exprSet %>% t %>% as.data.frame()
  lapply(1:nrow(hub_gene), function(i){
    hub = rownames(df.gene2)[i] %>% as.character()
    hub.exp = df.exp[[hub]]
    hub.cor = cor(df.exp, hub.exp, method = "spearman") %>% as.data.frame %>% na.omit
    hub.coreff = hub.cor[[1]]
    names(hub.coreff) = rownames(hub.cor)
    hub.coreff = hub.coreff[order(hub.coreff, decreasing = T)]
    res.kegg = GSEA(hub.coreff, TERM2GENE = df.kegg, pvalueCutoff = 0.05, seed = 1, pAdjustMethod = "none", eps = 0)
    write.csv(res.kegg, file = paste0("03.GSEA_Res/0", i, ".", hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)],"_",n,".csv"),
              row.names = F, quote = F)
    print(n)
    print(hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)])
    print(nrow(res.kegg))
    top.kegg = res.kegg@result
    top.kegg = top.kegg[order(top.kegg$p.adjust, decreasing = F),]$Description[1:5]
    p = gsea.plot(res.kegg, top.kegg, hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)])
    fn1 = paste0("02.GSEA/", sprintf("%02d",i), ".", hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)],"_",n,".png")
    fn2 = paste0("02.GSEA/", sprintf("%02d",i), ".", hub_gene$SYMBOL[which(hub_gene$ENTREZID==hub)],"_",n,".pdf")
    ggsave(fn1, p, width = 12, height = 6, units = "in", limitsize = 300)
    ggsave(fn2, p, width = 12, height = 6, units = "in", limitsize = 300)
    return(0)
  })
}

save.image("../Rdata/02_05_GSEA.Rdata")

#7.2 功能相似性####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/07.GSEA/")
library(GOSemSim)
library(reshape2)
library(ggplot2)
lassogene <- read.csv("../06_Machine/machine_venn.csv",check.names = F)
lassogene <- lassogene$Symbol
Gene = clusterProfiler::bitr(lassogene,fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")  #将SYMBOL转换为ENTREZID
Gene <- na.omit(Gene)

bp <- godata( 'org.Hs.eg.db', ont= "BP", computeIC = FALSE) 
cc <- godata( 'org.Hs.eg.db', ont= "CC", computeIC = FALSE) 
mf <- godata( 'org.Hs.eg.db', ont= "MF", computeIC = FALSE)

simbp<- mgeneSim(Gene$ENTREZID, semData= bp, measure= "Wang", drop= NULL, combine= "BMA") 
simcc<- mgeneSim(Gene$ENTREZID, semData= cc, measure= "Wang", drop= NULL, combine= "BMA") 
simmf<- mgeneSim(Gene$ENTREZID, semData= mf, measure= "Wang", drop= NULL, combine= "BMA")
fsim<- (simmf * simcc * simbp)^( 1/ 3) #取三者的平均
colnames(fsim) = Gene$SYMBOL
rownames(fsim) = Gene$SYMBOL

#for i in (1:ncol(fsim)){fsim[i,i] <- NA }
dat <- melt(fsim)
write.csv(dat,"gene_function_value.csv",row.names = F,quote = F)
#dat <- read.table("gene_function_value.txt",sep="\t",header = T)
dat <- dat[! is.na(dat$value),]
dat <- dat[,c( 1, 3)]
head(dat)
#平均值
# dat.mean <- aggregate(value~Var1,dat,mean)
# m <- dat.mean$value
# names(m) <- dat.mean$Var1
# dat$Var1 <- factor(dat$Var1,levels = names(sort(m)))
# str(dat)
#中位值排序
dat.median <- aggregate(value~Var1,dat,median)
m <- dat.median$value
names(m) <- dat.median$Var1
dat$Var1 <- factor(dat$Var1,levels = names(sort(m)))
str(dat)


pdf(file="fig7-2.Gene_function_boxplot.pdf",width=4,height=2.6,onefile=F)
ggplot(dat, aes(x = Var1, y = value, fill = factor(Var1))) + 
  scale_fill_brewer(palette= "Set2") + #配色选择 
  geom_boxplot(alpha=0.7,outlier.shape = NA) + 
  coord_flip() + #坐标轴互换 
  xlab( "") + ylab( "")+
  theme_bw() + 
  theme(
    axis.text.x=element_text(size = 12),#x轴文本字体大小，角度，下移0.5
    axis.text.y=element_text(size = 12),
    legend.position = 'none')+
  guides(fill=guide_legend(title="Gene"))
dev.off()

#8.-1 免疫浸润Cibersort####
dir.create("D:/work/2023/2023.09/R2_NN-0129-3/02_result/08_Immune/Cibersort")
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/08_Immune/Cibersort")
library(tidyr)
library(tidyverse)
library(tibble)
library(RColorBrewer)
library(radiant.data)
library(aplot)
library(cowplot)
library(pheatmap)
library(ggpubr)
library(GSEABase)
library(GSVA)
library(devtools)
library(ggcor)
library(dplyr)
source('D:/work/文件/工具/免疫浸润/Cibersort_source.R')
result <- CIBERSORT('D:/work/文件/工具/免疫浸润/LM22.txt',
                    'D:/work/2023/2023.09/R2_NN-0129-3/01_data/01_NN/lncRNA/mRNA&lncRNA_FPKM.txt', 
                    perm = 1000, QN = F)  #QN分位数归一化,如果是芯片设置为T，如果是测序就设置为F
## 2.1整理数据格式
#读取分组信息
Group <- read.csv("../../../01_data/01_NN/group.csv",row.names = 1) %>% dplyr::select(group)
#合并分组信息
result1 = as.data.frame(result)
#rownames(result1) <- substr(rownames(result1),1,15)
result1 <- merge(Group,result1,by="row.names")
row.names(result1) <- result1[,1]
result1 <- result1[,-1]
result1<- result1[rownames(Group),]
write.csv(result1,"CIBERSORT_result.csv",row.names = T,quote = F)
#result1 <- read.csv("CIBERSORT_result.csv",row.names = 1,header = T,check.names = F)
#根据风险组排序
re1 <- result1[rownames(Group),]
#查看高低风险组个有几个
table(re1$group)
#去吃统计检验不显著的样本
re1 = subset(re1,re1$`P-value`<0.05)
re1 = re1[1:(ncol(re1)-3)]#去除最后3个指标:p,corrrelation,RESM
#re3 = re1[,c(4,9,16,18,22)]
colnames(re1[,c(3,13,17,18)])
re1 = re1[,-c(3,13,17,18)] #去除浸润为0的细胞
re2 = re1[,-1]       #去除第一列分组信息
#提取数据，多行变成多列，要多学习‘tidyr’里面的三个函数
dat_cell <- re2 %>% as.data.frame() %>%rownames_to_column("Sample") %>%gather(key = Cell_type,value = Proportion,-Sample)
#提取数据
dat_group = gather(re1,Cell_type,Proportion,-group )
#合并分组
dat = cbind(dat_cell,dat_group$group)
colnames(dat)[4] <- "group"
##柱状图
mypalette <- colorRampPalette(brewer.pal(8,"Set3"))
table(dat$group)
dat$group <- factor(dat$group,levels = c("Control","MPP"))
p1 <- ggplot(dat,aes(Sample,Proportion,fill = Cell_type)) +
  geom_bar(stat = "identity") +
  labs(fill = "Cell Type",x = "",y = "Estiamted Proportion") +
  theme_bw() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "right") +
  guides(fill = guide_legend( ncol = 1, byrow = TRUE))+ #图例从多列列成一列
  scale_x_discrete(limits=rownames(re1))+ #对x轴按照之前样品的顺序排序
  scale_y_continuous(expand = c(0.01,0)) +
  scale_fill_manual(values = mypalette(28))

#画分组bar
Var1 = re1$group #high risk & low risk的数量
Var2=c(1:length(row.names(re1))) #high risk & low risk长度，从1开始
annotation_col<- data.frame(Var1 = re1$group,
                            Var2=c(1:length(row.names(re1))),
                            value=1)
annotation_col$Var1 <- factor(annotation_col$Var1,levels = c("Control","MPP"))
p2 <- ggplot(dat, aes(Var2, Var1),size=0.5)+
  geom_raster(aes(Var2,value,fill = Var1), data= annotation_col)+ 
  labs(x = "", y = "",fill="group")+
  theme_void()+
  theme(legend.position = "right",legend.text=element_text(size=8),
        legend.title = element_text(size=10))+
  scale_x_discrete(name="")+
  scale_fill_manual(labels=c("Control","MPP"),
                    values =c("#91D1C2FF","#FF7F00"))+
  theme(plot.margin = margin(0, 0, 0, 0, "cm"))

#拼图
pdf('fig8-1.Immune_Cell_rate.pdf',height = 8,width = 10)
plot_grid(p2,p1,
          rel_heights = c(0.06,1), #相对于p1的0.03/1
          label_x=0,
          label_y=1,
          align = 'v',ncol = 1,greedy = F)
dev.off()

#免疫细胞的差异
library(ggpubr)
library(ggplot2)
dat$group <- factor(dat$group,levels = c("Control","MPP")) #定义因子
table(re1$group)
# Controlnumber <- 483
# Casenumber <- 373
# d <- c()
# e <- c()
# for(i in colnames(re2)){
#   a = median(re2[c(1:Controlnumber),i])
#   b = median(re2[-c(1:Controlnumber),i])
#   pa <-  wilcox.test(re2[c(1:Controlnumber),i],re2[-c(1:Controlnumber),i])
#   p = pa$p.value
#   c = if_else(p>0.05,"black",if_else(a>b,"#377EB8","#DC0000FF"))
#   d <- c(d,c)
# }
d <- c()
e <- c()
for(i in colnames(re1)[-1]){
  a = median(re1[,i][which(re1$group %in% "Control")])
  b = median(re1[,i][which(re1$group %in% "MPP")])
  pa <-  t.test(re1[,i][which(re1$group %in% "Control")],re1[,i][which(re1$group %in% "MPP")])
  p = pa$p.value
  c = if_else(p>0.05,"black",if_else(a>b,"#377EB8","#DC0000FF"))
  d <- c(d,c)
}
e <- c(d,d)

pdf('fig2-1B.Immune_Box.pdf',width=12,height = 6)
ggplot(dat,aes(x=Cell_type,y=Proportion),palette = "jco", add = "jitter")+
  #geom_boxplot(aes(fill=group),position=position_dodge(0.1),width=0.2,size=0.1,linetype="solid",col=e)+
  geom_boxplot(aes(fill=group),position=position_dodge(0.5),width=0.4)+
  labs(x = "", y = "ssGSEA Score")+
  scale_fill_manual(values = c("#91D1C2FF","#FF7F00")) +
  scale_x_discrete(limits=colnames(re2))+ #对x轴按照顺序排序
  theme(#plot.margin=unit(rep(0.5,4), 'lines'),
    panel.background=element_rect(fill='transparent',color='black'),
    panel.border=element_rect(fill='transparent', color='transparent'),
    panel.grid=element_blank(),#去网格线
    axis.line = element_line(colour = "black"),
    #axis.title.x = element_blank(),#去x轴标签
    axis.title.y=element_text(face = "bold",size = 18),#y轴标签加粗及字体大小
    axis.title.x=element_text(face = "bold",size = 18),#X轴标签加粗及字体大小     
    axis.text.y = element_text(size = 14),#y坐标轴刻度标签加粗
    axis.text.x = element_text(size = 14, vjust = 1, hjust = 1, angle = 45,color = d),#x坐标轴刻度标签加粗 
    axis.ticks = element_line(color='black'),
    # axis.ticks.margin = unit(0.8,"lines"),
    legend.title=element_blank(),
    legend.position="top",
    #legend.position=c(0.93, 0.8),#图例在绘图区域的位置
    legend.direction = "horizontal",
    legend.text = element_text(face = "bold",size = 14,margin = margin(r=8)))+
  #guides(fill = guide_legend( ncol = 1, byrow = TRUE))+ #图例分2列
  stat_compare_means(aes(group = group),label = "p.signif",method="wilcox.test")
dev.off()

#差异免疫细胞
d1 <- data.frame(d)
rownames(d1) <- colnames(re1)[-1]
d1 <- subset(d1,d!="black")
re3 <- re2[,rownames(d1)]
colnames(re3)
#8.-2 免疫浸润ssGSEA####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/08_Immune/")
#load("../Rdata/08_ssGSEA.Rdata")
library(RColorBrewer)
library(radiant.data)
library(aplot)
library(cowplot)
library(pheatmap)
library(ggpubr)
library(GSEABase)
library(GSVA)
library(devtools)
library(ggcor)
library(dplyr)
data <- read.csv("../../01_data/01_NN/lncRNA/mRNA&lncRNA_FPKM.csv",row.names=1,check.names = F)
Group <- read.csv("../../01_data/01_NN/group.csv",row.names = 1) %>% dplyr::select(group)
data <- data[,rownames(Group)]
gmtFile="D:/work/文件/工具/免疫浸润/mmc3.gmt"
geneSet=getGmt(gmtFile,
               geneIdType=SymbolIdentifier())
ssgseaScore=gsva(as.matrix(data), geneSet, method='ssgsea', kcdf='Gaussian', abs.ranking=TRUE)

range(ssgseaScore)
ssgseaOut <- as.data.frame(t(ssgseaScore))
ssgseaOut <- merge(Group,ssgseaOut,by="row.names")

row.names(ssgseaOut) <- ssgseaOut[,1]
ssgseaOut <- ssgseaOut[,-1]
ssgseaOut <- ssgseaOut[rownames(Group),]
write.csv(ssgseaOut,"ssgsea_result.csv",row.names = T,quote = F)
#ssgseaOut <- read.csv("ssgsea_result.csv",row.names = 1,check.names = F)
re1 <- ssgseaOut
colnames(re1)[1] <- "group"
table(re1$group)
re1$group <- factor(re1$group,levels = c("Control","MPP"))

table(re1$group) 
re2 = re1[,-1]  #分组信息
mypalette <- colorRampPalette(brewer.pal(8,"Set3"))
dat_cell <- re2 %>% as.data.frame() %>%rownames_to_column("Sample") %>%gather(key = Cell_type,value = Proportion,-Sample)
#提取数据
dat_group = gather(re1,Cell_type,Proportion,-group )
#合并分组
dat = cbind(dat_cell,dat_group$group)
colnames(dat)[4] <- "group"
##柱状图
table(dat$group)
dat$group <- factor(dat$group,levels = c("Control","MPP"))
p1 <- ggplot(dat,aes(Sample,Proportion,fill = Cell_type)) +
  geom_bar(stat = "identity") +
  labs(fill = "Cell Type",x = "",y = "ssGSEA Score") +
  theme_bw() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "right",
        legend.key.size = unit(12, "pt")) + #图例大小
  guides(fill = guide_legend( ncol = 1, byrow = TRUE))+ #图例从多列列成一列
  scale_x_discrete(limits=rownames(re1))+ #对x轴按照之前样品的顺序排序
  scale_y_continuous(expand = c(0.01,0)) +
  scale_fill_manual(values = mypalette(28))

#画分组bar
Var1 = re1$group #high risk & low risk的数量
Var2=c(1:length(row.names(re1))) #high risk & low risk长度，从1开始
annotation_col<- data.frame(Var1 = re1$group,
                            Var2=c(1:length(row.names(re1))),
                            value=1)
annotation_col$Var1 <- factor(annotation_col$Var1,levels = c("Control","MPP"))
p2 <- ggplot(dat, aes(Var2, Var1),size=0.5)+
  geom_raster(aes(Var2,value,fill = Var1), data= annotation_col)+ 
  labs(x = "", y = "",fill="group")+
  theme_void()+
  theme(legend.position = "right",legend.text=element_text(size=8),
        legend.title = element_text(size=10),
        legend.key.size = unit(12, "pt"))+
  scale_x_discrete(name="")+
  scale_fill_manual(labels=c("Control","MPP"),
                    values =c("#91D1C2FF","#FF7F00"))
#+theme(plot.margin = margin(0, 0, 0, 0, "cm"))

#拼图
pdf('fig8-1.Immune_Cell_rate.pdf',height = 8,width = 10)
plot_grid(p2,p1,
          rel_heights = c(0.06,1), #相对于p1的0.03/1
          label_x=0,
          label_y=1,
          align = 'v',ncol = 1,greedy = F)
dev.off()


#免疫细胞的差异
library(ggpubr)
library(ggplot2)
dat$group <- factor(dat$group,levels = c("Control","MPP")) #定义因子
table(re1$group)
# Controlnumber <- 483
# Casenumber <- 373
# d <- c()
# e <- c()
# for(i in colnames(re2)){
#   a = median(re2[c(1:Controlnumber),i])
#   b = median(re2[-c(1:Controlnumber),i])
#   pa <-  wilcox.test(re2[c(1:Controlnumber),i],re2[-c(1:Controlnumber),i])
#   p = pa$p.value
#   c = if_else(p>0.05,"black",if_else(a>b,"#377EB8","#DC0000FF"))
#   d <- c(d,c)
# }
d <- c()
e <- c()
for(i in colnames(re1)[-1]){
  a = median(re1[,i][which(re1$group %in% "Control")])
  b = median(re1[,i][which(re1$group %in% "MPP")])
  pa <-  t.test(re1[,i][which(re1$group %in% "Control")],re1[,i][which(re1$group %in% "MPP")])
  p = pa$p.value
  c = if_else(p>0.05,"black",if_else(a>b,"#377EB8","#DC0000FF"))
  d <- c(d,c)
}
e <- c(d,d)

pdf('fig2-1B.Immune_Box.pdf',width=12,height = 6)
ggplot(dat,aes(x=Cell_type,y=Proportion),palette = "jco", add = "jitter")+
  #geom_boxplot(aes(fill=group),position=position_dodge(0.1),width=0.2,size=0.1,linetype="solid",col=e)+
  geom_boxplot(aes(fill=group),position=position_dodge(0.5),width=0.4)+
  labs(x = "", y = "ssGSEA Score")+
  scale_fill_manual(values = c("#91D1C2FF","#FF7F00")) +
  scale_x_discrete(limits=colnames(re2))+ #对x轴按照顺序排序
  theme(#plot.margin=unit(rep(0.5,4), 'lines'),
    panel.background=element_rect(fill='transparent',color='black'),
    panel.border=element_rect(fill='transparent', color='transparent'),
    panel.grid=element_blank(),#去网格线
    axis.line = element_line(colour = "black"),
    #axis.title.x = element_blank(),#去x轴标签
    axis.title.y=element_text(face = "bold",size = 18),#y轴标签加粗及字体大小
    axis.title.x=element_text(face = "bold",size = 18),#X轴标签加粗及字体大小     
    axis.text.y = element_text(size = 14),#y坐标轴刻度标签加粗
    axis.text.x = element_text(size = 14, vjust = 1, hjust = 1, angle = 45,color = d),#x坐标轴刻度标签加粗 
    axis.ticks = element_line(color='black'),
    # axis.ticks.margin = unit(0.8,"lines"),
    legend.title=element_blank(),
    legend.position="top",
    #legend.position=c(0.93, 0.8),#图例在绘图区域的位置
    legend.direction = "horizontal",
    legend.text = element_text(face = "bold",size = 14,margin = margin(r=8)))+
  #guides(fill = guide_legend( ncol = 1, byrow = TRUE))+ #图例分2列
  stat_compare_means(aes(group = group),label = "p.signif",method="wilcox.test")
dev.off()

#差异免疫细胞
d1 <- data.frame(d)
rownames(d1) <- colnames(re1)[-1]
d1 <- subset(d1,d!="black")
re3 <- re2[,rownames(d1)]
colnames(re3)


# 
# #免疫细胞相关性热图
# library(psych)
# library(ggcor)
# cor_hub_imm <- corr.test(re2,method = "spearman",adjust="BH")
# cmt_imm <- cor_hub_imm$r # max:FUNDC1,TOMM20
# pmt_imm <- cor_hub_imm$p
# write.csv(cmt_imm, file = "ImmuneCell_All_cor.csv")
# write.csv(pmt_imm, file = "ImmuneCell_All_pvalue.csv")
# 
# pdf(file = "fig6-3.ImmuneCell_cor.pdf",height=8,width=9,onefile=FALSE)
# quickcor(re2,type = "lower",method="spearman",cor.test = T)+  #type = "lower"下半图显示
#   geom_circle2()+
#   #geom_star(n = 3)+
#   theme(text = element_text(size = 13),
#         axis.text.x = element_text(size = 12),
#         axis.text.y = element_text(size = 12),
#         #legend.position=c(0.9,0.9),
#         legend.position="right",
#         legend.text=element_text(size = 13))+
#   scale_fill_gradient2(low = "#4169E1", high = "#FF7F00")+
#   geom_mark(r = NA,size = 1.2) + #框内显著性
#   #geom_cross()+
#   scale_size_manual(values = c(2, 0.5, 2)) +
#   scale_colour_manual(values = c("#FF9933", "#0066CC", "#999999"))
# dev.off()
# 
# #生物标志物与免疫细胞
# #hub表达量
# #data <- read.csv("../../data/TCGA_OV/TCGA_OV_fpkm.txt",header=T,sep="\t",check.names = FALSE)
# #group <- read.csv("../../data/1.GSE21942/GSE21942_all_group.txt",sep="\t",row.names = 1,header=T,check.names = FALSE)
# data <- data[,rownames(re1)]
# hubgene <- read.csv("../04_machine/machine_venn.csv",check.names = FALSE)
# rownames(hubgene) <- hubgene[,1];hubgene <- hubgene%>%dplyr::select(1)
# hub_expr <- merge(hubgene,data,by="row.names")
# rownames(hub_expr) <- hub_expr[,1];hub_expr <- hub_expr[,-c(1:2)]
# hub_expr <- data.frame(t(hub_expr))
# hub_expr <- hub_expr[rownames(re2),]
# #相关性计算
# #生物标志物与差异免疫细胞
# library(psych)
# library(ggcor)
# #library(ggcorrplot)
# #差异免疫细胞
# d1 <- data.frame(d)
# rownames(d1) <- colnames(re1)[-1]
# d1 <- subset(d1,d!="black")
# re3 <- re2[,rownames(d1)]
# colnames(re3)
# 
# 
# cor_hub_imm <- corr.test(hub_expr,re3,method = "spearman",adjust="BH")
# cmt_imm_hub <- cor_hub_imm$r # max:FUNDC1,TOMM20
# pmt_imm_hub <- cor_hub_imm$p
# max(cmt_imm_hub)
# min(cmt_imm_hub)
# write.csv(cmt_imm_hub, file = "hub_ImmuneCell_cor.csv")
# write.csv(pmt_imm_hub, file = "hub_ImmuneCell_pvalue.csv")
# 
# pdf(file = "fig6-4.hub_ImmuneCell_cor.pdf",height=5,width=12,onefile=FALSE)
# 
# quickcor(hub_expr,re3,method="spearman",cor.test = T)+ 
#   #geom_circle2()+ 
#   geom_star(n = 5)+
#   theme(text = element_text(size = 13),
#         axis.text.x = element_text(size = 12),
#         axis.text.y = element_text(size = 12),
#         #legend.position=c(0.9,0.9),
#         legend.position="right",
#         legend.text=element_text(size = 13))+
#   scale_fill_gradient2(low = "#4169E1", high = "#FF7F00")+ 
#   geom_mark(r = NA,size = 2.8) + #框内显著性
#   #geom_cross()+ 
#   scale_size_manual(values = c(2, 0.5, 2)) +
#   scale_colour_manual(values = c("#FF9933", "#0066CC", "#999999"))
# dev.off()

save.image("../Rdata/02_ssGSEA.Rdata")
load("../Rdata/02_ssGSEA.Rdata")
#8.-3 免疫浸润Xcell
install.packages("remotes")
library(remotes)
remotes::install_github("omnideconv/immunedeconv")



#9. TF####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/09_TF/")
TF <- read.table("ENCODE_ChIP-seq.tsv",sep="\t",check.names = F,header = T)
colnames(TF)
TF1 <- TF %>% as_tibble() %>%
  separate_rows("Overlapping_Genes", sep = ",")
TF1[TF1==""] <- NA
TF1 <- na.omit(TF1)
length(table(TF1$TF)) #70
length(table(TF1$Overlapping_Genes)) #5
write.table(TF1,"TF-mRNA.txt",sep="\t",row.names = F,col.names = T,quote = F)

DEmRNA <- read.csv("../01_DEG/mRNA/diffSig_mRNA_FC0.5_pvalue0.05.csv",row.names = 1)
TF1 <- TF1[TF1$TF%in%rownames(DEmRNA),]
length(table(TF1$TF)) #8
length(table(TF1$Overlapping_Genes)) #4
write.table(TF1,"DE-TF-mRNA.txt",sep="\t",row.names = F,col.names = T,quote = F)

#10. Drug####
#10-1 COREMINE####
library(xlsx)
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/10_Drug/coremine/")
TICRR <- read.table("coremine_medical_TICRR.txt",sep="\t",header = T)
colnames(TICRR)
TICRR <- subset(TICRR,Significance<0.05)

DHCR24 <- read.table("coremine_medical_DHCR24.txt",sep="\t",header = T)
DHCR24 <- subset(DHCR24,Significance<0.05)

CEACAM19 <- read.table("coremine_medical_CEACAM19.txt",sep="\t",header = T)
CEACAM19 <- subset(CEACAM19,Significance<0.05)

ERRFI1 <- read.table("coremine_medical_ERRFI1.txt",sep="\t",header = T)
ERRFI1 <- subset(ERRFI1,Significance<0.05)

SPIRE1 <- read.table("coremine_medical_SPIRE1.txt",sep="\t",header = T)
SPIRE1 <- subset(SPIRE1,Significance<0.05)

COREMINE <- rbind(TICRR,DHCR24,CEACAM19,ERRFI1,SPIRE1)
COREMINE <- COREMINE%>%distinct(Selection, `Association.Name`,.keep_all = TRUE)
table(COREMINE$Selection)
length(table(COREMINE$Association.Name)) #118
write.xlsx(COREMINE, file ="COREMINE_result.xlsx", row.names = FALSE, sheetName = "Sheet1")

#10-2. CTD####
library(xlsx)
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/10_Drug/CTD/")
TICRR <- read.csv("CTD_TICRR.csv")
table(TICRR$Gene.Symbol);table(TICRR$Interaction.Actions)
TICRR$Interaction.Actions <- gsub("[^[:alnum:]///' ]","_",TICRR$Interaction.Actions)
table(TICRR$Gene.Symbol);table(TICRR$Interaction.Actions)
TICRR <- TICRR[grep("decreases_expression",TICRR$Interaction.Actions),] #decreases_expression;increases_expression
TICRR <- TICRR[!duplicated(TICRR$Chemical.Name),]
length(table(TICRR$Chemical.Name)) #34
nrow(TICRR) #34

DHCR24 <- read.csv("CTD_DHCR24.csv")
#table(DHCR24$Gene.Symbol);table(DHCR24$Interaction.Actions)
DHCR24$Interaction.Actions <- gsub("[^[:alnum:]///' ]","_",DHCR24$Interaction.Actions)
#table(DHCR24$Gene.Symbol);table(DHCR24$Interaction.Actions)
DHCR24 <- DHCR24[grep("decreases_expression",DHCR24$Interaction.Actions),] #decreases_expression;increases_expression
DHCR24 <- DHCR24[!duplicated(DHCR24$Chemical.Name),]
length(table(DHCR24$Chemical.Name)) #104
nrow(DHCR24) #104

CEACAM19 <- read.csv("CTD_CEACAM19.csv")
#table(CEACAM19$Gene.Symbol);table(CEACAM19$Interaction.Actions)
CEACAM19$Interaction.Actions <- gsub("[^[:alnum:]///' ]","_",CEACAM19$Interaction.Actions)
#table(CEACAM19$Gene.Symbol);table(CEACAM19$Interaction.Actions)
CEACAM19 <- CEACAM19[grep("decreases_expression",CEACAM19$Interaction.Actions),] #decreases_expression;increases_expression
CEACAM19 <- CEACAM19[!duplicated(CEACAM19$Chemical.Name),]
length(table(CEACAM19$Chemical.Name)) #13
nrow(CEACAM19) #13

ERRFI1 <- read.csv("CTD_ERRFI1.csv")
#table(ERRFI1$Gene.Symbol);table(ERRFI1$Interaction.Actions)
ERRFI1$Interaction.Actions <- gsub("[^[:alnum:]///' ]","_",ERRFI1$Interaction.Actions)
#table(ERRFI1$Gene.Symbol);table(ERRFI1$Interaction.Actions)
ERRFI1 <- ERRFI1[grep("decreases_expression",ERRFI1$Interaction.Actions),] #decreases_expression;increases_expression
ERRFI1 <- ERRFI1[!duplicated(ERRFI1$Chemical.Name),]
length(table(ERRFI1$Chemical.Name)) #83
nrow(ERRFI1) #83

SPIRE1 <- read.csv("CTD_SPIRE1.csv")
#table(SPIRE1$Gene.Symbol);table(SPIRE1$Interaction.Actions)
SPIRE1$Interaction.Actions <- gsub("[^[:alnum:]///' ]","_",SPIRE1$Interaction.Actions)
#table(SPIRE1$Gene.Symbol);table(SPIRE1$Interaction.Actions)
SPIRE1 <- SPIRE1[grep("decreases_expression",SPIRE1$Interaction.Actions),] #decreases_expression;increases_expression
SPIRE1 <- SPIRE1[!duplicated(SPIRE1$Chemical.Name),]
length(table(SPIRE1$Chemical.Name)) #25
nrow(SPIRE1) #25

CTD <- rbind(TICRR,DHCR24,CEACAM19,ERRFI1,SPIRE1)
table(CTD$Gene.Symbol)
# COX10 MRPS24  MRPS9 
# 24     23     22
length(table(CTD$Chemical.Name)) #203
nrow(CTD) #259
write.xlsx(CTD, file ="CTD_result.xlsx", row.names = FALSE, sheetName = "Sheet1")

#11. ceRNA Sans####
library(ggalluvial)
library(RColorBrewer)
mypalette <- colorRampPalette(brewer.pal(8,"Set3"))
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/11_ceRNA_Sans/")
mRNA <- read.csv("../05_ceRNA/miRNA_mRNA_select.csv")
hub <- read.csv("../06_Machine/machine_venn.csv")
mRNA <- mRNA[mRNA$mRNA%in%hub$Symbol,]

lncRNA <- read.csv("../05_ceRNA/miRNA_lncRNA_select.csv")
lnc_ce <- merge(mRNA,lncRNA,by="miRNA")%>%dplyr::select(lncRNA,miRNA,mRNA)
length(table(lnc_ce$miRNA));length(table(lnc_ce$mRNA));length(table(lnc_ce$lncRNA))
write.csv(lnc_ce,"lncRNA_miRNA_mRNA.csv",row.names = F)
pdf(file="fig11-1.lncRNA_miRNA_mRNA_san.pdf",width=8,height=6,onefile=F)
ggplot(lnc_ce, aes(axis1 = lncRNA, axis2 = miRNA, axis3 = mRNA)) +
  geom_alluvium(aes(fill = mRNA), width = 0.5) +
  geom_stratum(width = 1/8) +
  guides(fill = "none") +
  #geom_label(stat = "stratum",aes(label = after_stat(stratum)))+
  scale_fill_brewer(type = "qual",palette = "Set3")+
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  coord_flip() +
  theme_void()
dev.off()

circRNA <- read.csv("../05_ceRNA/miRNA_circRNA_select.csv")
circRNA_ce <- merge(mRNA,circRNA,by="miRNA")%>%dplyr::select(circRNA,miRNA,mRNA)
length(table(circRNA_ce$miRNA));length(table(circRNA_ce$mRNA));length(table(circRNA_ce$circRNA))
write.csv(circRNA_ce,"circRNA_miRNA_mRNA.csv",row.names = F)
pdf(file="fig11-2.circRNA_miRNA_mRNA_san.pdf",width=9,height=6,onefile=F)
ggplot(circRNA_ce, aes(axis1 = circRNA, axis2 = miRNA, axis3 = mRNA)) +
  geom_alluvium(aes(fill = mRNA), width = 0.5) +
  geom_stratum(width = 1/8) +
  guides(fill = "none") +
  #geom_label(stat = "stratum",aes(label = after_stat(stratum)))+
  scale_fill_brewer(type = "qual",palette = "Set3")+
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.5) +
  coord_flip() +
  theme_void()
dev.off()
#12. 表达量验证####
#12.1 训练集####
setwd("D:/work/2023/2023.09/R2_NN-0129-3/02_result/Expr/")
library(tidyverse)
library(dplyr)
library(ggplot2)
require(ggsci)
library(ggpubr)
library(pheatmap)
rm(list = ls())
GEO <- "NN"
geneexpr <- read.csv("../../01_data/01_NN/lncRNA/mRNA&lncRNA_FPKM.csv",row.names = 1,header=T,check.names = FALSE)
group <- read.csv("../../01_data/01_NN/group.csv",header=T,row.names=1,check.names = F)
geneexpr <- geneexpr[,rownames(group)]
#geneexpr <- log2(geneexpr+1)
data <- as.data.frame(t(geneexpr))
gene <- read.csv("../06_Machine/machine_venn.csv",check.names = F)
gene1 <- gene$Symbol

data <- data[rownames(group),]
data$ID_REF <- rownames(data)
data <- dplyr::select(data,ID_REF,gene1)
data1 <- dplyr::select(data,gene1)
table(group$group)
data<-data.frame(data,"Group"=rep(c("Control","MPP"), 
                                  c(8,8))) 
mydata<-data %>% 
  ## 基因表达数据gather,gather的范围应调整
  #将B_cells_naive列到Neutrophils列进行合并，宽数据变成长数据（原来列名放到行），原来的列名指定为”gene“
  gather(key="gene",value="Expression",gene1)%>% 
  dplyr::select(ID_REF,gene,Expression,everything())
#绘图
mydata$Group <- factor(mydata$Group,levels = c("Control","MPP"))

d <- c()
e <- c()
for(x in colnames(data)[-c(1,ncol(data))]){
  a = median(data[,x][which(data$Group %in% "Control")])
  b = median(data[,x][which(data$Group %in% "MPP")])
  pa <-  t.test(data[,x][which(data$Group %in% "Control")],data[,x][which(data$Group %in% "MPP")])
  p = pa$p.value
  c = if_else(p>0.05,"black",if_else(a>b,"#377EB8","#DC0000FF"))
  d <- c(d,c)
}

#半边小提琴图
library(ggunchained)
P <- ggplot(mydata,aes( x = gene,y = Expression, fill = Group)) + #fill按照分组区分颜色
  #geom_violin(position = position_dodge(0.5),scale = "area",cex=1.2,trim = F)+
  geom_split_violin(scale = "area",alpha=0.4,trim = F)+
  #geom_half_violin()+
  #geom_flat_violin() +
  geom_boxplot(position = position_dodge(0.25),width=0.2,alpha=0.1,color="black") + #绘制箱线图
  scale_fill_manual(values=c("#91D1C2FF","#FF7F00"))+ #自定义分组颜色
  scale_x_discrete(limits=gene1)+
  labs(x="",y="Expression level")+ #,title = GEO
  theme_bw() + #主题
  theme(#plot.margin=unit(rep(3,4),'lines'), #画布边界
    legend.position = 'top',#图例在上'top','bottom','right','left'
    text = element_text(size = 16), #文本字体
    axis.line = element_line(color = "black"),
    axis.title = element_text(face="bold",size = 18), #xy轴标题
    axis.text.x=element_text(face="bold",size = 14,angle=0,vjust = 0.5,color = d),#x轴文本字体大小，角度，下移0.5
    axis.text.y=element_text(size = 12),
    plot.title=element_text(hjust=0.5),
    panel.border = element_blank(),
    panel.background = element_blank(),
    panel.grid.major =element_blank(),
    panel.grid.minor = element_blank()) + #去边框，去背景
  stat_compare_means(label = "p.signif", size=6,label.y=max(mydata$Expression)+0.5,method = "t.test") #加显著性，p值，t检验 label.y=max(mydata$Expression)+1.5,

pdf(file=paste0("fig9A.train_",GEO,"_Expr.pdf"),width=9,height=4.5,onefile=F)
print(P)
dev.off()

P <- ggboxplot(mydata,x = "gene",y = "Expression", color = "Group",palette="jco",add="jitter")+ #,notch = T
  scale_color_manual(values=c("#91D1C2FF","#FF7F00"))+ #自定义分组颜色
  #scale_x_discrete()+
  labs(x="",y="Expression level",title = GEO)+
  theme_bw() + #主题
  theme(#plot.margin=unit(rep(3,4),'lines'), #画布边界
    legend.position = 'top',#图例在上'top','bottom','right','left'
    text = element_text(size = 20), #文本字体
    axis.line = element_line(color = "black"),
    axis.title = element_text(face="bold",size = 18), #xy轴标题
    axis.text.x=element_text(face="bold",size = 18,angle=0,vjust = 0.5,color = d),#x轴文本字体大小，角度，下移0.5
    axis.text.y=element_text(size = 12),
    panel.border = element_blank(),
    plot.title=element_text(hjust=0.5),
    panel.background = element_blank(),
    panel.grid.major =element_blank(),
    panel.grid.minor = element_blank()) + #去边框，去背景
  stat_compare_means(aes(group = Group),label = "p.signif", size=6,method = "wilcox.test")

pdf(file=paste0("fig4-6A.train_",GEO,"_Expr.pdf"),width=7,height=5,onefile=F)
print(P)
dev.off()
