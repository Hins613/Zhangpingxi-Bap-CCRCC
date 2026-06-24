#install.packages("ggvenn")


library(ggvenn)                    #引用包
diffFile="diff.txt"               #差异分析的结果文件
moduleFile="module_brown.txt"      #模块基因的文件
setwd("D:\\双酚A与肾透明细胞癌\\4.Disease")     #设置工作目录
geneList=list()

#读取差异分析的结果文件
rt=read.table("diff.txt", header=T, sep="\t", check.names=F)
geneNames=as.vector(rt[,1])               #提取差异基因的名称
geneNames=gsub("^ | $","",geneNames)     #去掉基因首尾的空格
uniqGene=unique(geneNames)                #对差异基因取unique
geneList[["DEG"]]=uniqGene

#读取模块基因的文件
rt=read.table(moduleFile, header=F, sep="\t", check.names=F)
geneNames=as.vector(rt[,1])               #提取模块基因的名称
geneNames=gsub("^ | $","",geneNames)     #去掉基因首尾的空格
uniqGene=unique(geneNames)                #对模块基因取unique
geneList[["WGCNA"]]=uniqGene

#绘制venn图
pdf(file="venn.pdf", width=6, height=6)
ggvenn(geneList,show_percentage = T,
  stroke_color = "white", stroke_size = 0.5,
  fill_color = c("#E41A1C","#1E90FF"),
  set_name_color =c("#E41A1C","#1E90FF"),
  set_name_size=6, text_size=4.5)
dev.off()

#输出并集基因
unionGenes=Reduce(union, geneList)
write.table(file="Disease.txt", unionGenes, sep="\t", quote=F, col.names=F, row.names=F)



