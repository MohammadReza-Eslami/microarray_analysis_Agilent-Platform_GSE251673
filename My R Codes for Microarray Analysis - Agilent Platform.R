###Micro array Data Analysis###
#Hello. Thank you for taking the time to read this content.
#Sincerely: Mohammad Reza Eslami



###################################################################################################
###################################################################################################
#calling of information (Full Raw Data of Micro-array from NCBI-GEO): GSE251673
setwd("C:/Users/Ravis/Desktop/My Microarray Project - Agilent Platform - TXT")

library(GEOquery)
get_my_GSE = getGEOSuppFiles("GSE251673")
View (get_my_GSE)
class (get_my_GSE)

head(rownames(get_my_GSE))
head(colnames(get_my_GSE))
write.table(get_my_GSE, "get_my_GSE---full RAW Data of GSE251673---rownamesT colnamesT.txt", quote = F, sep = "\t", row.names = T, col.names = T)



#see contents of my downloaded file
list.files("GSE251673")



#extract tar file and send content of it into new folder (myproject)
untar("GSE251673/GSE251673_RAW.tar", exdir = "GSE251673/myproject")
#find gz files in myproject
library(R.utils)
gz.files = list.files("GSE251673/myproject", pattern = "\\.gz$", full.names = TRUE)
#extract gz files to reach TXT files and then remove gz files
sapply(gz.files, gunzip, overwrite = TRUE, remove = TRUE)



#//////////////////////////////////////////////////////////////////////////////////////////////////////////////
#Meta Data
list.files("GSE251673/myproject")

sample_name = c("GSM7985880_con1.txt", "GSM7985881_con2.txt", "GSM7985882_con3.txt",
                "GSM7985883_uVB1.txt", "GSM7985884_uVB2.txt", "GSM7985885_uVB3.txt")

Group = c("C","C","C","T","T","T")

Meta_Data = data.frame(sample_name, Group)
View (Meta_Data)
colnames(Meta_Data) = c("FileName", "Type")
View (Meta_Data)



#//////////////////////////////////////////////////////////////////////////////////////////////////////////////
#Read Intensity 
setwd("C:/Users/Ravis/Desktop/My Microarray Project - Agilent Platform - TXT/GSE251673/myproject")
library(limma)

data = read.maimages(files = Meta_Data, source = "agilent", green.only = T)


#QC: Histogram Plot for Foreground Light (to find any possible ZERO data)
pdf("Histogram Plot for Foreground Light to find any possible ZERO data.pdf", width = 12, height = 8)
myplot = hist(data$E, breaks = 1000000, xlim = c(0,50), col = "lightcoral")
myplot
dev.off()

sum(data$E == 0)
sum(data$E < 10)

###################################################################################################
###################################################################################################










###################################################################################################
###################################################################################################
#QC: Box Plot of Foreground Light & Background Light
library(AgiMicroRna)

pdf("QC Box Plot of Foreground Light.pdf", width = 12, height = 8)
par(mar = c(10,4,4,2))
boxplot1 = boxplotMicroRna(log2(data$E), maintitle = "QC Box Plot of Foreground Light", colorfill = "blanchedalmond")
boxplot1
dev.off()


pdf("QC Box Plot of Background Light.pdf", width = 12, height = 8)
par(mar = c(10,4,4,2))
boxplot2 = boxplotMicroRna(log2(data$Eb), maintitle = "QC Box Plot of Background Light", colorfill = "blanchedalmond")
boxplot2
dev.off()


#////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
#QC: Density Plot of Foreground Light
pdf("Density Plot of Foreground Light.pdf", width = 12, height = 8)
par(mar = c(10,4,4,2))
my_density_plot = plotDensityMicroRna(log2(data$E), maintitle = "Density Plot of Foreground Light")
my_density_plot
dev.off()


#////////////////////////////////////////////////////////////////////////////////////////////////////////////
#QC: Hierarchical Clustering
pdf("Hierarchical Clustering of samples.pdf", width = 12, height = 8)
my_hierclus_plot = hierclusMicroRna(object = log2(data$E), methdis = "euclidean", methclu = "complete", sel = F)
my_hierclus_plot
dev.off()

###################################################################################################
###################################################################################################










###################################################################################################
###################################################################################################
#Normalization: Remove background readings from foreground readings
data_corrected = backgroundCorrect(RG = data, method = "normexp", offset = 15)
View (data_corrected)

data_norm = normalizeBetweenArrays(object = data_corrected, method = "quantile")
View(data_norm)

#///////////////////////////////////////////////////////////////////////////////////////////////////////
#QC: Box Plot of Foreground Light after normalization
pdf("QC Box Plot of Foreground Light after Normalization.pdf", width = 12, height = 8)
par(mar = c(10,4,4,2))
boxplot_norm = boxplotMicroRna(data_norm$E, maintitle = "QC Box Plot of Foreground Light after Normalization", colorfill = "darksalmon")
boxplot_norm
dev.off()

#///////////////////////////////////////////////////////////////////////////////////////////////////////
#QC: Density Plot of Foreground Light after normalization
pdf("Density Plot of Foreground Light after Normalization.pdf", width = 12, height = 8)
par(mar = c(10,4,4,2))
my_density_plot_norm = plotDensityMicroRna(data_norm$E, maintitle = "Density Plot of Foreground Light after Normalization")
my_density_plot_norm
dev.off()

#//////////////////////////////////////////////////////////////////////////////////////////////////////
#QC: Hierarchical Clustering after Normalization
pdf("Hierarchical Clustering of samples after Normalization.pdf", width = 12, height = 8)
my_hierclus_plot_norm = hierclusMicroRna(object = data_norm$E, methdis = "euclidean", methclu = "complete", sel = F)
my_hierclus_plot_norm
dev.off()

#///////////////////////////////////////////////////////////////////////////////////////////////////////
data_norm_E = data_norm$E
View(data_norm_E)
head(rownames(data_norm_E))
head(colnames(data_norm_E))
write.table(data_norm_E, "data_norm_E---Normalized Expression Data---colnamesT.txt", quote = F, sep = "\t", col.names = T)


#QC: Histogram Plot for Foreground Light after Normalization (to find any possible ZERO data)
data_norm_E = na.omit(data_norm_E)

pdf("Histogram Plot for Foreground Light after Normalization to find any possible ZERO data.pdf", width = 12, height = 8)
myplot_norm = hist(data_norm$E, breaks = 100, xlim = c(0,10), col = "darkturquoise", main = "Histogram of Foreground Signal After Normalization")
myplot_norm
dev.off()

#//////////////////////////////////////////////////////////////////////////////////////////////////////////
#Obtaining the "average readings" for each gene
data_norm_average = avereps (x = data_norm, ID = data_norm$genes$ProbeName)
View(data_norm_average)
class(data_norm_average)

head(rownames(data_norm_average))
head(colnames(data_norm_average))
write.table(data_norm_average, "data_norm_average---DATA---rownamesT colnamesT.txt", quote = F, sep = "\t", row.names = T, col.names = T)



data_norm_E_average = data_norm_average$E
View (data_norm_E_average)

head(rownames(data_norm_E_average))
head(colnames(data_norm_E_average))
write.table(data_norm_E_average, "data_norm_E_average---Normalized Expression Data after obtaining the average readings for each gene---rownamesT colnamesT.txt", quote = F, sep = "\t", row.names = T, col.names = T)

###################################################################################################
###################################################################################################










###################################################################################################
###################################################################################################
#DEG Analysis
library(limma)

Groups = c("Normal", "Normal", "Normal", "Tumor", "Tumor", "Tumor")
Design = model.matrix(~0+factor(Groups))
colnames(Design) = c("Normal", "Tumor")
View (Design)


myfit = lmFit (data_norm_average, design = Design)


mycontrast = makeContrasts(contrasts = "Normal - Tumor", levels = Design)
fit2 = contrasts.fit(fit = myfit, contrasts = mycontrast)

fit3 = eBayes(fit2, 0.01)


Results = topTable(fit3, adjust = "fdr", sort.by = "B", number = "Inf")
View(Results)

Results = Results[order(Results$adj.P.Val, decreasing = F), ]
View (Results)

head(rownames(Results))
head(colnames(Results))
write.table(Results, "Results---Final DEG Results---rownamesT colnamesT.txt", quote = F, sep = "\t", row.names = T, col.names = T)



#top_genes_100
data_norm_E_average_top100_genes = data_norm_E_average [rownames(Results)[1:100], ]
View (data_norm_E_average_top100_genes)
class(data_norm_E_average_top100_genes)

head(rownames(data_norm_E_average_top100_genes))
head(colnames(data_norm_E_average_top100_genes))
write.table(data_norm_E_average_top100_genes, "data_norm_E_average_top100_genes---Normalized Expression Data after obtaining the average readings for each gene - list of top 100 genes---rownamesT colnamesT.txt", quote = F, sep = "\t", row.names = T, col.names = T)

###################################################################################################
###################################################################################################










###################################################################################################
###################################################################################################
#Data Visualization: Volcano Plot (Results)

library (EnhancedVolcano)
pdf("Micro Array Volcano Plot.pdf", width = 12, height = 7)
EnhancedVolcano(Results,
                lab = Results$GeneName,
                x = "logFC",
                y = "adj.P.Val",
                title = "Micro Array Volcano Plot",
                selectLab = c("Mlana", "Cdh4", "Serpina9", "Gpr98", "Sprr2a2", "Ms4a10"),
                xlab = bquote(~Log[2]~ "fold change"),
                pCutoff = 0.05,
                FCcutoff = 2.0,
                pointSize = 1,
                labSize = 6,
                labCol = "black",
                labFace = "bold",
                boxedLabels = T,
                colAlpha = 4/5,
                legendPosition = "right",
                legendLabSize = 14,
                legendIconSize = 4,
                drawConnectors = T,
                widthConnectors = 1,
                colConnectors = "black"
)


dev.off()



#////////////////////////////////////////////////////////////////////////////////////////////////////////////
#Data Visualization:PCA Plot

pc = prcomp(t(data_norm_E_average))


library(factoextra)
my_pc_for_scree = prcomp(t(data_norm_E_average))

pdf("Scree_Plot.pdf", width = 8, height = 6)
# plot (ggplot-based object → needs print)
print(
  fviz_eig(my_pc_for_scree, addlabels = TRUE) +
    ggtitle("Scree Plot (PCA Variance Explained)")
)

dev.off()



pcr = data.frame(pc$x[,1:2], Group)
View(pcr)

library(ggplot2)
pdf("Micro Array PCA Plot.pdf", width = 12, height = 7)
ggplot(pcr, aes(x = PC1, y = PC2, color = Group)) + geom_point(size = 3)
dev.off()


library (factoextra)
fviz_eig (pc , addlabels = TRUE)


#//////////////////////////////////////////////////////////////////////////////////////////////////
#Data Visualization: Heat-map Plot (By data_norm_E_average_top100_genes)
library(pheatmap)
library(RColorBrewer)
library(gplots)

pdf("Micro Array Heatmap Plot for top genes 100.pdf", width = 18, height = 14)
pheatmap(data_norm_E_average_top100_genes,
         color = colorRampPalette(brewer.pal(9, "PuRd"))(100),
         fontsize = 12,
         cellwidth = 60,
         cellheight = 7,
         angle_col = 45,
         main = "top genes",
         fontsize_row = 6,
         fontsize_col = 12)

dev.off()


#Data Visualization: Heat-map Plot - correlation (data_norm_E_average)
pdf("Micro Array Heatmap Plot Normalized Correlation.pdf", width = 18, height = 14)
pheatmap(cor(data_norm_E_average),
         color = colorRampPalette(brewer.pal(11, "Spectral"))(100),
         fontsize = 15,
         cellwidth = 120,
         cellheight = 120,
         angle_col = 45,
         main = "GSM RMA Correlation",
         fontsize_row = 15,
         fontsize_col = 15)

dev.off()



###This is the END!!!###