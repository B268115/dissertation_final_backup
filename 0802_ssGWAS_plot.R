####################################################################################
## This R program is for creating plots for single-step GWAS results by blupf90 programs
## 1. Manhattan plot 
## 2. qq plot
## 3. genomic lambda calculation, and lambda correction if needed
## (By Bingjie Li)
####################################################################################

# # R package qqman is used 
# install.packages("qqman")
library("qqman")

# set working directory
setwd("C:/Users/prani/OneDrive - University of Edinburgh/Tugas_Akhir/GWAS/week_0707_runall")

## read in GWAS results -----------
data <-read.table("outputs/0711_compilations/chrsnp_pval",header=F,stringsAsFactors=F)
head(data)
str(data)
colnames(data) <- c("trait","effect","minus_log10_p_value","seq","CHR","POS")

## change column of -log10(p) into P-value -------------
head(data)
summary(data$minus_log10_p_value)
data$p_value <- 10^(- data$minus_log10_p_value)
summary(data$p_value)
head(data)
summary(data$p_value_new)

## thresholds ------------------
data$genomewide_p <- 0.05/length(data[,1])
data$genomewide_p
value_genomewideline <- -log10(0.05/length(data[,1]))
value_genomewideline
data$suggestive_p <- 1/length(data[,1])
data$suggestive_p
value_suggestiveline <-  -log10(1/length(data[,1]))
value_suggestiveline

# OUTPUT top 1000 snps by p_value
top <- data[order(data$p_value,decreasing = F),]
top <- top[1:1000,]
head(top)
write.csv(top,"top_1000_pvalue.csv",row.names = F)

### Manhatton plot for autosomes ###

tiff(file = "./Manhattan_plot_tested.tiff",res = 300, width = 3600, height = 1000)
par(mar = c(4,6,1,1)) 
# draw for autosome
data_aut <- subset(data,data$CHR <= 29) 
manhattan(data_aut, 
          chr = "CHR", bp = "POS", p = "p_value", snp = "seq", 
          col = c("gray10", "gray60"), chrlabs = NULL, 
          suggestiveline = -log10(1/length(data[,1])), genomewideline = -log10(0.05/length(data[,1])), 
          highlight = NULL, logp = TRUE, annotatePval = NULL, annotateTop = FALSE, 
          ylim=c(0,10),cex.lab=1.5,cex=0.55
          #ylim=c(0,max(-log10(data$p_value))+3),cex.lab=1.5,cex=0.55
          #highlight = snpsOfInterest
)
dev.off()


# Manhatton plot WITHOUT suggestive line
tiff(file = "./Manhattan_plot2.tiff",res = 300, width = 3600, height = 1000)
par(mar = c(4,6,1,1)) 
manhattan(data_aut, 
          chr = "CHR", bp = "POS", p = "p_value", snp = "seq", 
          col = c("gray10", "gray60"), chrlabs = NULL, 
          genomewideline = -log10(0.05/length(data[,1])), suggestiveline = FALSE,
          highlight = NULL, logp = TRUE, annotatePval = NULL, annotateTop = FALSE, 
          ylim=c(0,max(-log10(data$p_value))+3),cex.lab=1.5,cex=0.55
          #highlight = snpsOfInterest
)
dev.off()


# var explained by window ####
#### read in window-based GWAS results --------------
data2 <-read.table("outputs/0711_compilations/chrsnpvar",header=F,stringsAsFactors=F)
head(data2)
str(data2)
colnames(data2) <- c("trait","effect","var","seq","CHR","POS")
summary(data2$var)

data2 <- subset(data2,data2$CHR <= 29) 

# OUTPUT top 1000 windows by variance
top2 <- data2[order(data2$var,decreasing = T),]
top2 <- top2[1:1000,]
head(top2)
write.csv(top2,"top_1000_var_20snp.csv",row.names = F)

# plot for var explained by windows
tiff(file = "./Var_explained_plot.tiff",res = 300, width = 6000, height = 1000)
par(mar = c(4,6,1,0.5)) 
manhattan(data2, 
          chr = "CHR", bp = "POS", p = "var", snp = "seq", 
          col = c("gray10", "gray60"), chrlabs = NULL, ylab="Variance explained %",
          suggestiveline = FALSE, genomewideline=FALSE,
          highlight = NULL, logp = FALSE, annotatePval = NULL, annotateTop = FALSE, 
          ylim=c(0,max(data2$var)+0.06),cex.lab=1.5,cex=0.55,
          main = "1Mb window"
          #highlight = snpsOfInterest
)
dev.off()


##############
##  QQ plot ##
##############

# APPLY qqman packages
tiff(file = "./QQplot_new.tiff",res = 300, width = 1500, height = 1500)
par(mar = c(4,4,1,1)) 

# draw for autosome
data_aut <- subset(data,data$CHR <= 29) 

qq(data_aut$p_value, main = "Q-Q plot of GWAS p-values", 
   #xlim = c(0, max(-log10(data$p_value))+2), 
   #ylim = c(0, max(-log10(data$p_value))+2), col = "blue4", cex = 1.5, las = 1)
   xlim = c(0, 10),
   ylim = c(0,10), col = "blue4", cex = 1.5, las = 1)
mtext("λ = 0.98", side = 4, line = -3, cex = 1.3)
dev.off()



###################################
## calculate genomic lambda #######
###################################
# z score test-statistics are used by blupf90 p-value derivation 
#z_score <- qnorm(1 - data$p_value/2,mean = 0,sd = 1)
z_score <- qnorm(data$p_value/2,mean = 0,sd = 1, lower.tail = F)
z2 <- z_score^2
lambda3 <- median(z2)/qchisq(0.5, df = 1)
lambda3
write.table(lambda3,"lambda_inflation.txt",quote = F,row.names = F,col.names = F)
write.table(lambda3,"lambda_inflation_corrected.txt",quote = F,row.names = F,col.names = F)


############################
## lambda post-correction ###
############################
#T2<-(data$beta^2)/(data$se^2)                 #For each SNP you divide your beta effect estimates by their squared standard error
#lambda<-median(T2)/0.456                      #You then estimate lambda by dividing the median of the previous by 0.456 (as recommended in Amin et al.)

z2 <- z2/1.265    # adjust by 1.265 for wl; 1.058 for sh; 

z2 <- z2/lambda3                                 #You divide the previous T2 by the estimated lambda
data$p_value_new<-pchisq(z2,df=1,lower.tail=F)       #Your new corrected p-values are estimated from a chi-square (as described in Amin et al)

### OUTPUT top 1000 snps by p_value_new
top <- data[order(data$p_value_new,decreasing = F),]
top <- top[1:1000,]
head(top)
write.csv(top,"top_1000_pvalue_corrected.csv",row.names = F)

# --------------------
# convert windows variant information to csv
library(dplyr)

## input windows variant file
#window_variance_file <- read.delim("outputs/0709_compilations_v3/windows_variance", header = FALSE, sep = " ")
window_variance_file <- read.table("outputs/0711_compilations/windows_variance", 
                                         header = FALSE, 
                                         fill = TRUE, 
                                         strip.white = TRUE)
window_variance_file
write.csv(window_variance_file, "outputs/window_variance_file.csv", row.names = FALSE)
