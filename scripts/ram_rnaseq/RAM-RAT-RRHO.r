#install RRHO2
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("RRHO", force = TRUE)

devtools::install_github("RRHO2/RRHO2", build_opts = c("--no-resave-data", "--no-manual"))


#load necessay packages
library(RRHO2)
library(devtools)

#Set working directory
setwd("//")

#Create function to to get values needed for RRHO
ReadFileForRRHO2 <- function(filename, gene_colname, pval_colname, logfc_colname, delimiter) {
  data_rrho <- read.delim(filename, sep = delimiter, stringsAsFactors = F, header = T) 
  # for some files, if you use read.table, you will get an EOF error. So better to use read.delim instead
  data_rrho <- as.data.frame(data_rrho)
  data_rrho[, gene_colname] <- toupper(data_rrho[, gene_colname])
  data_rrho <- subset(data_rrho, select = c(gene_colname, logfc_colname, pval_colname))
  colnames(data_rrho)[which(names(data_rrho) == logfc_colname)] <- "LFC"
  colnames(data_rrho)[which(names(data_rrho) == pval_colname)] <- "p.value"  
  data_rrho <- data_rrho[complete.cases(data_rrho), ]
  colnames(data_rrho)[which(names(data_rrho) == gene_colname)] <- "Symbol"  
  data_rrho$rrho_input <- -log10(data_rrho$p.value) * sign(data_rrho$LFC)
  data_rrho <- subset(data_rrho, select = c("Symbol", "rrho_input"))
  data_rrho$Symbol = make.names(data_rrho$Symbol, unique=TRUE)
  return(data_rrho)
}
#read in iiles as csv
RAM_AMY_MORvFOR <- ReadFileForRRHO2("RAM_AMY_MORvFOR.csv", "Symbol", "p.value", "LFC", ",")
RAM_BNST_MORvFOR <- ReadFileForRRHO2("RAM_BNST_MORvFOR.csv", "Symbol", "p.value", "LFC", ",")
RAM_PFC_MORvFOR <- ReadFileForRRHO2("RAM_PFC_MORvFOR.csv", "Symbol", "p.value", "LFC", ",")
RAM_HYP_MORvFOR <- ReadFileForRRHO2("RAM_HYP_MORvFOR.csv", "Symbol", "p.value", "LFC", ",")
RAT_HYP_LMvLF <- ReadFileForRRHO2 ("LetMale_v_LetFemale.csv", "Symbol", "p.value", "LFC", ",")
RAT_HYP_LMvVF <- ReadFileForRRHO2 ("LetMale_vs_VehFemale.csv", "Symbol", "p.value", "LFC",",")
RAT_HYP_LFvVF <- ReadFileForRRHO2 ("LetFemale_vs_VehFemale.csv", "Symbol", "p.value", "LFC",",")
RAT_HYP_Mounting_FPMvVEH <- ReadFileForRRHO2 ("Rat_Mounting_FPM_v_VEH.csv", "Symbol", "p.value", "LFC",",")
RAT_HYP_Proceptive_FPMvVEH <- ReadFileForRRHO2 ("ProceptiveLPMs_vs_VEH.csv", "Symbol", "p.value", "LFC",",")

#Comparisons below
#MOR vs FOR BNST-AMY----
#---- MOR vs FOR BNST AMY comparison
# MOR vs FOR BNST AMY comparison

#Make overlap lists for RRHO2 files

#extract list with overlapping genes for AMY BNST Comparison
common <- intersect(RAM_AMY_MORvFOR$Symbol, RAM_BNST_MORvFOR$Symbol)  
class(common)

write.csv(common,"overlap.csv")

#create df with only overlapping values for BNST AMY
RAM_AMY_BNST_MORvFOR.Overlap <-subset_data <- RAM_AMY_MORvFOR[RAM_AMY_MORvFOR$Symbol %in% common, ]
RAM_BNST_AMY_MORvFOR.Overlap <-subset_data <- RAM_BNST_MORvFOR[RAM_BNST_MORvFOR$Symbol %in% common, ]

#Create RRHO object. This is where you pick the comparisions you want to run
MORvFOR_BNST_AMY_RRHO_obj_1.M <-  RRHO2_initialize(RAM_AMY_BNST_MORvFOR.Overlap, RAM_BNST_AMY_MORvFOR.Overlap, labels = c("RAM_BNST_MORvFOR", "RAM_AMY_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(MORvFOR_BNST_AMY_RRHO_obj_1.M, maximum = 80, minimum = NULL)

dev.off()

#find the max p value of the data set 
max(MORvFOR_BNST_AMY_RRHO_obj_1.M$hypermat, na.rm = TRUE)

#MOR vs FOR PFC-AMY-----
# MOR vs FOR AMY PFC comparison
# #Make overlap lists for RRHO2 files

#extract list with overlapping genes for AMY PFC Comparison
common3 <- intersect(RAM_AMY_MORvFOR$Symbol, RAM_PFC_MORvFOR$Symbol)  
class(common3)

write.csv(common3,"overlap.csv")

#create df with only overlapping values for AMY PFC
RAM_AMY_PFC_MORvFOR.Overlap <-subset_data <- RAM_AMY_MORvFOR[RAM_AMY_MORvFOR$Symbol %in% common3, ]
RAM_PFC_AMY_MORvFOR.Overlap <-subset_data <- RAM_PFC_MORvFOR[RAM_PFC_MORvFOR$Symbol %in% common3, ]

#Create RRHO object. This is where you pick the comparisions you want to run
MORvFOR_PFC_AMY_RRHO_obj_1.M <-  RRHO2_initialize(RAM_AMY_PFC_MORvFOR.Overlap, RAM_PFC_AMY_MORvFOR.Overlap, labels = c("RAM_AMY_MORvFOR", "RAM_PFC_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(MORvFOR_PFC_AMY_RRHO_obj_1.M,maximum = 80, minimum = NULL)

#find the max p value of the data set 
max(MORvFOR_PFC_AMY_RRHO_obj_1.M$hypermat, na.rm = TRUE)

#MOR vs FOR AMY-HYP-----
# AMY HYP comparisons
# #Make overlap lists for RRHO2 files

#extract list with overlapping genes for AMY BNST Comparison
common2 <- intersect(RAM_AMY_MORvFOR$Symbol, RAM_HYP_MORvFOR$Symbol)  
class(common2)

write.csv(common2,"overlap2.csv")

#create df with only overlapping values for AMY HYP
RAM_AMY_HYP_MORvFOR.Overlap <-subset_data <- RAM_AMY_MORvFOR[RAM_AMY_MORvFOR$Symbol %in% common2, ]
RAM_HYP_AMY_MORvFOR.Overlap <-subset_data <- RAM_HYP_MORvFOR[RAM_HYP_MORvFOR$Symbol %in% common2, ]

#Create RRHO object. This is where you pick the comparisions you want to run
MORvFOR_HYP_AMY_RRHO_obj_1.M <-  RRHO2_initialize(RAM_HYP_AMY_MORvFOR.Overlap,RAM_AMY_HYP_MORvFOR.Overlap, labels = c("RAM_HYP_MORvFOR","RAM_AMY_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(MORvFOR_HYP_AMY_RRHO_obj_1.M, maximum = 150, minimum = NULL)

#find the max p value of the data set 
max(MORvFOR_HYP_AMY_RRHO_obj_1.M$hypermat, na.rm = TRUE)

#MOR vs FOR BNST-HYP-----
# BNST HYP comparisons
# #Make overlap lists for RRHO2 files

#extract list with overlapping genes for BNST HYP Comparison
common4 <- intersect(RAM_BNST_MORvFOR$Symbol, RAM_HYP_MORvFOR$Symbol)  
class(common4)

write.csv(common4,"overlap.csv")

#create df with only overlapping values for BNST HYP
RAM_BNST_HYP_MORvFOR.Overlap <-subset_data <- RAM_BNST_MORvFOR[RAM_BNST_MORvFOR$Symbol %in% common4, ]
RAM_HYP_BNST_MORvFOR.Overlap <-subset_data <- RAM_HYP_MORvFOR[RAM_HYP_MORvFOR$Symbol %in% common4, ]

#Create RRHO object. This is where you pick the comparisions you want to run
MORvFOR_BNST_HYP_RRHO_obj_1.M <-  RRHO2_initialize(RAM_HYP_BNST_MORvFOR.Overlap, RAM_BNST_HYP_MORvFOR.Overlap,labels = c( "RAM_HYP_MORvFOR","RAM_BNST_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(MORvFOR_BNST_HYP_RRHO_obj_1.M, maximum = 150, minimum = NULL)

#find the max p value of the data set 
max(MORvFOR_BNST_HYP_RRHO_obj_1.M$hypermat, na.rm = TRUE)

#MOR vs FOR BNST-PFC-----
# BNST PFC comparisons
# #Make overlap lists for RRHO2 files

#extract list with overlapping genes for BNST PFC Comparison
common5 <- intersect(RAM_BNST_MORvFOR$Symbol, RAM_PFC_MORvFOR$Symbol)  
class(common5)

write.csv(common5,"overlap.csv")

#create df with only overlapping values for BNST PFC
RAM_BNST_PFC_MORvFOR.Overlap <-subset_data <- RAM_BNST_MORvFOR[RAM_BNST_MORvFOR$Symbol %in% common5, ]
RAM_PFC_BNST_MORvFOR.Overlap <-subset_data <- RAM_PFC_MORvFOR[RAM_PFC_MORvFOR$Symbol %in% common5, ]

#Create RRHO object. This is where you pick the comparisions you want to run
MORvFOR_BNST_PFC_RRHO_obj_1.M <-  RRHO2_initialize(RAM_BNST_PFC_MORvFOR.Overlap, RAM_PFC_BNST_MORvFOR.Overlap, labels = c("RAM_BNST_MORvFOR", "RAM_PFC_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(MORvFOR_BNST_PFC_RRHO_obj_1.M, maximum = 80, minimum = NULL)

#find the max p value of the data set 
max(MORvFOR_BNST_PFC_RRHO_obj_1.M$hypermat, na.rm = TRUE)


#MOR vs FOR HYP-PFC-----
# HYP PFC comparisons
# #Make overlap lists for RRHO2 files

#extract list with overlapping genes for HYP PFC Comparison
common6 <- intersect(RAM_HYP_MORvFOR$Symbol, RAM_PFC_MORvFOR$Symbol)  
class(common6)

write.csv(common6,"overlap.csv")

#create df with only overlapping values for HYP PFC
RAM_HYP_PFC_MORvFOR.Overlap <-subset_data <- RAM_HYP_MORvFOR[RAM_HYP_MORvFOR$Symbol %in% common6, ]
RAM_PFC_HYP_MORvFOR.Overlap <-subset_data <- RAM_PFC_MORvFOR[RAM_PFC_MORvFOR$Symbol %in% common6, ]

#Create RRHO object. This is where you pick the comparisions you want to run
MORvFOR_HYP_PFC_RRHO_obj_1.M <-  RRHO2_initialize(RAM_HYP_PFC_MORvFOR.Overlap, RAM_PFC_HYP_MORvFOR.Overlap, labels = c("RAM_HYP_MORvFOR", "RAM_PFC_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(MORvFOR_HYP_PFC_RRHO_obj_1.M, maximum = 150, minimum = NULL)

#find the max p value of the data set 
max(MORvFOR_HYP_PFC_RRHO_obj_1.M$hypermat, na.rm = TRUE)


#RAT vs RAM HYP-HYP-----
# RAM versus RAT MOR_FOR to 
# #Make overlap lists for RRHO2 files

#extract list with overlapping genes for RAM RAT HYP Comparison
common7 <- intersect(RAT_HYP_LMvLF$Symbol, RAM_HYP_MORvFOR$Symbol)  
class(common7)

write.csv(common7,"overlap.csv")

#create df with only overlapping values for AMY HYP
RAT_RAM_HYP_LMvLF.Overlap <-subset_data <- RAT_HYP_LMvLF[RAT_HYP_LMvLF$Symbol %in% common7, ]
RAM_HYP_HYP_MORvFOR.Overlap <-subset_data <- RAM_HYP_MORvFOR[RAM_HYP_MORvFOR$Symbol %in% common7, ]

#Create RRHO object. This is where you pick the comparisions you want to run
RAT_RAM_MORvFOR_HYP_HYP_RRHO_obj_1 <-  RRHO2_initialize(RAT_RAM_HYP_LMvLF.Overlap, RAM_HYP_HYP_MORvFOR.Overlap, labels = c("Rat Hypothalamus LMvLF", "Ram Hypothalamus MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_RAM_MORvFOR_HYP_HYP_RRHO_obj_1, maximum = 30, minimum = NULL)

RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_HYP_RRHO_obj_1,type = "dd")
RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_HYP_RRHO_obj_1,type = "uu")

#RAT vs RAM HYP-AMY-----
# RAM versus RAT MOR_FOR to 
# #Make overlap lists for RRHO2 files

#extract list with overlapping genes for RAM RAT AMY HYP Comparison
common8 <- intersect(RAT_HYP_LMvLF$Symbol, RAM_AMY_MORvFOR$Symbol)  
class(common8)

write.csv(common8,"overlap.csv")

#create df with only overlapping values for AMY HYP
RAT_HYP_RAM_AMY_LMvLF.Overlap <-subset_data <- RAT_HYP_LMvLF[RAT_HYP_LMvLF$Symbol %in% common8, ]
RAM_AMY_RAT_HYP_MORvFOR.Overlap <-subset_data <- RAM_AMY_MORvFOR[RAM_AMY_MORvFOR$Symbol %in% common8, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_RAM_MORvFOR_HYP_AMY_RRHO_obj_2 <-  RRHO2_initialize(RAT_HYP_RAM_AMY_LMvLF.Overlap, RAM_AMY_RAT_HYP_MORvFOR.Overlap, labels = c("Rat Hypothalamus LMvLF", "Ram Amygdala MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_RAM_MORvFOR_HYP_AMY_RRHO_obj_2) #, maximum = 30, minimum = NULL)

RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_AMY_RRHO_obj_2,type = "dd")
RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_AMY_RRHO_obj_2,type = "uu")

#RAT vs RAM HYP-BNST-----
# RAM versus RAT MOR_FOR to 
# #Make overlap lists for RRHO2 files

#extract list with overlapping genes for RAM RAT HYP BNST Comparison
common9 <- intersect(RAT_HYP_LMvLF$Symbol, RAM_BNST_MORvFOR$Symbol)  
class(common9)

write.csv(common9,"overlap.csv")

#create df with only overlapping values for BNST HYP
RAT_HYP_RAM_BNST_LMvLF.Overlap <-subset_data <- RAT_HYP_LMvLF[RAT_HYP_LMvLF$Symbol %in% common9, ]
RAM_BNST_RAT_HYP_MORvFOR.Overlap <-subset_data <- RAM_BNST_MORvFOR[RAM_BNST_MORvFOR$Symbol %in% common9, ]

#Create RRHO object. This is where you pick the comparisions you want to run
RAT_RAM_MORvFOR_HYP_BNST_RRHO_obj_3 <-  RRHO2_initialize(RAT_HYP_RAM_BNST_LMvLF.Overlap, RAM_BNST_RAT_HYP_MORvFOR.Overlap, labels = c("Rat Hypothalamus LMvLF", "Ram Bnst MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_RAM_MORvFOR_HYP_BNST_RRHO_obj_3, maximum = 2, minimum = NULL)

RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_BNST_RRHO_obj_3,type = "dd")
RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_BNST_RRHO_obj_3,type = "uu")

#RAT vs RAM HYP-PFC-----
# RAM versus RAT MOR_FOR to 
# #Make overlap lists for RRHO2 files

#extract list with overlapping genes for RAM RAT HYP BNST Comparison
common10 <- intersect(RAT_HYP_LMvLF$Symbol, RAM_PFC_MORvFOR$Symbol)  
class(common10)

write.csv(common10,"overlap.csv")

#create df with only overlapping values for BNST HYP
RAT_HYP_RAM_PFC_LMvLF.Overlap <-subset_data <- RAT_HYP_LMvLF[RAT_HYP_LMvLF$Symbol %in% common10, ]

#Create RRHO object. This is where you pick the comparisions you want to run
RAT_RAM_MORvFOR_HYP_PFC_RRHO_obj_4 <-  RRHO2_initialize(RAT_HYP_RAM_PFC_LMvLF.Overlap, RAM_PFC_RAT_HYP_MORvFOR.Overlap, labels = c("Rat Hypothalamus LMvLF", "Ram Cortex MORvFOR"), log10.ind=TRUE)
MORvFOR_HYP_AMY_RRHO_obj_2.M <-  RRHO2_initialize(RAM_BNST_HYP_MORvFOR.Overlap, RAM_HYP_BNST_MORvFOR.Overlap, labels = c("RAM_AMT_MORvFOR", "RAM_HYP_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_RAM_MORvFOR_HYP_PFC_RRHO_obj_4, maximum = 30, minimum = NULL)

RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_BNST_RRHO_obj_3,type = "dd")
RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_BNST_RRHO_obj_3,type = "uu")

#Ram HYP MORvFOR to RAT HYP LM v VF-----
# Ram HYP MORvFOR to RAT HYP LM v VF  

#extract list with overlapping genes for Ram HYP MORvFOR to RAT HYP LM v VF 
common13 <- intersect(RAT_HYP_LMvVF$Symbol, RAM_HYP_MORvFOR$Symbol)  
class(common13)

write.csv(common13,"overlap.csv")

#create df with only overlapping values for HYP
RAM_HYP_RAT_HYP_LMvVF.Overlap <-subset_data <- RAT_HYP_LMvVF[RAT_HYP_LMvVF$Symbol %in% common13, ]
RAM_HYP_RAT_HYP_MORvFOR.Overlap <-subset_data <- RAM_HYP_MORvFOR[RAM_HYP_MORvFOR$Symbol %in% common13, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_RAM_MORvFOR_HYP_LMvVF_RRHO_obj_5 <-  RRHO2_initialize(RAM_HYP_RAT_HYP_LMvVF.Overlap, RAM_HYP_RAT_HYP_MORvFOR.Overlap, labels = c("Rat Hypothalamus LMvVF", "Ram Hypothalamus MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_RAM_MORvFOR_HYP_LMvVF_RRHO_obj_5, maximum = 20, minimum = NULL)

RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_LMvVF_RRHO_obj_5,type = "dd")
RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_LMvVF_RRHO_obj_5,type = "uu")

#Ram HYP MORvFOR to RAT HYP LF v VF  -----
# Ram HYP MORvFOR to RAT HYP LF v VF  

#extract list with overlapping genes for Ram HYP MORvFOR to RAT HYP LF v VF 
common14 <- intersect(RAT_HYP_LFvVF$Symbol, RAM_HYP_MORvFOR$Symbol)  
class(common14)

write.csv(common14,"overlap.csv")

#create df with only overlapping values for HYP
RAM_HYP_RAT_HYP_LFvVF.Overlap <-subset_data <- RAT_HYP_LFvVF[RAT_HYP_LFvVF$Symbol %in% common14, ]
RAM_HYP_RAT_HYP_MORvFOR2.Overlap <-subset_data <- RAM_HYP_MORvFOR[RAM_HYP_MORvFOR$Symbol %in% common14, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_RAM_MORvFOR_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_HYP_RAT_HYP_LFvVF.Overlap, RAM_HYP_RAT_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus LFvVF", "Ram Hypothalamus MORvFOR"), log10.ind=TRUE)
MORvFOR_HYP_AMY_RRHO_obj_2.M <-  RRHO2_initialize(RAM_BNST_HYP_MORvFOR.Overlap, RAM_HYP_BNST_MORvFOR.Overlap, labels = c("RAM_AMT_MORvFOR", "RAM_HYP_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_RAM_MORvFOR_HYP_LFvVF_RRHO_obj_6) #, maximum = 20, minimum = NULL)

RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_LFvVF_RRHO_obj_6,type = "dd")
RRHO2_vennDiagram(RAT_RAM_MORvFOR_HYP_LFvVF_RRHO_obj_6,type = "uu")

#Ram AMY MORvFOR to RAT HYP LM v VF-----
# Ram AMY MORvFOR to RAT HYP LM v VF  

#extract list with overlapping genes for Ram HYP MORvFOR to RAT HYP LM v VF 
common15 <- intersect(RAT_HYP_LMvVF$Symbol, RAM_AMY_MORvFOR$Symbol)  
class(common15)

write.csv(common15,"overlap.csv")

#create df with only overlapping values for HYP
RAM_AMY_RAT_HYP_LMvVF.Overlap <-subset_data <- RAT_HYP_LMvVF[RAT_HYP_LMvVF$Symbol %in% common15, ]
RAM_AMY_RAT_HYP_MORvFOR.Overlap <-subset_data <- RAM_AMY_MORvFOR[RAM_AMY_MORvFOR$Symbol %in% common15, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_RAM_AMY_MORvFOR_HYP_LMvVF_RRHO_obj_5 <-  RRHO2_initialize(RAM_AMY_RAT_HYP_LMvVF.Overlap, RAM_AMY_RAT_HYP_MORvFOR.Overlap, labels = c("Rat Hypothalamus LMvVF", "Ram Amygdala MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_RAM_AMY_MORvFOR_HYP_LMvVF_RRHO_obj_5, maximum = 20, minimum = NULL)

RRHO2_vennDiagram(RAT_RAM_AMY_MORvFOR_HYP_LMvVF_RRHO_obj_5,type = "dd")
RRHO2_vennDiagram(RAT_RAM_AMY_MORvFOR_HYP_LMvVF_RRHO_obj_5,type = "uu")

#Ram HYP MORvFOR to RAT HYP LF v VF-----
# Ram AMY MORvFOR to RAT HYP LF v VF  

#extract list with overlapping genes for Ram HYP MORvFOR to RAT HYP LM v VF 
common16 <- intersect(RAT_HYP_LFvVF$Symbol, RAM_AMY_MORvFOR$Symbol)  
class(common16)

write.csv(common16,"overlap.csv")

#create df with only overlapping values for HYP
RAM_AMY_RAT_HYP_LFvVF.Overlap <-subset_data <- RAT_HYP_LFvVF[RAT_HYP_LFvVF$Symbol %in% common16, ]
RAM_AMY_RAT_HYP_MORvFOR2.Overlap <-subset_data <- RAM_AMY_MORvFOR[RAM_AMY_MORvFOR$Symbol %in% common16, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_AMY_MORvFOR_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_AMY_RAT_HYP_LFvVF.Overlap, RAM_AMY_RAT_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus LFvVF", "Ram Amygdala MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_AMY_MORvFOR_HYP_LFvVF_RRHO_obj_6)#, maximum = 20, minimum = NULL)

RRHO2_vennDiagram(RAT_AMY_MORvFOR_HYP_LFvVF_RRHO_obj_6,type = "dd")
RRHO2_vennDiagram(RAT_AMY_MORvFOR_HYP_LFvVF_RRHO_obj_6,type = "uu")


#Ram BNST MORvFOR to RAT HYP LM v VF -----
# Ram BNST MORvFOR to RAT HYP LM v VF  

#extract list with overlapping genes for Ram BNST MORvFOR to RAT HYP LM v VF
common17 <- intersect(RAT_HYP_LMvVF$Symbol, RAM_BNST_MORvFOR$Symbol)  
class(common17)

write.csv(common17,"overlap.csv")

#create df with only overlapping values for HYP
RAM_BNST_RAT_HYP_LMvVF.Overlap <-subset_data <- RAT_HYP_LMvVF[RAT_HYP_LMvVF$Symbol %in% common17, ]
RAM_BNST_RAT_HYP_MORvFOR.Overlap <-subset_data <- RAM_BNST_MORvFOR[RAM_BNST_MORvFOR$Symbol %in% common17, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_RAM_BNST_MORvFOR_HYP_LMvVF_RRHO_obj_5 <-  RRHO2_initialize(RAM_BNST_RAT_HYP_LMvVF.Overlap, RAM_BNST_RAT_HYP_MORvFOR.Overlap, labels = c("Rat Hypothalamus LMvVF", "Ram BNST MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_RAM_BNST_MORvFOR_HYP_LMvVF_RRHO_obj_5) #, maximum = 20, minimum = NULL)

RRHO2_vennDiagram(RAT_RAM_BNST_MORvFOR_HYP_LMvVF_RRHO_obj_5,type = "dd")
RRHO2_vennDiagram(RAT_RAM_BNST_MORvFOR_HYP_LMvVF_RRHO_obj_5,type = "uu")

#Ram BNST MORvFOR to RAT HYP LF v VF-----
# Ram BNST MORvFOR to RAT HYP LF v VF  

#extract list with overlapping genes for Ram BNST MORvFOR to RAT HYP LF v VF
common18 <- intersect(RAT_HYP_LFvVF$Symbol, RAM_BNST_MORvFOR$Symbol)  
class(common18)

write.csv(common18,"overlap.csv")

#create df with only overlapping values for HYP
RAM_BNST_RAT_HYP_LFvVF.Overlap <-subset_data <- RAT_HYP_LFvVF[RAT_HYP_LFvVF$Symbol %in% common18, ]
RAM_BNST_RAT_HYP_MORvFOR2.Overlap <-subset_data <- RAM_BNST_MORvFOR[RAM_BNST_MORvFOR$Symbol %in% common18, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_BNST_MORvFOR_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_BNST_RAT_HYP_LFvVF.Overlap, RAM_BNST_RAT_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus LFvVF", "Ram BNST MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_BNST_MORvFOR_HYP_LFvVF_RRHO_obj_6) #, maximum = 20, minimum = NULL)

RRHO2_vennDiagram(RAT_BNST_MORvFOR_HYP_LFvVF_RRHO_obj_6,type = "dd")
RRHO2_vennDiagram(RAT_BNST_MORvFOR_HYP_LFvVF_RRHO_obj_6,type = "uu")

#Ram PFC MORvFOR to RAT HYP LM v VF  -----
# Ram PFC MORvFOR to RAT HYP LM v VF  

#extract list with overlapping genes for Ram PFC MORvFOR to RAT HYP LM v VF  
common19 <- intersect(RAT_HYP_LMvVF$Symbol, RAM_PFC_MORvFOR$Symbol)  
class(common19)

write.csv(common19,"overlap.csv")

#create df with only overlapping values for HYP
RAM_PFC_RAT_HYP_LMvVF.Overlap <-subset_data <- RAT_HYP_LMvVF[RAT_HYP_LMvVF$Symbol %in% common19, ]
RAM_PFC_RAT_HYP_MORvFOR.Overlap <-subset_data <- RAM_PFC_MORvFOR[RAM_PFC_MORvFOR$Symbol %in% common19, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_RAM_PFC_MORvFOR_HYP_LMvVF_RRHO_obj_5 <-  RRHO2_initialize(RAM_PFC_RAT_HYP_LMvVF.Overlap, RAM_PFC_RAT_HYP_MORvFOR.Overlap, labels = c("Rat Hypothalamus LMvVF", "Ram PFC MORvFOR"), log10.ind=TRUE)
MORvFOR_HYP_AMY_RRHO_obj_2.M <-  RRHO2_initialize(RAM_BNST_HYP_MORvFOR.Overlap, RAM_HYP_BNST_MORvFOR.Overlap, labels = c("RAM_AMY_MORvFOR", "RAM_HYP_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_RAM_PFC_MORvFOR_HYP_LMvVF_RRHO_obj_5)#, maximum = 20, minimum = NULL)

RRHO2_vennDiagram(RAT_RAM_PFC_MORvFOR_HYP_LMvVF_RRHO_obj_5,type = "dd")
RRHO2_vennDiagram(RAT_RAM_PFC_MORvFOR_HYP_LMvVF_RRHO_obj_5,type = "uu")

#Ram PFC MORvFOR to RAT HYP LF v VF  -----
# Ram PFC MORvFOR to RAT HYP LF v VF  

#extract list with overlapping genes for Ram PFC MORvFOR to RAT HYP LF v VF  
common20 <- intersect(RAT_HYP_LFvVF$Symbol, RAM_PFC_MORvFOR$Symbol)  
class(common20)

write.csv(common20,"overlap.csv")

#create df with only overlapping values for HYP
RAM_PFC_RAT_HYP_LFvVF.Overlap <-subset_data <- RAT_HYP_LFvVF[RAT_HYP_LFvVF$Symbol %in% common20, ]
RAM_PFC_RAT_HYP_MORvFOR2.Overlap <-subset_data <- RAM_PFC_MORvFOR[RAM_PFC_MORvFOR$Symbol %in% common20, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_PFC_MORvFOR_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_PFC_RAT_HYP_LFvVF.Overlap, RAM_PFC_RAT_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus LFvVF", "Ram PFC MORvFOR"), log10.ind=TRUE)
MORvFOR_HYP_BNST_RRHO_obj_2.M <-  RRHO2_initialize(RAM_BNST_HYP_MORvFOR.Overlap, RAM_HYP_BNST_MORvFOR.Overlap, labels = c("RAM_AMT_MORvFOR", "RAM_HYP_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_PFC_MORvFOR_HYP_LFvVF_RRHO_obj_6)#, maximum = 20, minimum = NULL)

#find the max p value of the data set 
max(RAT_PFC_MORvFOR_HYP_LFvVF_RRHO_obj_6$hypermat, na.rm = TRUE)


RRHO2_vennDiagram(RAT_PFC_MORvFOR_HYP_LFvVF_RRHO_obj_6,type = "dd")
RRHO2_vennDiagram(RAT_PFC_MORvFOR_HYP_LFvVF_RRHO_obj_6,type = "uu")

#Ram PFC MORvFOR to Mounting only rat hyp v veh-----
# Ram PFC MORvFOR to Mounting only rat hyp v veh

#extract list with overlapping genes for Ram PFC MORvFOR to Mounting only rat hyp v veh
common21 <- intersect(RAT_HYP_Mounting_FPMvVEH$Symbol, RAM_PFC_MORvFOR$Symbol)  
class(common21)

write.csv(common21,"overlap.csv")

#create df with only overlapping values for HYP
RAM_PFC_RAT_HYP_Mounting_FPMvVEH.Overlap <-subset_data <- RAT_HYP_Mounting_FPMvVEH[RAT_HYP_Mounting_FPMvVEH$Symbol %in% common21, ]
RAM_PFC_RAT_Mounting_HYP_MORvFOR2.Overlap <-subset_data <- RAM_PFC_MORvFOR[RAM_PFC_MORvFOR$Symbol %in% common21, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_PFC_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_PFC_RAT_HYP_Mounting_FPMvVEH.Overlap, RAM_PFC_RAT_Mounting_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus Mounting FPMvVEH", "Ram PFC MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_PFC_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6, maximum = 20, minimum = NULL)

#find the max p value of the data set 
max(RAT_PFC_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6$hypermat, na.rm = TRUE)


RRHO2_vennDiagram(RAT_PFC_MORvFOR_HYP_LFvVF_RRHO_obj_6,type = "dd")
RRHO2_vennDiagram(RAT_PFC_MORvFOR_HYP_LFvVF_RRHO_obj_6,type = "uu")


#Ram HYP MORvFOR to Mounting only rat hyp v veh-----
# Ram HYP MORvFOR to Mounting only rat hyp v veh

#extract list with overlapping genes for Ram HYP MORvFOR to RAT HYP LM v VF 
common22 <- intersect(RAT_HYP_Mounting_FPMvVEH$Symbol, RAM_HYP_MORvFOR$Symbol)  
class(common22)

write.csv(common22,"overlap.csv")

#create df with only overlapping values for HYP
RAM_HYP_RAT_HYP_Mounting_FPMvVEH.Overlap <-subset_data <- RAT_HYP_Mounting_FPMvVEH[RAT_HYP_Mounting_FPMvVEH$Symbol %in% common22, ]
RAM_HYP_RAT_Mounting_HYP_MORvFOR2.Overlap <-subset_data <- RAM_HYP_MORvFOR[RAM_HYP_MORvFOR$Symbol %in% common22, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_HYP_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_HYP_RAT_HYP_Mounting_FPMvVEH.Overlap, RAM_HYP_RAT_Mounting_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus Mounting FPMvVEH", "Ram HYP MORvFOR"), log10.ind=TRUE)
MORvFOR_HYP_BNST_RRHO_obj_2.M <-  RRHO2_initialize(RAM_BNST_HYP_MORvFOR.Overlap, RAM_HYP_BNST_MORvFOR.Overlap, labels = c("RAM_AMT_MORvFOR", "RAM_HYP_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_HYP_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6, maximum = 20, minimum = NULL)

#find the max p value of the data set 
max(RAT_HYP_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6$hypermat, na.rm = TRUE)


#Ram AMY MORvFOR to Mounting only rat hyp v veh-----
# Ram AMY MORvFOR to Mounting only rat hyp v veh

#extract list with overlapping genes for Ram AMY MORvFOR to Mounting only rat hyp v veh
common23 <- intersect(RAT_HYP_Mounting_FPMvVEH$Symbol, RAM_AMY_MORvFOR$Symbol)  
class(common23)

write.csv(common23,"overlap.csv")

#create df with only overlapping values for HYP
RAM_AMY_RAT_HYP_Mounting_FPMvVEH.Overlap <-subset_data <- RAT_HYP_Mounting_FPMvVEH[RAT_HYP_Mounting_FPMvVEH$Symbol %in% common23, ]
RAM_AMY_RAT_Mounting_HYP_MORvFOR2.Overlap <-subset_data <- RAM_AMY_MORvFOR[RAM_AMY_MORvFOR$Symbol %in% common23, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_AMY_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_AMY_RAT_HYP_Mounting_FPMvVEH.Overlap, RAM_AMY_RAT_Mounting_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus Mounting FPMvVEH", "Ram AMY MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_AMY_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6, maximum = 20, minimum = NULL)

#find the max p value of the data set 
max(RAT_AMY_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6$hypermat, na.rm = TRUE)

#Ram BNST MORvFOR to Mounting only rat hyp v veh-----
# Ram BNST MORvFOR to Mounting only rat hyp v veh

#extract list with overlapping genes for Ram BNST MORvFOR to Mounting only rat hyp v veh
common24 <- intersect(RAT_HYP_Mounting_FPMvVEH$Symbol, RAM_BNST_MORvFOR$Symbol)  
class(common24)

write.csv(common24,"overlap.csv")

#create df with only overlapping values for HYP
RAM_BNST_RAT_HYP_Mounting_FPMvVEH.Overlap <-subset_data <- RAT_HYP_Mounting_FPMvVEH[RAT_HYP_Mounting_FPMvVEH$Symbol %in% common24, ]
RAM_BNST_RAT_Mounting_HYP_MORvFOR2.Overlap <-subset_data <- RAM_BNST_MORvFOR[RAM_BNST_MORvFOR$Symbol %in% common24, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_BNST_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_BNST_RAT_HYP_Mounting_FPMvVEH.Overlap, RAM_BNST_RAT_Mounting_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus Mounting FPMvVEH", "Ram BNST MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_BNST_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6, maximum = 20, minimum = NULL)

#find the max p value of the data set 
max(RAT_BNST_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6$hypermat, na.rm = TRUE)


#### Proceptive rat comparisons start HERE!

#Ram PFC MORvFOR to Proceptive only rat hyp v veh-----
# Ram PFC MORvFOR to Proceptive only rat hyp v veh

#extract list with overlapping genes for Ram PFC MORvFOR to Preceptive only rat hyp v veh
common25 <- intersect(RAT_HYP_Proceptive_FPMvVEH$Symbol, RAM_PFC_MORvFOR$Symbol)  
class(common25)

write.csv(common25,"overlap.csv")

#create df with only overlapping values for HYP
RAM_PFC_RAT_HYP_Proceptive_FPMvVEH.Overlap <-subset_data <- RAT_HYP_Proceptive_FPMvVEH[RAT_HYP_Proceptive_FPMvVEH$Symbol %in% common25, ]
RAM_PFC_RAT_Proceptive_HYP_MORvFOR2.Overlap <-subset_data <- RAM_PFC_MORvFOR[RAM_PFC_MORvFOR$Symbol %in% common25, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_PFC_MORvFOR_Proceptive_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_PFC_RAT_HYP_Proceptive_FPMvVEH.Overlap, RAM_PFC_RAT_Proceptive_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus Proceptive FPMvVEH", "Ram PFC MORvFOR"), log10.ind=TRUE)
MORvFOR_HYP_BNST_RRHO_obj_2.M <-  RRHO2_initialize(RAM_BNST_HYP_MORvFOR.Overlap, RAM_HYP_BNST_MORvFOR.Overlap, labels = c("RAM_AMT_MORvFOR", "RAM_HYP_MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_PFC_MORvFOR_Proceptive_HYP_LFvVF_RRHO_obj_6, maximum = 20, minimum = NULL)

#find the max p value of the data set 
max(RAT_PFC_MORvFOR_Proceptive_HYP_LFvVF_RRHO_obj_6$hypermat, na.rm = TRUE)


#Ram HYP MORvFOR to Proceptive only rat hyp v veh-----
# Ram HYP MORvFOR to Proceptive only rat hyp v veh

#extract list with overlapping genes for Ram HYP MORvFOR to RAT HYP LM v VF 
common26 <- intersect(RAT_HYP_Proceptive_FPMvVEH$Symbol, RAM_HYP_MORvFOR$Symbol)  
class(common26)

write.csv(common26,"overlap.csv")

#create df with only overlapping values for HYP
RAM_HYP_RAT_HYP_Proceptive_FPMvVEH.Overlap <-subset_data <- RAT_HYP_Proceptive_FPMvVEH[RAT_HYP_Proceptive_FPMvVEH$Symbol %in% common26, ]
RAM_HYP_RAT_Proceptive_HYP_MORvFOR2.Overlap <-subset_data <- RAM_HYP_MORvFOR[RAM_HYP_MORvFOR$Symbol %in% common26, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_HYP_MORvFOR_Proceptive_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_HYP_RAT_HYP_Proceptive_FPMvVEH.Overlap, RAM_HYP_RAT_Proceptive_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus Proceptive FPMvVEH", "Ram HYP MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_HYP_MORvFOR_Proceptive_HYP_LFvVF_RRHO_obj_6, maximum = 20, minimum = NULL)

#find the max p value of the data set 
max(RAT_HYP_MORvFOR_Proceptive_HYP_LFvVF_RRHO_obj_6$hypermat, na.rm = TRUE)

#Ram AMY MORvFOR to Proceptive only rat hyp v veh-----
# Ram AMY MORvFOR to Proceptive only rat hyp v veh

#extract list with overlapping genes for Ram AMY MORvFOR to Proceptive only rat hyp v veh
common27 <- intersect(RAT_HYP_Proceptive_FPMvVEH$Symbol, RAM_AMY_MORvFOR$Symbol)  
class(common27)

write.csv(common27,"overlap.csv")

#create df with only overlapping values for HYP
RAM_AMY_RAT_HYP_Proceptive_FPMvVEH.Overlap <-subset_data <- RAT_HYP_Proceptive_FPMvVEH[RAT_HYP_Proceptive_FPMvVEH$Symbol %in% common27, ]
RAM_AMY_RAT_Proceptive_HYP_MORvFOR2.Overlap <-subset_data <- RAM_AMY_MORvFOR[RAM_AMY_MORvFOR$Symbol %in% common27, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_AMY_MORvFOR_Proceptive_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_AMY_RAT_HYP_Proceptive_FPMvVEH.Overlap, RAM_AMY_RAT_Proceptive_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus Proceptive FPMvVEH", "Ram AMY MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_AMY_MORvFOR_Proceptive_HYP_LFvVF_RRHO_obj_6, maximum = 20, minimum = NULL)

#find the max p value of the data set 
max(RAT_AMY_MORvFOR_Mounting_HYP_LFvVF_RRHO_obj_6$hypermat, na.rm = TRUE)

#Ram BNST MORvFOR to Proceptive only rat hyp v veh-----
# Ram BNST MORvFOR to Proceptive only rat hyp v veh

#extract list with overlapping genes for Ram BNST MORvFOR to Proceptive only rat hyp v veh
common28 <- intersect(RAT_HYP_Proceptive_FPMvVEH$Symbol, RAM_BNST_MORvFOR$Symbol)  
class(common28)

write.csv(common28,"overlap.csv")

#create df with only overlapping values for HYP
RAM_BNST_RAT_HYP_Proceptive_FPMvVEH.Overlap <-subset_data <- RAT_HYP_Proceptive_FPMvVEH[RAT_HYP_Proceptive_FPMvVEH$Symbol %in% common28, ]
RAM_BNST_RAT_Proceptive_HYP_MORvFOR2.Overlap <-subset_data <- RAM_BNST_MORvFOR[RAM_BNST_MORvFOR$Symbol %in% common28, ]

#Create RRHO object. This is where you pick the comparisons you want to run
RAT_BNST_MORvFOR_Proceptive_HYP_LFvVF_RRHO_obj_6 <-  RRHO2_initialize(RAM_BNST_RAT_HYP_Proceptive_FPMvVEH.Overlap , RAM_BNST_RAT_Proceptive_HYP_MORvFOR2.Overlap, labels = c("Rat Hypothalamus Proceptive FPMvVEH", "Ram BNST MORvFOR"), log10.ind=TRUE)

#View RRHO object with default axis
RRHO2_heatmap(RAT_BNST_MORvFOR_Proceptive_HYP_LFvVF_RRHO_obj_6, maximum = 20, minimum = NULL)

#find the max p value of the data set 
max(RAT_BNST_MORvFOR_Proceptive_HYP_LFvVF_RRHO_obj_6$hypermat, na.rm = TRUE)




