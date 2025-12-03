#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Biodiversity analysis
# Autor: Deryck ANtoine
# Master thesis : "XXX"
# Academic year :2021-2022
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

RStudio.Version()
rm(list=ls())

#1. Alpha diversity : (ANOVA + correlation test)
#_______________________________________________

# Packages installation & preparation 
#------------------------------------

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install()
BiocManager::install("phyloseq")

install.packages("lme4")
install.packages("multcompView")
install.packages("lme4")
install.packages("ggeffects")
install.packages("stargazer")
install.packages("ggfortify")
install.packages("lsmeans")
install.packages("msm")
install.packages("phylosmith")
#devtools::install_github('schuyler-smith/phylosmith')
#install.packages(c("RcppEigen", "RcppParallel", "Rtsne", "ggforce", "units"))

library(lme4)
library(multcompView)
library(readxl)
library(ggplot2)
library(reshape2)  # for melt() function
library(corrplot)
library(RColorBrewer)
library(dplyr)
library(tidyverse)
library(broom)
library(ggeffects)
library(stargazer)
library(ggfortify)
library(lsmeans)
library(emmeans)
library(car)
library(Hmisc)
library(vegan)
library(ggsci)
library(rstatix)
library(ggpubr)
library(sandwich)
library(msm)
library(nnspat)
library(phyloseq)
library(microbiome)
#library(phylosmith)
#library(phyloseq)
#packageVersion("phyloseq")

#######

#FUNGI SPECIES RICHNESS AND STATISTIC ANALYSIS
#---------------------------------------------
#####
setwd(dir = "C://Users//Abeille/OneDrive/TFE/TFE2022/Antoine Deryck/DataAnalysis")

dir()

#Import insect data

data <- read.csv2("CommunityMatrix_Insect.csv", row.names = 1)
tax <- read.csv2("Taxo_Insect.csv",row.names = 1)
samples_df <- read.csv2("MetaData_BarnSwallow.csv", row.names = 1)

library(magrittr)
#Pour changer en numérique toute les cellules de chacunes de colonnes de sites 
data[,1:ncol(data)] %<>% lapply(function(x) as.numeric(as.character(x)))
str(data)

#data <- as.matrix(data)
tax <- as.matrix(tax)
str(data)

#Modify the name of site in the data : Canada.x into Canada-x: 
#colnames(data) <- c("Canada-2","Canada-3","Canada-4","Canada-5","Canada-6","Canada-7", "Canada-8","Canada-9","Canada-10","Canada-11","Canada-12","Canada-13","Canada-14","Canada-15","Canada-16","Canada-17","Canada-18","Canada-19","Canada-20","Canada-21","Canada-22","Canada-23","Canada-24","Canada-25","Canada-26","Canada-27","Canada-28","Canada-29","Canada-30","Canada-31","Canada-33","Canada-34","Canada-35","Canada-36","Canada-37","Canada-38","Canada-39","Canada-40","Canada-41","Canada-42","Canada-43","Canada-44")

#Transform to phyloseq objects

species = otu_table(data, taxa_are_rows = TRUE)
TAX = tax_table(tax)
samples = sample_data(samples_df)

taxa_names(species)
taxa_names(TAX)
sample_names(species)

# Reorder the months for the graph.
#samples$month <- factor(samples$month, levels = c("May", "June", "July", "August", "September"))

#Creation of the carbom
carbom <- phyloseq(species, TAX, samples)

#Visualization of the data characteristics

sample_names(carbom)
rank_names(carbom)
sample_variables(carbom)

#########################
###Species composition####
#########################
############################FUNGI


theme_set(theme_bw())
pal = "Set1"
scale_colour_discrete <-  function(palname=pal, ...){
  scale_colour_brewer(palette=palname, ...)
}
scale_fill_discrete <-  function(palname=pal, ...){
  scale_fill_brewer(palette=palname, ...)
}

GP <- prune_species(speciesSums(carbom) > 0, carbom)

plot_richness(GP)

plot_richness(GP, measures=c("Chao1", "Shannon"))


###Species pruning
##By site
carbom2 <- aggregate_taxa(carbom, "Species")
carbom2<-merge_samples(carbom2, "area")


#filter <- phyloseq::genefilter_sample(carbom2)
carbom2_filtered = filter_taxa(carbom2, function(x) sum(x) > .005, TRUE)
#carbom2_filtered <- prune_taxa(filter, carbom2)
carbom2_filtered

#FSfr = filter_taxa(FSr, function(x) sum(x) > .005, TRUE)
#carbom2 = filter_taxa(carbom2, function(x) x > 1000, TRUE)
#carbom2_filtered = filter_taxa(carbom2_filtered, function(x) sum(x) > .005, TRUE)
trans <- transform_sample_counts(carbom2_filtered, function(x) x / sum(x))

mdf = psmelt(trans)
#plot_heatmap(trans, sample.label="site", low="#66CCFF", high="#000033", na.value="white")
#Plot heatmap
mdf$Sample <- factor(mdf$Sample, levels=c("Abiko", "Chiba", "Ichikawa","Isumi","Matsudo","Nishitokyo","T_23cities"))
#Plot heatmap
dk1<-ggplot(filter(mdf, Abundance >= 0.05), 
           aes(x = Sample, y = reorder(OTU, Abundance), fill = Abundance)) +
  geom_tile(color = "gray40") +
  scale_fill_gradient2(low = "white", high = "red", mid = "white", 
                       midpoint = 0, limit = c(0,0.75), space = "Lab",
                       name="Proportional occurence")+
  theme_bw(9) +
  ylab("Fungi species") +
  xlab("Months") +
  labs(fill = "Proportional\nabundance") +
  theme(axis.text.y = element_text(face = "italic", size = 9)) +
  theme(axis.text.x = element_text(size = 9, angle = 90, vjust = 0.5, hjust=1))
dk1
#ggsave(filename = "Month Heatmap Fungi Figure 3.tiff",dk1, width = 15, height = 10,
#       units = "cm",dpi = 500 )



########################
#Alpha diversity graphs##
########################
#Import data

####Diversity_Greg
#richness testing
results = estimate_richness(carbom, measures = 'Shannon')
d = sample_data(carbom)


#Non phylogenetic Diversity

hmp.div <- alpha(carbom, index = c("Observed", "Chao1","Shannon"))

# get the metadata out as seprate object
hmp.meta <- meta(carbom)

# Add the rownames as a new colum for easy integration later.
hmp.meta$sam_name <- rownames(hmp.meta)

# Add the rownames to diversity table
hmp.div$sam_name <- rownames(hmp.div)

# merge these two data frames into one
div.df <- merge(hmp.div,hmp.meta, by = "sam_name")

# check the tables
colnames(div.df)

library(ggpubr)
pd.plot3 <- ggboxplot(div.df,
                      x = "area",
                      y = "observed",
                      fill = "area",
                      palette = "jco",
                      ylab = "ASVs richness")
#pd.plot3 <- pd.plot3 + rotate_x_text()+ annotate(geom="text", x=1.5, y= 20, label="pvalue = 0.51",
#                                                 color="black")
#ggsave("Fig 3.svg", plot = pd.plot)
pd.plot3

pd.plot2 <- ggboxplot(div.df,
                      x = "area",
                      y = "diversity_shannon",
                      fill = "area",
                      palette = "jco",
                      ylab = "Shannon index")
pd.plot2 <- pd.plot2 + rotate_x_text()
pd.plot2


write.csv2(div.df,"Fungi_Diversity_Measurebysamples.csv")

#####

p<-plot_richness(carbom, measures=c("Observed", "Shannon"), x = "Surface.impervious.materials", color="area")+   
  geom_smooth(method = glm, formula = y ~ x, colour="black")+
  xlab("Rural-Urban Gradient")+
  labs(color = "Months")
p+theme_bw(base_size = 11)

#Other graphs I didn't run (to run alpha_diversity_graph, you need phylosmith packages)
#plot_richness(carbom, measures=c("Observed", "Simpson", "Shannon"), x = "month", color="urbanised_area")
#alpha_diversity_graph(carbom, index = 'shannon', treatment = 'urbanised_area', subset = NULL, colors = 'default')
#alpha_diversity_graph(carbom, index = 'shannon', treatment = 'month', subset = NULL, colors = 'white')


###End First ANalysis





#####
#STATISTIC ANALYSIS
#------------------
#####

#Import data :

data_fungi <- read.csv("Variables_PCA_fungi.csv", header=T, sep=",", dec =".")

str(data)

# Reorder the months for the graph.
data_fungi$month <- factor(data_fungi$month, levels = c("May", "June", "July", "August", "September"))

# GLM analysis
modglm_fungi <- glm(data_fungi$nbr_species_fungi ~ data_fungi$urbanised_area + data_fungi$month, family = gaussian)
modglm_fungi
summary(modglm_fungi)

plot(modglm_fungi)

#shapiro wilk test normally distributed
shapiro.test(modglm_fungi$residuals)

# Reorder the months for the graph.
data_fungi$month <- factor(data_fungi$month, levels = c("May", "June", "July", "August", "September"))

# Boxplot graph observed species according to the month
par(cex.lab=1.5) # is for y-axis
par(cex.axis=1) 
a <-boxplot(nbr_species_fungi ~ month , data=data_fungi, ylab="Number of fungi species (n)",xlab = "Month" , main="")

#####

#PLANT SPECIES RICHNESS AND STATISTIC ANALYSIS
#---------------------------------------------
#####

#Import data

data_plants <- read.csv2("plants_abs_pres.csv", row.names = 1)
tax_plants <- read.csv2("Tax_plants.csv", row.names = 1)
samples_df_plants <- read.csv2("samples_plants.csv", row.names = 1)

data_plants <- as.matrix(data_plants)
tax_plants <- as.matrix(tax_plants)

#Modify the name of site in the data : Canada.x into Canada-x: 
colnames(data_plants) <- c("Canada-2","Canada-3","Canada-4","Canada-5","Canada-6","Canada-7", "Canada-8","Canada-9","Canada-10","Canada-11","Canada-12","Canada-13","Canada-14","Canada-15","Canada-16","Canada-17","Canada-18","Canada-19","Canada-20","Canada-21","Canada-22","Canada-23","Canada-24","Canada-25","Canada-26","Canada-27","Canada-28","Canada-29","Canada-30","Canada-31","Canada-33","Canada-34","Canada-35","Canada-36","Canada-37","Canada-38","Canada-39","Canada-40","Canada-41","Canada-42","Canada-43","Canada-44")

#Transform to phyloseq objects

species_plants = otu_table(data_plants, taxa_are_rows = TRUE)
TAX_plants = tax_table(tax_plants)
samples_plants = sample_data(samples_df_plants)

taxa_names(species_plants)
taxa_names(TAX_plants)
sample_names(species)

# Reorder the months for the graph.
samples_plants$month <- factor(samples_plants$month, levels = c("May", "June", "July", "August", "September"))

#Creation of carbom_plants
carbom_plants <- phyloseq(species_plants, TAX_plants, samples_plants)





#########################
###Species composition####
#########################
###########################PLANTS
###Species pruning
##By month
carbom2 <- aggregate_taxa(carbom_plants, "Species")
carbom2<-merge_samples(carbom2, "month")


#filter <- phyloseq::genefilter_sample(carbom2)
carbom2_filtered = filter_taxa(carbom2, function(x) sum(x) > .005, TRUE)
#carbom2_filtered <- prune_taxa(filter, carbom2)
carbom2_filtered

#FSfr = filter_taxa(FSr, function(x) sum(x) > .005, TRUE)
#carbom2 = filter_taxa(carbom2, function(x) x > 1000, TRUE)
#carbom2_filtered = filter_taxa(carbom2_filtered, function(x) sum(x) > .005, TRUE)
trans <- transform_sample_counts(carbom2_filtered, function(x) x / sum(x))

mdf = psmelt(trans)
#plot_heatmap(trans, sample.label="site", low="#66CCFF", high="#000033", na.value="white")
#Plot heatmap
mdf$Sample <- factor(mdf$Sample, levels=c("March", "April", "May","June","July","August","September"))
#Plot heatmap
dk3<-ggplot(filter(mdf, Abundance >= 0.05), 
           aes(x = Sample, y = reorder(OTU, Abundance), fill = Abundance)) +
  geom_tile(color = "gray40") +
  scale_fill_gradient2(low = "white", high = "red", mid = "white", 
                       midpoint = 0, limit = c(0,0.5), space = "Lab",
                       name="Proportional occurence")+
  theme_bw(9) +
  ylab("Plant species") +
  xlab("Month") +
  labs(fill = "Proportional\nabundance") +
  theme(axis.text.y = element_text(face = "italic", size = 9)) +
  theme(axis.text.x = element_text(size = 9, angle = 90, vjust = 0.5, hjust=1))
dk3
ggsave(filename = "Month Heatmap Plant Figure 3.tiff",dk3, width = 15, height = 10,
       units = "cm",dpi = 500 )


###Species pruning
##By Month
carbom2 <- aggregate_taxa(carbom_plants, "Species")
carbom2<-merge_samples(carbom2, "Map_site")


#filter <- phyloseq::genefilter_sample(carbom2)
carbom2_filtered = filter_taxa(carbom2, function(x) sum(x) > .005, TRUE)
#carbom2_filtered <- prune_taxa(filter, carbom2)
carbom2_filtered

#FSfr = filter_taxa(FSr, function(x) sum(x) > .005, TRUE)
#carbom2 = filter_taxa(carbom2, function(x) x > 1000, TRUE)
#carbom2_filtered = filter_taxa(carbom2_filtered, function(x) sum(x) > .005, TRUE)
trans <- transform_sample_counts(carbom2_filtered, function(x) x / sum(x))

mdf = psmelt(trans)
#plot_heatmap(trans, sample.label="site", low="#66CCFF", high="#000033", na.value="white")

#Plot heatmap
dk4<-ggplot(filter(mdf, Abundance >= 0.1), 
           aes(x = Sample, y = reorder(OTU, Abundance), fill = Abundance)) +
  geom_tile(color = "gray40") +
  scale_fill_gradient2(low = "white", high = "red", mid = "white", 
                       midpoint = 0, limit = c(0,0.25), space = "Lab",
                       name="Proportional occurence")+
  theme_bw(9) +
  ylab("Plant species") +
  xlab("Sites") +
  labs(fill = "Proportional\nabundance") +
  theme(axis.text.y = element_text(face = "italic", size = 8)) +
  theme(axis.text.x = element_text(size = 9, angle = 90, vjust = 0.5, hjust=1))
dk4
ggsave(filename = "Site Heatmap Plant Figure 3.tiff",dk4, width = 15, height = 10,
       units = "cm",dpi = 500 )


#Import data
data_plants <- read.csv2("plants_abs_pres.csv", row.names = 1)
tax_plants <- read.csv2("Tax_plants.csv", row.names = 1)
samples_df_plants <- read.csv2("samples_plants.csv", row.names = 1)
data_plants <- as.matrix(data_plants)
tax_plants <- as.matrix(tax_plants)

#Modify the name of site in the data : Canada.x into Canada-x: 
colnames(data_plants) <- c("Canada-2","Canada-3","Canada-4","Canada-5","Canada-6","Canada-7", "Canada-8","Canada-9","Canada-10","Canada-11","Canada-12","Canada-13","Canada-14","Canada-15","Canada-16","Canada-17","Canada-18","Canada-19","Canada-20","Canada-21","Canada-22","Canada-23","Canada-24","Canada-25","Canada-26","Canada-27","Canada-28","Canada-29","Canada-30","Canada-31","Canada-33","Canada-34","Canada-35","Canada-36","Canada-37","Canada-38","Canada-39","Canada-40","Canada-41","Canada-42","Canada-43","Canada-44")

#Transform to phyloseq objects
species_plants = otu_table(data_plants, taxa_are_rows = TRUE)
TAX_plants = tax_table(tax_plants)
samples_plants = sample_data(samples_df_plants)

taxa_names(species_plants)
taxa_names(TAX_plants)
sample_names(species)

# Reorder the months for the graph.
samples_plants$month <- factor(samples_plants$month, levels = c("May", "June", "July", "August", "September"))

#Creation of carbom_plants
carbom_plants <- phyloseq(species_plants, TAX_plants, samples_plants)

####Diversity_Greg
###richness testing
results = estimate_richness(carbom_plants, measures = 'Shannon')
d = sample_data(carbom)


#Non phylogenetic Diversity

hmp.div <- alpha(carbom_plants, index = "all")

# get the metadata out as seprate object
hmp.meta <- meta(carbom_plants)

# Add the rownames as a new colum for easy integration later.
hmp.meta$sam_name <- rownames(hmp.meta)

# Add the rownames to diversity table
hmp.div$sam_name <- rownames(hmp.div)

# merge these two data frames into one
div.df <- merge(hmp.div,hmp.meta, by = "sam_name")

# check the tables
colnames(div.df)

library(ggpubr)
pd.plot3 <- ggboxplot(div.df,
                      x = "Map_site",
                      y = "observed",
                      fill = "Map_site",
                      palette = "jco",
                      ylab = "Species richness")
pd.plot3 <- pd.plot3 + rotate_x_text()+ annotate(geom="text", x=1.5, y= 20, label="pvalue = 0.51",
                                                 color="black")
#ggsave("Fig 3.svg", plot = pd.plot)
pd.plot3

pd.plot2 <- ggboxplot(div.df,
                      x = "Map_site",
                      y = "diversity_shannon",
                      fill = "Map_site",
                      palette = "jco",
                      ylab = "Shannon index")
pd.plot2 <- pd.plot2 + rotate_x_text()
pd.plot2


write.csv2(div.df,"Plants_Diversity_Measurebysamples.csv")




#Alpha diversity graphs
plot_richness(carbom_plants, measures=c("Observed", "Simpson", "Shannon"), x = "urbanised_area", color="month")+   
  geom_smooth(method = glm, formula = y ~ x, colour="black")+
  xlab("Rural-Urban Gradient")+
  labs(color = "Months")

#Other graphs I didn't run (to run alpha_diversity_graph, you need phylosmith packages)
#plot_richness(carbom_plants, measures=c("Observed", "Simpson", "Shannon"), x = "month",  color="urbanised_area")  
#alpha_diversity_graph(carbom_plants, index = 'shannon', treatment = 'urbanised_area', subset = NULL, colors = 'default')
#alpha_diversity_graph(carbom_plants, index = 'shannon', treatment = 'month', subset = NULL, colors = 'default')

#####
#STATISTIC ANALYSIS
#------------------
#####

#Import data

data_plants <- read.csv("Variables_PCA_plants.csv", header=T, sep=",", dec =".")

str(data)

# Reorder the months for the graph.
data_plants$month <- factor(data_plants$month, levels = c("May", "June", "July", "August", "September"))

# GLM analysis
modglm_plants <- glm(data_plants$nbr_species_plant ~ data_plants$urbanised_area + data_plants$month, family = gaussian)
modglm_plants
summary(modglm_plants)

plot(modglm_plants)

#shapiro wilk test normally distributed
shapiro.test(modglm_plants$residuals)

# Reorder the months for the graph.
data_plants$month <- factor(data_plants$month, levels = c("May", "June", "July", "August", "September"))

# Boxplot graph observed species according to the month
par(cex.lab=1.5) # is for y-axis
par(cex.axis=1) 
a <-boxplot(nbr_species_plant ~ month , data=data_plants, ylab="Number of plant species (n)",xlab = "Month" , main="")

#############
#VENN Diagram



pollen_plant <- read.csv("Species_PCoA_plants.csv")
str(pollen_plant)

library(venn)
library(UpSetR)
library(ggpolypath)


filter <-filter(pollen_plant[-c(2:7)],month==c("May"))
r<-colSums(filter[-c(1)])

filter <-filter(pollen_plant[-c(2:7)],month==c("June"))
s<-colSums(filter[-c(1)])


filter <-filter(pollen_plant[-c(2:7)],month==c("July"))
u<-colSums(filter[-c(1)])


filter <-filter(pollen_plant[-c(2:7)],month==c("August"))
uc<-colSums(filter[-c(1)])


filter <-filter(pollen_plant[-c(2:7)],month==c("September"))
se<-colSums(filter[-c(1)])


m<-as.matrix(data.frame(May=c(r),June=c(s),July=c(u),August=c(uc), September=c(se)))
colSums(m)
m<-ifelse(m>0, 1, 0)
venn(as.data.frame(m),opacity=0.5,plotsize=10,col=c(May='red',June='blue',July='green',August='purple', September='orange'),zcolor=c('#E31A1C','#1F78B4','#33A02C','#CAB2D6','#ffa500'), box=FALSE,ilcs = 1.3,sncs=1.4,par=FALSE)


##########

#2. Beta diversity : (NMDS + Permanova)
#______________________________________

# Packages installation & preparation 
#------------------------------------

install.packages("RVAideMemoire")
install.packages("rcompanion")
install.packages("devtools")
install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")

library(RVAideMemoire)
library(rcompanion)
library(devtools)         #to run pairwise adonis
library(pairwiseAdonis)   #to run pairwise adonis
library(vegan)
library(ggplot2)
#####

Dir <- paste0("C://Users/Abeille/OneDrive/ISHS2021_Pouilloux/Alicia Decolle/Decolle_Alicia_2021/R_analysis/data")
setwd(Dir)

#FUNGI SPECIES COMPOSITION - NMDS & PERMANOVA (+ post hoc) 
#---------------------------------------------------------

#import data

pollen_fungi <- read.csv("Species_PCoA_fungi.csv")
str(pollen_fungi)

#define the factors (urbanised_area is not define as a factor to conserve the variable as continuous)
pollen_fungi$season<-factor(pollen_fungi$season,levels=c("Spring","Summer","Fall"))
pollen_fungi$month <- factor(pollen_fungi$month, levels=c("May","June","July", "August", "September"))

#jaccard index for presence/absence matrix
pollen.matrix_fungi<-as.matrix(pollen_fungi[,-c(1:7)])
pollen_jac_fungi <- vegdist(pollen.matrix_fungi,method = "jaccard", binary = T)

### NMDS dimension, stress should be the smallest possible

pollen.mds_fungi <- metaMDS(pollen_jac_fungi, distance = "jaccard",k=4, autotransform = FALSE,maxit = 999,trymax = 250)
pollen.spp.fit_fungi <- envfit(pollen.mds_fungi, pollen_fungi [-c(1:7)], permutations = 999)
site.scrs_fungi <- as.data.frame(scores(pollen.mds_fungi, display = "sites"))
spp.scrs_fungi <- as.data.frame(scores(pollen.spp.fit_fungi, display = "vectors"))
spp.scrs_fungi <- cbind(spp.scrs_fungi, Species = rownames(spp.scrs_fungi))
spp.scrs_fungi <- cbind(spp.scrs_fungi, pval = pollen.spp.fit_fungi$vectors$pvals)
sig.spp.scrs_fungi <- subset(spp.scrs_fungi, pval<=0.05)

pollen.mean_fungi=aggregate(pollen.mds_fungi$points[ ,1:2],list(group=pollen_fungi$season),mean)
NMDS_fungi = data.frame(NMDS1 = pollen.mds_fungi$points[,1], NMDS2 = pollen.mds_fungi$points[,2],group=pollen_fungi$season)

###plot to determine the goodness of the fit
goodness(pollen.mds_fungi)
stressplot(pollen.mds_fungi)
pollen.mds_fungi$stress

# properties of the graphs (shapes for months and colors for Urban-Rural gradient)
shapes_fungi = c(21,22,23,24) 
shapes <- shapes_fungi[as.numeric(pollen_fungi$season)]
veganCovEllipse <-function (cov, center = c(0, 0), scale = 1, npoints = 100) 
{
  theta <- (0:npoints) * 2 * pi/npoints
  Circle <- cbind(cos(theta), sin(theta))
  t(center + scale * t(Circle %*% chol(cov)))
}

vector_fungi =pollen_fungi$urbanised_area
vector_fungi2=pollen_fungi$month2

col_vector_fungi <- factor(pollen_fungi$urbanised_area, levels=unique(pollen_fungi$urbanised_area)) #suite pas possible car trop d'éléments à mettre en couleur (max 8 éléments or ici on a 12)
col_vector_fungi
col_vector_fungi2 <- factor(pollen_fungi$season, levels=c("Spring","Summer","Fall"))
col_vector_fungi2


jColors <-
  with(pollen_fungi,
       data.frame(season = levels(season),
                  color = "black"))

(jDatColor <- merge(pollen_fungi, jColors))

#function for the ellipse
ord_fungi<-ordiellipse(pollen.mds_fungi,groups=col_vector_fungi2,conf = 0.8, label=TRUE)

df_ell <- data.frame()
for(g in levels(NMDS_fungi$group)){
  df_ell <- rbind(df_ell, cbind(as.data.frame(with(NMDS_fungi[NMDS_fungi$group==g,],
                                                   veganCovEllipse(ord_fungi[[g]]$cov,ord_fungi[[g]]$center,ord_fungi[[g]]$scale)))
                                ,group=g))
}

#NMDS ordination graph

ggplot(site.scrs_fungi, aes(x=NMDS1, y=NMDS2,colour=pollen_fungi$urbanised_area))+ #sets up the plot
  geom_point(aes(NMDS1, NMDS2,shape=pollen_fungi$month,fill=pollen_fungi$urbanised_area),size=3)+ #adds site points to plot, shape determined by Landuse, colour determined by Management
  coord_fixed()+
  theme(legend.title = element_text(size = 16), legend.text = element_text(size = 14),axis.text=element_text(size=12),axis.title=element_text(size=14))  +
  geom_path(data=df_ell, aes(x=NMDS1, y=NMDS2),col="black", linetype=1)+
  scale_color_continuous(name="Rural-Urban Gradient",type = "viridis", guide = guide_colorbar(nbin = 5))+
  scale_fill_continuous(name="Rural-Urban Gradient",type = "viridis", guide = guide_colorbar(nbin = 5))+
  #scale_color_gradient2(name="Rural-Urban Gradient",low="yellow", mid="red",high="brown", midpoint = mean(pollen_fungi$urbanised_area),guide = guide_colorbar(nbin = 2))+
  scale_shape_manual(name="Month",values=c(23, 22, 25,24,21))+
  annotate("text",x=c(0.38,0.07,0.10),y=c(0.28,-0.36,0.45),label=c("Spring","Summer","Fall"),size=5)+
  xlab(label="NMDS1")+
  ylab(lab="NMDS2") + theme_bw(base_size = 12)

#PERMANOVA to determine the level of significance between the different plant communities depending on the factors

adonis(pollen_fungi[-c(1:7)] ~ month+urbanised_area,
       method = "jaccard",
       data = pollen_fungi,
       permutations = 999, by = "terms")

# Post-Hoc test : Pairwise Adonis:

pad_fungi<- pairwise.adonis(x=pollen_fungi[-c(1:7)],factors=pollen_fungi$month, sim.function='vegdist', sim.method='jaccard',p.adjust.m='holm')
summary(pad_fungi)

library(stringr)
#attribute letter to significant difference
pad_fungi$pairs<-str_replace_all(pad_fungi$pairs, fixed(" vs "), "-")
cldList(p.adjusted ~ pairs,
        data = pad_fungi,
        threshold  = 0.05)

#Discriminating species between two groups using Bray-Curtis dissimilarities 
#r<-simper(pollen_fungi[-c(1:7)], pollen_fungi$month, permutations=100)
#summary(r)

#####

#PLANT SPECIES COMPOSITION - NMDS & PERMANOVA (+ post hoc) 
#---------------------------------------------------------

#import data

pollen_plant <- read.csv("Species_PCoA_plants.csv")
str(pollen_plant)

#define the factors (urbanised_area is not define as a factor to conserve the variable as continuous)
pollen_plant$season<-factor(pollen_plant$season,levels=c("Spring","Summer","Fall"))
pollen_plant$month <- factor(pollen_plant$month, levels=c("May","June","July", "August", "September"))

#jaccard index for presence/absence matrix
pollen.matrix_plant<-as.matrix(pollen_plant[,-c(1:7)])
pollen_jac_plant <- vegdist(pollen.matrix_plant,method = "jaccard", binary = T)

### NMDS dimension, stress should be the smallest possible
pollen.mds_plant <- metaMDS(pollen_jac_plant, distance = "jaccard", k= 4, autotransform = FALSE,maxit = 999,trymax = 250, weakties = FALSE)
#pollen.mds_plant <- metaMDS(pollen_jac_plant, distance = "jaccard", k = 4,weakties = FALSE)
pollen.spp.fit_plant <- envfit(pollen.mds_plant, pollen_plant [-c(1:7)], permutations = 999)
site.scrs_plant <- as.data.frame(scores(pollen.mds_plant, display = "sites"))
spp.scrs_plant <- as.data.frame(scores(pollen.spp.fit_plant, display = "vectors"))
spp.scrs_plant <- cbind(spp.scrs_plant, species = rownames(spp.scrs_plant))
spp.scrs_plant <- cbind(spp.scrs_plant, pval = pollen.spp.fit_plant$vectors$pvals)
sig.spp.scrs_plant <- subset(spp.scrs_plant, pval<=0.05)

pollen.mean_plant=aggregate(pollen.mds_plant$points[ ,1:2],list(group=pollen_plant$season),mean)
NMDS_plant = data.frame(NMDS1 = pollen.mds_plant$points[,1], NMDS2 = pollen.mds_plant$points[,2],group=pollen_plant$season)

###plot to determine the goodness of the fit
goodness(pollen.mds_plant)
stressplot(pollen.mds_plant)
pollen.mds_plant$stress
  # properties of the graphs (shapes for months and colors for Urban-Rural gradient)
shapes_plant = c(21,22,23,24) 
shapes <- shapes_plant[as.numeric(pollen_plant$season)]
veganCovEllipse <-function (cov, center = c(0, 0), scale = 1, npoints = 100) 
{
  theta <- (0:npoints) * 2 * pi/npoints
  Circle <- cbind(cos(theta), sin(theta))
  t(center + scale * t(Circle %*% chol(cov)))
}

vector_plant =pollen_plant$urbanised_area
vector_plant2=pollen_plant$month2

col_vector_plant <- factor(pollen_plant$urbanised_area, levels=unique(pollen_plant$urbanised_area)) #suite pas possible car trop d'éléments à mettre en couleur (max 8 éléments or ici on a 12)
col_vector_plant
col_vector_plant2 <- factor(pollen_plant$season, levels=c("Spring","Summer","Fall"))
col_vector_plant2


jColors <-
  with(pollen_plant,
       data.frame(season = levels(season),
                  color = "black"))

(jDatColor <- merge(pollen_plant, jColors))

#function for the ellipse
ord_plant<-ordiellipse(pollen.mds_plant,groups=col_vector_plant2,conf = 0.8, label=TRUE)
df_ell <- data.frame()
for(g in levels(NMDS_plant$group)){
  df_ell <- rbind(df_ell, cbind(as.data.frame(with(NMDS_plant[NMDS_plant$group==g,],
                                                   veganCovEllipse(ord_plant[[g]]$cov,ord_plant[[g]]$center,ord_plant[[g]]$scale)))
                                ,group=g))
}

#NMDS ordination graph

ggplot(site.scrs_plant, aes(x=NMDS1, y=NMDS2,colour=pollen_plant$urbanised_area))+ #sets up the plot
  geom_point(aes(NMDS1, NMDS2,shape=pollen_plant$month,fill=pollen_plant$urbanised_area),size=3)+ #adds site points to plot, shape determined by Landuse, colour determined by Management
  coord_fixed()+
  theme(legend.title = element_text(size = 16), legend.text = element_text(size = 14),axis.text=element_text(size=12),axis.title=element_text(size=14))  +
  geom_path(data=df_ell, aes(x=NMDS1, y=NMDS2),col="black", linetype=1)+
  scale_color_continuous(name="Rural-Urban Gradient",type = "viridis", guide = guide_colorbar(nbin = 5))+
  scale_fill_continuous(name="Rural-Urban Gradient",type = "viridis", guide = guide_colorbar(nbin = 5))+
  #scale_color_gradient2(name="Rural-Urban Gradient",low="yellow", mid="red",high="brown", midpoint = mean(pollen_fungi$urbanised_area),guide = guide_colorbar(nbin = 2))+
  scale_shape_manual(name="Month",values=c(23, 22, 25,24,21))+
  annotate("text",x=c(0.50,-0.25,0.39),y=c(-0.10,0.34,0.45),label=c("Spring","Summer","Fall"),size=5)+
  xlab(label="NMDS1")+
  ylab(lab="NMDS2") + theme_bw(base_size = 11)

#PERMANOVA to determine the level of significance between the different plant communities depending on the factors

adonis(pollen_plant[-c(1:7)] ~ month+urbanised_area,
       method = "jaccard",
       data = pollen_plant,
       permutations = 999, by = "terms")

# Post-Hoc test : Pairwise Adonis
pad_plant<- pairwise.adonis(x=pollen_plant[-c(1:7)],factors=pollen_plant$month, sim.function='vegdist', sim.method='jaccard',p.adjust.m='holm')
summary(pad_plant)

#attribute letter to significant difference
pad_plant$pairs<-str_replace_all(pad_plant$pairs, fixed(" vs "), "-")
cldList(p.adjusted ~ pairs,
        data = pad_plant,
        threshold  = 0.05)

#Discriminating species between two groups using Bray-Curtis dissimilarities
#r<-simper(pollen_plant[-c(1:7)], pollen_plant$month, permutations=100)
#summary(r)

#####