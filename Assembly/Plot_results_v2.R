library(plyr)
library(ggplot2)
library(gridExtra)
nice_theme<-theme(axis.text=element_text(color="black",size=10),axis.ticks=element_line(color="black"))

Summary_results_v2_basic <- read.csv("Summary_results_v2_basic.csv",header=T)
Summary_results_v2_basic[is.na(Summary_results_v2_basic)] <- 0
Summary_results_v2_by_genome <- read.csv("Summary_results_v2_by_genome.csv",header=T)
Summary_results_v2_by_genome$Reads<-factor(Summary_results_v2_by_genome$Reads,levels=c("QC","DG","F2","F5","F20","partition","partition_inflated"),ordered=TRUE)
Summary_results_v2_basic$Reads<-factor(Summary_results_v2_basic$Reads,levels=c("QC","DG","F2","F5","F20","partition","partition_inflated"),ordered=TRUE)
# Transform the data to binary : >75% recovery = 1, < 75% recovery =0
Summary_results_v2_by_genome$Binary_recovery<-ifelse(Summary_results_v2_by_genome$Recovery>75,1,0)
# That's for the recovery, now looking at the largest contig coverage -> i.e. longest stretch of genome colinearly covered by a single contig 
# First look at the different assemblers, with "base"
Summary_results_v2_by_genome$Binary_largest<-ifelse(Summary_results_v2_by_genome$Largest_contig_coverage>75,1,0)

# First look at the different assemblers on the "base" reads -> All efficient at 8x or more, Spades / Idba / Megahit efficient at lower coverage (especially 5-8, and some viruses at 1-5x)
# Scale 1 to 10k, below 1 is noise, we don't care (not informative)
Fig_1_1_1<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Reads=="QC" & Summary_results_v2_by_genome$Input_Coverage>=1,]) + geom_boxplot(aes(x=cut(Input_Coverage,c(1,2,5,10,20,30,999999999),right=FALSE),y=Recovery,fill=Asber)) + nice_theme + ylab("Genome recovery (%)") + xlab("Input genome coverage")+ ggtitle("Genome recovery by assembler (qc reads)") # with boxplots
Fig_1_2_1<- ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Reads=="QC",]) + geom_smooth(aes(x=Input_Coverage,y=Binary_recovery,col=Asber),method="glm", method.args = list(family = "binomial")) + nice_theme + scale_x_log10(lim=c(0.01,1000),breaks=c(1,10,100,1000)) + geom_vline(xintercept=1) + geom_vline(xintercept=10) + ylab("Ratio of genomes recovered at 75% or more") + xlab("Input genome coverage") + ggtitle("Genome recovery by assembler (qc reads)") # Smoothed curve
# ,formula = y ~ splines::ns(x, df=1)
Fig_1_3_1<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Reads=="QC" & Summary_results_v2_by_genome$Input_Coverage>=1,]) + geom_point(aes(x=Input_Coverage,y=Recovery,col=Asber),pch=16,alpha=0.7) + nice_theme + scale_x_log10(lim=c(1,10000)) + geom_vline(xintercept=1) + geom_vline(xintercept=8) + ggtitle("Genome recovery by assembler (qc reads)") # All values

### Then look at recovery of genome in a single contig (by looking at largest contig for each genome)
Fig_1_1_2<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Reads=="QC" & Summary_results_v2_by_genome$Input_Coverage>=1,]) + geom_boxplot(aes(x=cut(Input_Coverage,c(1,2,5,10,20,30,999999999),right=FALSE),y=Largest_contig_coverage,fill=Asber)) + nice_theme + ylab("Genome recovery in a single contig (%)") + xlab("Input genome coverage") + ggtitle("Genome recovery in a single contig by assembler (qc reads)") # boxplot
Fig_1_2_2<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Reads=="QC",]) + geom_smooth(aes(x=Input_Coverage,y=Binary_largest,col=Asber),method="gam", method.args = list(family = "binomial"),formula = y ~ splines::ns(x, df=1)) + nice_theme + scale_x_log10(lim=c(1,10000),breaks=c(1,10,100,1000,10000)) + geom_vline(xintercept=1)  + geom_vline(xintercept=10) + ylab("Ratio of genomes recovered at 75% or more in a single contig") + xlab("Input genome coverage") + ggtitle("Genome recovery in a single contig by assembler (qc reads)") # smoothed curve
Fig_1_3_2<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Reads=="QC" & Summary_results_v2_by_genome$Input_Coverage>=1,]) + geom_point(aes(x=Input_Coverage,y=Largest_contig_coverage,col=Asber),pch=16,alpha=0.7) + nice_theme + scale_x_log10(lim=c(1,10000)) + geom_vline(xintercept=1)  + geom_vline(xintercept=8) + ggtitle("Genome recovery in a single contig by assembler (qc reads)") # All values

# Then look at the different "treatments" on the reads
# Then the different treatments, with Spades
# First, do they change the recovery of genomes
# As before, 3 versions: boxplot, smoothed curve, all values in a dot plot
Fig_1_1_3<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Spades" & Summary_results_v2_by_genome$Input_Coverage>=1,]) + geom_boxplot(aes(x=cut(Input_Coverage,c(1,2,5,10,20,30,999999999),right=FALSE),y=Recovery,fill=Reads)) + nice_theme + ylab("Genome recovery (%)") + xlab("Input genome coverage") + ggtitle("Genome recovery by read processing method (SPAdes)")
Fig_1_2_3<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Spades",]) + geom_smooth(aes(x=Input_Coverage,y=Binary_recovery,col=Reads),method="gam", method.args = list(family = "binomial"),formula = y ~ splines::ns(x, df=1)) + nice_theme + scale_x_log10(lim=c(1,1000),breaks=c(1,10,100,1000)) + geom_vline(xintercept=1) + geom_vline(xintercept=10) + ylab("Ratio of genomes recovered at 75% or more") + xlab("Input genome coverage") + ggtitle("Genome recovery by read processing method (SPAdes)")
Fig_1_3_3<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Spades" & Summary_results_v2_by_genome$Input_Coverage>=1,]) + geom_point(aes(x=Input_Coverage,y=Recovery,col=Reads),pch=16,alpha=0.7) + nice_theme + scale_x_log10(lim=c(1,10000)) + geom_vline(xintercept=1) + geom_vline(xintercept=8) + ggtitle("Genome recovery by method (SPAdes)")

# Then, do they change the quality of genome recovery in single large contigs
Fig_1_1_4<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Spades" & Summary_results_v2_by_genome$Input_Coverage>=1,]) + geom_boxplot(aes(x=cut(Input_Coverage,c(1,2,5,10,20,30,999999999),right=FALSE),y=Largest_contig_coverage,fill=Reads)) + nice_theme + ylab("Genome recovery (%)") + xlab("Input genome coverage") + ggtitle("Genome recovery in a single contig by read processing method (SPAdes)")
Fig_1_2_4<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Spades",]) + geom_smooth(aes(x=Input_Coverage,y=Binary_largest,col=Reads),method="gam", method.args = list(family = "binomial"),formula = y ~ splines::ns(x, df=1)) + nice_theme + scale_x_log10(lim=c(1,1000),breaks=c(1,10,100,1000)) + geom_vline(xintercept=1) + geom_vline(xintercept=10) + ylab("Ratio of genomes recovered at 75% or more") + xlab("Input genome coverage") + ggtitle("Genome recovery in a single contig by read processing method (SPAdes)")
Fig_1_3_4<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Spades" & Summary_results_v2_by_genome$Input_Coverage>=1,]) + geom_point(aes(x=Input_Coverage,y=Largest_contig_coverage,col=Reads),pch=16,alpha=0.7) + nice_theme + scale_x_log10(lim=c(1,10000)) + geom_vline(xintercept=1)  + geom_vline(xintercept=8) + ggtitle("Genome recovery in a single contig by method (SPAdes)") # Scale 1 to 10k, below 1 is noise, we don't care (it's not informative -> false positive are chimeras)


## This gives us three versions of Fig.1 : Comparison of Assembler and Read curation methods in genome recovery efficiency
pdf("Assembler_method_boxplot.pdf", width=12, height=9)
grid.arrange(Fig_1_1_1, Fig_1_1_2, Fig_1_1_3,Fig_1_1_4,nrow=2,ncol=2)
dev.off()
pdf("Assembler_method_curve.pdf", width=12, height=9)
grid.arrange(Fig_1_2_1, Fig_1_2_2, Fig_1_2_3,Fig_1_2_4,nrow=2,ncol=2)
dev.off()
pdf("Assembler_method_plot.pdf", width=12, height=9)
grid.arrange(Fig_1_3_1, Fig_1_3_2, Fig_1_3_3,Fig_1_3_4,nrow=2,ncol=2)
dev.off()
### Prep the Supp files with other assemblers than SPAdes to showt that we have the same trend with different read treatment
Fig_S4_1<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Megahit",]) + geom_boxplot(aes(x=cut(Input_Coverage,c(0,1,10,50,999999999),right=FALSE),y=Recovery,fill=Reads)) + nice_theme + ylab("Genome recovery (%)") + xlab("Input genome coverage") + ggtitle("Genome recovery by read processing method (Megahit)")
Fig_S4_2<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Idba",]) + geom_boxplot(aes(x=cut(Input_Coverage,c(0,1,10,50,999999999),right=FALSE),y=Recovery,fill=Reads)) + nice_theme + ylab("Genome recovery (%)") + xlab("Input genome coverage") + ggtitle("Genome recovery by read processing method (Idba_ud)")
Fig_S4_3<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Metavelvet",]) + geom_boxplot(aes(x=cut(Input_Coverage,c(0,1,10,50,999999999),right=FALSE),y=Recovery,fill=Reads)) + nice_theme + ylab("Genome recovery (%)") + xlab("Input genome coverage") + ggtitle("Genome recovery by read processing method (Metavelvet)")
Fig_S4_4<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Omega",]) + geom_boxplot(aes(x=cut(Input_Coverage,c(0,1,10,50,999999999),right=FALSE),y=Recovery,fill=Reads)) + nice_theme + ylab("Genome recovery (%)") + xlab("Input genome coverage") + ggtitle("Genome recovery by read processing method (Oemga)")
Fig_S4_5<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Megahit",]) + geom_boxplot(aes(x=cut(Input_Coverage,c(0,1,10,50,999999999),right=FALSE),y=Largest_contig_coverage,fill=Reads)) + nice_theme + ylab("Genome recovery (%)") + xlab("Input genome coverage")+ ggtitle("Genome recovery in a single contig by read processing method (Megahit)")
Fig_S4_6<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Idba",]) + geom_boxplot(aes(x=cut(Input_Coverage,c(0,1,10,50,999999999),right=FALSE),y=Largest_contig_coverage,fill=Reads)) + nice_theme + ylab("Genome recovery (%)") + xlab("Input genome coverage")+ ggtitle("Genome recovery in a single contig by read processing method (Idba_ud)")
Fig_S4_7<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Metavelvet",]) + geom_boxplot(aes(x=cut(Input_Coverage,c(0,1,10,50,999999999),right=FALSE),y=Largest_contig_coverage,fill=Reads)) + nice_theme + ylab("Genome recovery (%)") + xlab("Input genome coverage")+ ggtitle("Genome recovery in a single contig by read processing method (Metavelvet)")
Fig_S4_8<-ggplot(Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asber=="Omega",]) + geom_boxplot(aes(x=cut(Input_Coverage,c(0,1,10,50,999999999),right=FALSE),y=Largest_contig_coverage,fill=Reads)) + nice_theme + ylab("Genome recovery (%)") + xlab("Input genome coverage")+ ggtitle("Genome recovery in a single contig by read processing method (Omega)")

pdf("Fig_S4_Reads_treatment_with_other_assemblers.pdf", width=12, height=16)
grid.arrange(Fig_S4_1,Fig_S4_5,Fig_S4_2,Fig_S4_6,Fig_S4_3,Fig_S4_7,Fig_S4_4,Fig_S4_8,nrow=4,ncol=2)
dev.off()

# We can do ks tests as well
# First, recovery for base across assemblers, compared to ref (Spades)
vec_asber<-unique(Summary_results_v2_by_genome$Asber)
ref<-"Spades"
vec_ref<-Summary_results_v2_by_genome$Recovery[Summary_results_v2_by_genome$Asber==ref & Summary_results_v2_by_genome$Reads=="QC"]
for (asb in vec_asber){
  vec_temp<-Summary_results_v2_by_genome$Recovery[Summary_results_v2_by_genome$Asber==asb & Summary_results_v2_by_genome$Reads=="QC"]
  result<-ks.test(vec_ref,vec_temp,alternative="less")
  print(paste(ref," vs ",asb," : KS test says p-value:",result$p.value," (chances that ",asb," is better than ",ref,")",sep=""))
  result<-ks.test(vec_ref,vec_temp,alternative="greater")
  print(paste(asb," vs ",ref," : KS test says p-value:",result$p.value," (chances that ",ref," is better than ",asb,")",sep=""))
}

# Then largest contig recovery across assemblers, compared to ref (Spades)
vec_ref<-Summary_results_v2_by_genome$Largest_contig_coverage[Summary_results_v2_by_genome$Asber==ref & Summary_results_v2_by_genome$Reads=="QC"]
for (asb in vec_asber){
  vec_temp<-Summary_results_v2_by_genome$Largest_contig_coverage[Summary_results_v2_by_genome$Asber==asb & Summary_results_v2_by_genome$Reads=="QC"]
  result<-ks.test(vec_ref,vec_temp,alternative="less")
  print(paste(ref," vs ",asb," : KS test says p-value:",result$p.value," (chances that ",asb," is better than ",ref,")",sep=""))
  result<-ks.test(vec_ref,vec_temp,alternative="greater")
  print(paste(asb," vs ",ref," : KS test says p-value:",result$p.value," (chances that ",ref," is better than ",asb,")",sep=""))
}

# Then compare reads
vec_reads<-unique(Summary_results_v2_by_genome$Reads)
ref<-"base"
vec_ref<-Summary_results_v2_by_genome$Recovery[Summary_results_v2_by_genome$Asber=="Spades" & Summary_results_v2_by_genome$Reads==ref]
for (read in vec_reads){
  vec_temp<-Summary_results_v2_by_genome$Recovery[Summary_results_v2_by_genome$Asber=="Spades" & Summary_results_v2_by_genome$Reads==read]
  result<-ks.test(vec_ref,vec_temp,alternative="less")
  print(paste(ref," vs ",read," : KS test says p-value:",result$p.value," (chances that ",read," is better than ",ref,")",sep=""))
  result<-ks.test(vec_ref,vec_temp,alternative="greater")
  print(paste(read," vs ",ref," : KS test says p-value:",result$p.value," (chances that ",ref," is better than ",read,")",sep=""))
}
vec_ref<-Summary_results_v2_by_genome$Largest_contig_coverage[Summary_results_v2_by_genome$Asber=="Spades" & Summary_results_v2_by_genome$Reads==ref]
for (read in vec_reads){
  vec_temp<-Summary_results_v2_by_genome$Largest_contig_coverage[Summary_results_v2_by_genome$Asber=="Spades" & Summary_results_v2_by_genome$Reads==read]
  result<-ks.test(vec_ref,vec_temp,alternative="less")
  print(paste(ref," vs ",read," : KS test says p-value:",result$p.value," (chances that ",read," is better than ",ref,")",sep=""))
  result<-ks.test(vec_ref,vec_temp,alternative="greater")
  print(paste(read," vs ",ref," : KS test says p-value:",result$p.value," (chances that ",ref," is better than ",read,")",sep=""))
}


#####################################
####### FIG 2
## Now look at errors
# First chimeras
fig_2_plot_1<-ggplot(Summary_results_v2_basic[Summary_results_v2_basic$Asber!="Omega" & Summary_results_v2_basic$Asber!="Metavelvet",]) + geom_boxplot(aes(x=Asber,y=Chimeras/Nb,fill=Reads)) + nice_theme + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1)) + scale_y_continuous(label=scales::percent, limits=c(0,0.06)) + ylab("Chimeric contigs (%)") + xlab("Assembler") + ggtitle("Chimeric contig ratio by assembler and read processing method") # Get the ratio, i.e. % compared to total> 10k
fig_2_plot_2<-ggplot(Summary_results_v2_basic[Summary_results_v2_basic$Asber!="Omega" & Summary_results_v2_basic$Asber!="Metavelvet",]) + geom_boxplot(aes(x=Asber,y=Chimeras_10k/Total_10k,fill=Reads))  + nice_theme + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1))+ scale_y_continuous(label=scales::percent, limits=c(0,0.06)) + ylab("Chimeras among contigs ≥10kb (%)") + xlab("Assembler") + ggtitle(">10kb chimeric contig ratio by assembler and read processing method") # Get the ratio, i.e. % compared to total> 10k

# Look at the fact that complete circular genomes should yield circular contigs, and circular contigs should be complete genomes
# First by assembler
Summary_results_v2_by_genome_circular<-Summary_results_v2_by_genome[Summary_results_v2_by_genome$Circular>=1,]
Fp_circular<-as.data.frame(ddply(Summary_results_v2_by_genome_circular, ~ Asber + Reads + Sample, nrow, .drop=FALSE))
colnames(Fp_circular)<-c("Asber","Reads","Sample","Total")
Summary_results_v2_by_genome_circular_fp<-Summary_results_v2_by_genome[Summary_results_v2_by_genome$Circular>=1 & Summary_results_v2_by_genome$Largest_contig_coverage<95,]
Fp_circular$fp<-ddply(Summary_results_v2_by_genome_circular_fp, ~ Asber + Reads + Sample, nrow,.drop=FALSE)[,4]
fig_2_plot_3<-ggplot(Fp_circular[Fp_circular$Asber!="Omega" & Fp_circular$Asber!="Metavelvet",]) + geom_boxplot(aes(x=Asber,y=fp/Total,fill=Reads)) + nice_theme + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1)) + scale_y_continuous(label=scales::percent) + ylab("False positive circular contigs (covering <95% of viral genome)") + xlab("Assembler") + ggtitle("False positive circular contigs by assembler and read processing method") # Get the ratio, i.e. % compared to total> 10k

## Finally, test microdiversity
Microdiv<-read.csv("Out_compare_w_wo_microdiv.csv")
Microdiv$Reads<-factor(Microdiv$Reads,levels=c("QC","DG","F2","F5","F20","partition","partition_inflated"),ordered=TRUE)
# Influence of pop shape - strongly dominant strain help the assembler
# ggplot(data=Microdiv) + geom_point(aes(x=Dominant,y=Ratio_recovery_largest,fill=Asb),pch=21)
plot_1<-ggplot(data=Microdiv[Microdiv$Reads=="QC",]) + geom_boxplot(aes(x=factor(cut(Dominant,c(0,0.25,0.5,0.75,1))),y=Ratio_recovery_largest,fill=Asber))+ ylab("Genome recovery in largest contig compared\n to initial assembly (without strain heterogeneity")  + scale_y_continuous(lim=c(0,1),labels=scales::percent) + scale_x_discrete(labels=c("[0-25%]","[50-75%]","[75-100%]")) + xlab("Relative abundance of the dominant strain in the population") + nice_theme + ggtitle("Influence of dominant strain relative abundance\n on QC reads assemblies")
plot_4<-ggplot(data=Microdiv[Microdiv$Asber=="Spades",]) + geom_boxplot(aes(x=factor(cut(Dominant,c(0,0.25,0.5,0.75,1))),y=Ratio_recovery_largest,fill=Reads))+ ylab("Genome recovery in largest contig compared\n to initial assembly (without strain heterogeneity")  + scale_y_continuous(lim=c(0,1),labels=scales::percent) + scale_x_discrete(labels=c("[0-25%]","[50-75%]","[75-100%]")) + xlab("Relative abundance of the dominant strain in the population") + nice_theme + ggtitle("Influence of dominant strain relative abundance\n on metaSpades assemblies")
plot_2<-ggplot(data=Microdiv[Microdiv$Reads=="QC",]) + geom_boxplot(aes(x=factor(cut(ANI,c(90,95,97,100))),y=Ratio_recovery_largest,fill=Asb)) + ylab("Genome recovery in largest contig compared\n to initial assembly (without strain heterogeneity")  + scale_y_continuous(lim=c(0,1),labels=scales::percent) + scale_x_discrete(labels=c("(90-95%]","(95-97%]","(97-100%]")) + xlab("Average ANI of strains relative to the population consensus genome") + nice_theme + ggtitle("Influence of ANI to population consensus genome\n on QC reads assemblies")
plot_5<-ggplot(data=Microdiv[Microdiv$Asber=="Spades",]) + geom_boxplot(aes(x=factor(cut(ANI,c(90,95,97,100))),y=Ratio_recovery_largest,fill=Reads)) + ylab("Genome recovery in largest contig compared\n to initial assembly (without strain heterogeneity")  + scale_y_continuous(lim=c(0,1),labels=scales::percent) + scale_x_discrete(labels=c("(90-95%]","(95-97%]","(97-100%]")) + xlab("Average ANI of strains relative to the population consensus genome") + nice_theme + ggtitle("Influence of ANI to population consensus genome\n on metaSpades assemblies")
plot_3<-ggplot(data=Microdiv[Microdiv$Reads=="QC",]) + geom_boxplot(aes(x=factor(Nstrains),y=Ratio_recovery_largest,fill=Asber)) + ylab("Genome recovery in largest contig compared\n to initial assembly (without strain heterogeneity")  + scale_y_continuous(lim=c(0,1),labels=scales::percent) + xlab("Number of different strains in the population") + nice_theme + ggtitle("Influence of number of strains in population\n on QC reads assemblies")
plot_6<-ggplot(data=Microdiv[Microdiv$Asber=="Spades",]) + geom_boxplot(aes(x=factor(Nstrains),y=Ratio_recovery_largest,fill=Reads)) + ylab("Genome recovery in largest contig compared\n to initial assembly (without strain heterogeneity")  + scale_y_continuous(lim=c(0,1),labels=scales::percent) + xlab("Number of different strains in the population") + nice_theme + ggtitle("Influence of number of strains in population\n on metaSpades assemblies")

pdf("Microdiv_example.pdf",width=16,height=9)
grid.arrange(plot_1,plot_2,plot_3,plot_4,plot_5,plot_6,ncol=3,nrow=2)
dev.off()

fig_2_plot_4<-ggplot(data=Microdiv[Microdiv$Reads=="QC" & Microdiv$Asber!="Omega" & Microdiv$Asber!="Metavelvet",]) + geom_boxplot(aes(x=interaction(factor(cut(ANI,c(90,95,97,100))),factor(cut(Dominant,c(0,0.25,0.5,0.75,1)))),y=Ratio_recovery_largest,fill=Asber)) + scale_y_continuous(lim=c(0,1),labels=scales::percent) + ylab("Genome recovery in largest contig compared\n to initial assembly (without strain heterogeneity") + nice_theme

pdf("Fig_2_errors.pdf",width=12,height=9)
grid.arrange(fig_2_plot_1,fig_2_plot_2,fig_2_plot_3,fig_2_plot_4,ncol=2,nrow=2)
dev.off()


# test these 3 parameters with an ANOVA
tmp<-Microdiv[Microdiv$Asber!="Omega" & Microdiv$Asber!="Metavelvet",]
tmp$Dominant<-cut(tmp$Dominant,c(0,0.25,0.5,0.75,1))
tmp$ANI<-cut(tmp$ANI,c(90,95,97,100))
tmp$Nstrains<-factor(tmp$Nstrains)
tmp.modl <- lm(Ratio_recovery_largest ~ Dominant + ANI + Nstrains , data = tmp)
summary(tmp.modl)
anova(tmp.modl)

tmp<-Microdiv[Microdiv$Asber=="Spades",]
tmp$Dominant<-cut(tmp$Dominant,c(0,0.25,0.5,0.75,1))
tmp$ANI<-cut(tmp$ANI,c(90,95,97,100))
tmp$Nstrains<-factor(tmp$Nstrains)
tmp.modl <- lm(Ratio_recovery_largest ~ Dominant + ANI + Nstrains, data = tmp)
summary(tmp.modl)
anova(tmp.modl)

# Correlation for each genome between Assemblies
vec<-list()
vec_assembler<-unique(Summary_results_v2_basic$Asber[Summary_results_v2_basic$Asber!="Metavelvet" & Summary_results_v2_basic$Asber!="Omega"])
for (i in 1:(length(vec_assembler)-1)){
  for (j in (i+1):length(vec_assembler)){
    df_1<-Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asb==paste(vec_assembler[i],"_QC",sep=""),]
    df_1<-df_1[order(df_1$Sample,df_1$Genome),]
    vec_x<-df_1$Recovery
    df_2<-Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asb==paste(vec_assembler[j],"_QC",sep=""),]
    df_2<-df_2[order(df_2$Sample,df_2$Genome),]
    vec_y<-df_2$Recovery
    cor_v<-cor.test(vec_x,vec_y)
    df<-data.frame(vec_x,vec_y)
    vec[[length(vec) + 1]]<-ggplot(data=df) + geom_point(aes(x=vec_x,y=vec_y)) +  nice_theme +  ylab(paste("Recovery through ",vec_assembler[j],sep="")) + xlab(paste("Recovery through ",vec_assembler[i],sep="")) + geom_abline(intercept=0)+ ggtitle(sprintf("r=%0.3f p-value < 2.2e-16",cor_v$estimate,cor_v$p.value))
  }
}

vec_assembler<-unique(Summary_results_v2_basic$Asber[Summary_results_v2_basic$Asber!="Metavelvet" & Summary_results_v2_basic$Asber!="Omega"])
for (i in 1:(length(vec_assembler)-1)){
  for (j in (i+1):length(vec_assembler)){
    df_1<-Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asb==paste(vec_assembler[i],"_QC",sep=""),]
    df_1<-df_1[order(df_1$Sample,df_1$Genome),]
    vec_x<-df_1$Largest_contig_coverage
    df_2<-Summary_results_v2_by_genome[Summary_results_v2_by_genome$Asb==paste(vec_assembler[j],"_QC",sep=""),]
    df_2<-df_2[order(df_2$Sample,df_2$Genome),]
    vec_y<-df_2$Largest_contig_coverage
    cor_v<-cor.test(vec_x,vec_y)
    df<-data.frame(vec_x,vec_y)
    vec[[length(vec) + 1]]<-ggplot(data=df) + geom_point(aes(x=vec_x,y=vec_y)) +  nice_theme +  ylab(paste("Largest contig coverage through ",vec_assembler[j],sep="")) + xlab(paste("Largest contig coverage through ",vec_assembler[i],sep="")) + geom_abline(intercept=0) + ggtitle(sprintf("r=%0.3f p-value < 2.2e-16",cor_v$estimate,cor_v$p.value))
  }
}

pdf("Correlation_between_assemblers.pdf", width=12, height=9)
grid.arrange(vec[[1]],vec[[2]],vec[[3]],vec[[4]],vec[[5]],vec[[6]],nrow=2,ncol=3)
dev.off()

## Now plot the sensitivity specificity vs mapping => Fig. 3
cover<-1 # Can be 0,1,10,50,100 => Only look at genome covered at 1x or more for sensitivity analyses
type<-"bbmap" 
size<-500
Sens_spec<-read.csv(paste("Mapping/Sensitivity_Specificity_",type,"_",cover,"_",size,".csv",sep=""))
Sens_spec$Th_identity<-factor(Sens_spec$Th_identity,levels=c("0","80","90","95","98"),ordered=T)
plot_1<-ggplot(data=Sens_spec) + geom_boxplot(aes(x=factor(Th_coverage),y=Sensitivity,fill=Th_identity)) + xlab("Threshold on genome coverage") + ylab(paste("Sensitivity for genomes covered >= ",cover,"x",sep="")) + nice_theme + scale_y_continuous(lim=c(0,1),labels=scales::percent) + ggtitle(paste("Sensitivity (contigs >= ",size,"bp)",sep="")) + theme(legend.position="bottom")
plot_2<-ggplot(data=Sens_spec) + geom_boxplot(aes(x=factor(Th_coverage),y=Fdr,fill=Th_identity)) + xlab("Threshold on genome coverage") + ylab("False discovery rate") + nice_theme + scale_y_continuous(lim=c(0,1),labels=scales::percent) + ggtitle(paste("FPR (contigs >= ",size,"bp)",sep="")) + theme(legend.position="bottom")
plot_3<-ggplot(data=Sens_spec) + geom_boxplot(aes(x=factor(Th_coverage),y=Contig_by_genome,fill=Th_identity)) + xlab("Threshold on genome coverage") + ylab("Average number of contigs by genome") + nice_theme + ggtitle(paste("Number of contigs by genome (contigs >= ",size,"bp)",sep="")) + scale_y_continuous(lim=c(1,5)) + theme(legend.position="bottom")
size<-10000
Sens_spec<-read.csv(paste("Mapping/Sensitivity_Specificity_",type,"_",cover,"_",size,".csv",sep=""))
Sens_spec$Th_identity<-factor(Sens_spec$Th_identity,levels=c("0","80","90","95","98"),ordered=T)
plot_4<-ggplot(data=Sens_spec) + geom_boxplot(aes(x=factor(Th_coverage),y=Sensitivity,fill=Th_identity)) + xlab("Threshold on genome coverage") + ylab(paste("Sensitivity (among genomes covered >= ",cover,"x",sep="")) + nice_theme + scale_y_continuous(lim=c(0,1),labels=scales::percent) + ggtitle(paste("Sensitivity (contigs >= ",size,"bp)",sep="")) + theme(legend.position="bottom")
plot_5<-ggplot(data=Sens_spec) + geom_boxplot(aes(x=factor(Th_coverage),y=Fdr,fill=Th_identity)) + xlab("Threshold on genome coverage") + ylab("False discovery rate") + nice_theme + scale_y_continuous(lim=c(0,1),labels=scales::percent) + ggtitle(paste("FPR (contigs >= ",size,"bp)",sep="")) + theme(legend.position="bottom")
plot_6<-ggplot(data=Sens_spec) + geom_boxplot(aes(x=factor(Th_coverage),y=Contig_by_genome,fill=Th_identity)) + xlab("Threshold on genome coverage") + ylab("Average number of contigs by genome") + nice_theme + ggtitle(paste("Number of contigs by genome (contigs >= ",size,"bp)",sep="")) + scale_y_continuous(lim=c(1,5)) + theme(legend.position="bottom")

pdf("Fig_3_Mapping_thresholds.pdf",width=16,height=10)
grid.arrange(plot_1,plot_2,plot_3,plot_4,plot_5,plot_6,nrow=2,ncol=3)
dev.off()

## Supplementary figure - impact of contig size threshold on over-representation of genomes in population pool
Nb_spectrum<-read.csv("Mapping/Nb_contig_by_genome_bbmap_75-90_spectrum.csv")
plot_s<-ggplot(data=Nb_spectrum) + geom_boxplot(aes(x=factor(Th_size),y=Contig_by_genome)) + nice_theme + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1)) + ylab("Avrage number of different contigs by genome") + xlab("Minimum contig size to be considered as a population")
pdf("Fig_SX_Spectrum.pdf",width=8,height=5)
grid.arrange(plot_s)
dev.off()

### Now go to Fig. 4 -> Alpha diversity (absolute / trend) and Beta diversity
# With 75% coverage and 90% Id
# Top row will be alpha diversity -> panels A / B / C -> S_obs, Shannon, Simpson -> highlights that normalization that only apply a factor to samples will not change 
Merged<-read.csv("Merged_all_methods_read_counts_all.csv")
# First S obs -> these approcahes will focus on abundant populations
# vec_col<-c("Ref"="black","Read_counts"="#d7301f","Reads_per_position"="#feb24c","Read_counts_rarefied_per_position"="#6a51a3","Normalized_Reads_per_position"="#4eb3d3","DESeq_Read_counts_per_position"="#005a32","MGSeq_Read_counts_per_position"="#a6cee3","RPKM_norm_reads"="#1f78b4")
vec_col<-c("Ref"="black","Counts"="#d7301f","Rarefied"="#6a51a3","Normalized"="#4eb3d3","DESeq"="#005a32","MGSeq"="#a6cee3","RPKM"="#1f78b4")
tmp<-Merged[Merged$Indice=="S_obs" & (Merged$Method=="Ref" | Merged$Method=="Counts"),]
tmp$Sample<-factor(tmp[tmp$Method=="Ref",]$Sample,levels=tmp[tmp$Method=="Ref",]$Sample[order(tmp$Value)])
Fig_4_1<-ggplot(data=tmp) + geom_point(aes(x=Sample,y=Value,col=Method)) + geom_line(aes(x=Sample,y=Value,col=Method,linetype=Subset,group=interaction(Method,Subset))) + nice_theme + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1)) + ylab("# populations observed") + scale_y_continuous(lim=c(0,1000)) + scale_color_manual(values=vec_col)+ theme(legend.position="bottom")  + scale_linetype_manual(values=c(1,3,5,6))

# Then Shannon
tmp<-Merged[Merged$Indice=="Shannon"  & (Merged$Method=="Ref" | Merged$Method=="Normalized" | Merged$Method=="Rarefied" | Merged$Method=="DESeq"),]
tmp$Sample<-factor(tmp[tmp$Method=="Ref",]$Sample,levels=tmp[tmp$Method=="Ref",]$Sample[order(tmp$Value)])
Fig_4_2<-ggplot(data=tmp) + geom_point(aes(x=Sample,y=Value,col=Method)) + geom_line(aes(x=Sample,y=Value,linetype=Subset,col=Method,group=interaction(Method,Subset))) + nice_theme + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1)) + ylab("Shannon diversity index") + scale_color_manual(values=vec_col) + theme(legend.position="bottom",legend.text=element_text(size=8),legend.key.size=unit(8,"points")) + scale_linetype_manual(values=c(1,3,5,6)) + scale_y_continuous(lim=c(2,6))

# And Simpson
tmp<-Merged[Merged$Indice=="Simpson" & (Merged$Method=="Ref" | Merged$Method=="Normalized" | Merged$Method=="Rarefied" | Merged$Method=="DESeq"),]
tmp$Sample<-factor(tmp[tmp$Method=="Ref",]$Sample,levels=tmp[tmp$Method=="Ref",]$Sample[order(tmp$Value)])
Fig_4_3<-ggplot(data=tmp) + geom_point(aes(x=Sample,y=Value,col=Method)) + geom_line(aes(x=Sample,y=Value,linetype=Subset,col=Method,group=interaction(Method,Subset))) + nice_theme + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1)) + ylab("Simpson diversity index") + scale_color_manual(values=vec_col) + theme(legend.position="bottom",legend.text=element_text(size=8),legend.key.size=unit(8,"points"))  + scale_linetype_manual(values=c(1,3,5,6)) + scale_y_continuous(lim=c(0.85,1))

# Now Bray Curtis x3 -> One for each of initial / subset_10 / subset_1
Method_comp<-read.csv("Method_comparison_read_counts_initial.csv")
Method_comp$Method<-factor(Method_comp$Method,levels=c("Counts","Rarefied","Normalized","MGSeq","RPKM","DESeq"),ordered=T)
Fig_4_4<-ggplot(Method_comp[Method_comp$Metric=="Bray-Curtis",]) + geom_boxplot(aes(x=Method,y=Difference,fill=Method)) + nice_theme + ggtitle("Bray-Curtis distance between samples - intial") + ylab("Estimated value vs real value") + scale_y_continuous(labels=scales::percent) + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1)) + scale_fill_manual(values=vec_col) + theme(legend.position="none")

Method_comp<-read.csv("Method_comparison_read_counts_subset_10.csv")
Method_comp$Method<-factor(Method_comp$Method,levels=c("Counts","Rarefied","Normalized","MGSeq","RPKM","DESeq"),ordered=T)
Fig_4_5<-ggplot(Method_comp[Method_comp$Metric=="Bray-Curtis",]) + geom_boxplot(aes(x=Method,y=Difference,fill=Method)) + nice_theme + ggtitle("Bray-Curtis distance between samples - subset 10%") + ylab("Estimated value vs real value") + scale_y_continuous(labels=scales::percent) + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1)) + scale_fill_manual(values=vec_col) + theme(legend.position="none")

Method_comp<-read.csv("Method_comparison_read_counts_subset_1.csv")
Method_comp$Method<-factor(Method_comp$Method,levels=c("Counts","Rarefied","Normalized","MGSeq","RPKM","DESeq"),ordered=T)
Fig_4_6<-ggplot(Method_comp[Method_comp$Metric=="Bray-Curtis",]) + geom_boxplot(aes(x=Method,y=Difference,fill=Method)) + nice_theme + ggtitle("Bray-Curtis distance between samples - subset 1%") + ylab("Estimated value vs real value") + scale_y_continuous(labels=scales::percent) + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1)) + scale_fill_manual(values=vec_col) + theme(legend.position="none")

pdf("Fig_4_Alpha_Beta_Diversity.pdf",width=12,height=9)
grid.arrange(Fig_4_1,Fig_4_2,Fig_4_3,Fig_4_4,Fig_4_5,Fig_4_6,nrow=2,ncol=3)
dev.off()

# Now we show how NMDS is affected (supp Mat)
library(vegan)
list_files<-c("Genome_coverage_matrix.csv","Abundance_matrices_subset_1/Read_counts.csv","Abundance_matrices_subset_1/Reads_per_position.csv","Abundance_matrices_subset_1/Normalized_Reads_per_position.csv","Abundance_matrices_subset_1/Read_counts_rarefied_per_position.csv","Abundance_matrices_subset_1/MGSeq_Read_counts_per_position.csv","Abundance_matrices_subset_1/DESeq_Read_counts_per_position.csv","Abundance_matrices_subset_1/RPKM_norm_reads.csv")
list_treatments<-c("Reference","Reads_counts_subset_1","Reads_per_position_subset_1","Reads_per_position_norm_subset_1","Reads_per_position_rared_subset_1","MGSeq_Read_counts_per_position_subset_1","DESeq_Read_counts_per_position_subset_1","RPKM_subset_1")
vec_col<-c("Sample_1"="#4292c6","Sample_2"="#9ecae1","Sample_3"="#084594","Sample_4"="#c6dbef","Sample_5"="#2171b5","Sample_6"="#9e9ac8","Sample_7"="#bcbddc","Sample_8"="#807dba","Sample_9"="#fe9929","Sample_10"="#fec44f","Sample_11"="#ec7014","Sample_12"="#74c476","Sample_13"="#a1d99b","Sample_14"="#41ab5d")
tab_plot<-list()

coverage<-read.csv(list_files[1],header=T)
# Have to reorder this coverage to match the later files
coverage<-coverage[,c(1,10,11,12,13,14,2,3,4,5,6,7,8,9)]
grouping<-c("Group_1","Group_3","Group_3","Group_4","Group_4","Group_4","Group_1","Group_1","Group_1","Group_1","Group_2","Group_2","Group_2","Group_3")
Ref_MDS <- metaMDS(t(coverage),distance="bray")  
adonis(t(coverage) ~ grouping)
Ref_MDS_df<-data.frame(Sample=character(),MDS1=double(),MDS2=double(),Method=character(),stringsAsFactors = F)
tmp<-data.frame(rownames(Ref_MDS$points),Ref_MDS$points[,1],Ref_MDS$points[,2],rep(list_treatments[1],length(rownames(Ref_MDS$points))))
names(tmp)<-names(Ref_MDS_df)
Ref_MDS_df<-rbind(Ref_MDS_df,tmp)
tab_plot[[1]]<-ggplot(data=Ref_MDS_df) + geom_point(aes(x=MDS1,y=MDS2,fill=Sample),pch=21,size=4) + geom_text(aes(x=MDS1,y=MDS2,label=Sample),size=3) + theme(legend.position="none") + ggtitle(list_treatments[i]) + scale_fill_manual(values=vec_col)+ nice_theme
for (i in 2:length(list_files)){
  coverage<-read.csv(list_files[i],header=T)
  MDS <- metaMDS(t(coverage),distance="bray")
  print(adonis(t(coverage) ~ grouping))
  vare.proc<-protest(Ref_MDS,MDS)
  MDS_df<-data.frame(row.names(vare.proc$Yrot),vare.proc$Yrot,vare.proc$X)
  colnames(MDS_df)<-c("Sample","MDS1","MDS2","MDS1_ref","MDS2_ref")
  tab_plot[[i]]<-ggplot(data=MDS_df) + geom_point(aes(x=MDS1,y=MDS2,fill=Sample),pch=21,size=4) + geom_segment(aes(x=MDS1_ref,y=MDS2_ref,xend=MDS1,yend=MDS2),arrow = arrow(length = unit(0.02, "npc"), type="closed")) + geom_point(aes(x=MDS1_ref,y=MDS2_ref),pch=21,size=1,fill="black") + theme(legend.position="none") + scale_fill_manual(values=vec_col) + ggtitle(sprintf("%s %0.2f %0.2f %0.1e",list_treatments[i],vare.proc$ss,vare.proc$scale,vare.proc$signif)) + nice_theme
}

pdf("Fig_SX_NMDS_subset_1.pdf",width=22,height=12)
grid.arrange(tab_plot[[1]],tab_plot[[2]],tab_plot[[3]],tab_plot[[4]],tab_plot[[5]],tab_plot[[6]],tab_plot[[7]],tab_plot[[8]],nrow=2,ncol=4)
dev.off()

# For stats, we can do mantel tests on basic indexes (Shannon and simpson, recomputing euclidean distances)
library(ade4)
Merged <- data.frame(Sample=character(),Indice=character(), Value=double(), Method=character(), stringsAsFactors=FALSE)
file_names<-c("Genome_coverage_matrix_distances.tsv","Abundance_matrices/Read_counts_indexes.tsv","Abundance_matrices/Reads_per_position_indexes.tsv","Abundance_matrices/Normalized_Reads_per_position_indexes.tsv","Abundance_matrices/DESeq_Read_counts_per_position_indexes.tsv","Abundance_matrices/MGSeq_Read_counts_per_position_indexes.tsv","Abundance_matrices/RPKM_norm_reads_indexes.tsv")
name_list<-c("Ref","Read_counts","Read_per_position","Normalized_reads_per_position","DESeq","MGSeq","RPKM")
data_list<-list()
i<-1
for (i in 1:length(file_names)){
  tmp<-read.delim(file_names[i],header=T)
  toto<-data.frame(cbind(tmp,rep(name_list[i],nrow(tmp))))
  colnames(toto)<-c("Sample","Indice","Value","Method")
  Merged<-rbind(Merged,toto)
  data_list[[i]]<-toto
  i<-i+1
}

ggplot(data=Merged[Merged$Indice=="Shannon",]) + geom_bar(aes(x=factor(Sample),y=Value,fill=Method),stat="identity",position="dodge") + nice_theme + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1))
ggplot(data=Merged[Merged$Indice=="Simpson",]) + geom_bar(aes(x=factor(Sample),y=Value,fill=Method),stat="identity",position="dodge") + nice_theme + theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1))

indexes<-c("Shannon","Simpson")
for (index in indexes){
  i_ref<-2 ## 1 for ref
  mat<-as.matrix(data_list[[i_ref]]$Value[data_list[[i_ref]]$Indice==index])
  for (i in 2:length(data_list)){
    mat<-cbind(mat,data_list[[i]]$Value[data_list[[i]]$Indice==index])
  }
  colnames(mat)<-name_list
  row.names(mat)<-row.names(data_list[[i_ref]][data_list[[i_ref]]$Indice==index,])
  dist_ref<-dist(mat[,i_ref])
  for (i in 2:ncol(mat)){
    dist_alt<-dist(mat[,i])
    test<-mantel.rtest(dist_ref,dist_alt,nrepet=999)
    print(paste(index," ",colnames(mat)[i]," vs ",colnames(mat)[i_ref]," -> ",test$obs," p-value:",test$pvalue,sep=""))
  }
}

## A little more complex for distances already calculated : have to transform to a square matrix
# -> i,j and j,i set to the same value -> should give a square matrix
indexes<-c("Shannon_dist","Simpson_dist","Bray-Curtis","Sorensen")
for (index in indexes){
  vec_ref<-data_list[[1]]$Value[data_list[[1]]$Indice==index]
  matrix_ref<-matrix(0,14,14)
  k<-0
  for (i in 1:13){
    for (j in (i+1):14){
      k<-k+1
      matrix_ref[j,i]<-vec_ref[k]
    }
  }
  for (method in 2:length(data_list)){
    name<-name_list[method]
    vec_alt<-data_list[[method]]$Value[data_list[[method]]$Indice==index]
    matrix_alt<-matrix(0,14,14)
    k<-0
    for (i in 1:13){
      for (j in (i+1):14){
        k<-k+1
        matrix_alt[j,i]<-vec_alt[k]
      }
    }
    test<-mantel.rtest(as.dist(matrix_ref),as.dist(matrix_alt),nrepet=999)
    print(paste(index," ",name," vs ref -> ",test$obs," p-value:",test$pvalue,sep=""))
  }
}


## Comparing Bray-Curtis between every pair
index<-"Bray-Curtis"
for (method_1 in 1:length(data_list)){
  name_1<-name_list[method_1]
  vec_ref<-data_list[[method_1]]$Value[data_list[[method_1]]$Indice==index]
  matrix_ref<-matrix(0,14,14)
  k<-0
  for (i in 1:13){
    for (j in (i+1):14){
      k<-k+1
      matrix_ref[j,i]<-vec_ref[k]
    }
  }
  for (method_2 in 1:length(data_list)){
    name_2<-name_list[method_2]
    vec_alt<-data_list[[method_2]]$Value[data_list[[method_2]]$Indice==index]
    matrix_alt<-matrix(0,14,14)
    k<-0
    for (i in 1:13){
      for (j in (i+1):14){
        k<-k+1
        matrix_alt[j,i]<-vec_alt[k]
      }
    }
    test<-mantel.rtest(as.dist(matrix_ref),as.dist(matrix_alt),nrepet=999)
    print(paste(index," ",name_1," vs ",name_2," -> ",test$obs," p-value:",test$pvalue,sep=""))
  }
}


# Check % variation in BC
Method_comp<-read.csv("Method_comparison_read_counts_initial.csv")
Method_comp<-read.csv("Method_comparison_read_counts_subset_10.csv")
Method_comp<-read.csv("Method_comparison_read_counts_subset_1.csv")

sub<-Method_comp
sub<-subset(Method_comp, (grepl("Sample_2",Sample)) | (grepl("Sample_4",Sample)) | (grepl("Sample_6",Sample)) | (grepl("Sample_9",Sample)) | (grepl("Sample_10",Sample)) | (grepl("Sample_12",Sample)) | (grepl("Sample_14",Sample)))
sub<-sub[sub$Method=="Counts",]
sub<-sub[sub$Method=="MGSeq",]
sub<-sub[sub$Method=="Rarefied",]

min(abs(sub[sub$Metric=="Bray-Curtis",]$Difference))*100
max(abs(sub[sub$Metric=="Bray-Curtis",]$Difference))*100
mean(abs(sub[sub$Metric=="Bray-Curtis",]$Difference))*100
median(abs(sub[sub$Metric=="Bray-Curtis",]$Difference))*100

# Check maximum deviation from ref
max(abs(sub[sub$Metric=="Shannon",]$Difference))*100
max(abs(sub[sub$Metric=="Simpson",]$Difference))*100
max(abs(sub[sub$Metric=="Bray-Curtis",]$Difference))*100

