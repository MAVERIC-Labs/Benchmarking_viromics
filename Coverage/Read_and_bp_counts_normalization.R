# Do the normalization
# Get data
in_dir<-"Abundance_matrices/" # For basic - regular 
in_dir<-"Abundance_matrices_subset_1/" # For subset 1 percent
in_dir<-"Abundance_matrices_subset_10/" # For subset 10 percent

Read_counts<-read.csv(paste(in_dir,"Read_counts.csv",sep=""))
Bp_counts<-read.csv(paste(in_dir,"Bp_counts.csv",sep=""))
Contig_length<-read.csv(paste(in_dir,"Pop_length.csv",sep=""))

# First EdgeR
library(edgeR)
CP_reads<-DGEList(counts=Read_counts,group=c("1","1","1","1","1","1","1","1","1","1","1","1","1","1"))
CP_reads<-calcNormFactors(CP_reads)        
CP_reads<-estimateCommonDisp(CP_reads)  
CP_reads<-estimateTrendedDisp(CP_reads)
CP_reads<-estimateTagwiseDisp(CP_reads)
RPKM_CP_reads<-rpkm(CP_reads, gene.length=Contig_length$Length, normalized.lib.sizes=T, log=F) # Get a rpkm
write.csv(RPKM_CP_reads, paste(in_dir,"RPKM_norm_reads.csv",sep=""),quote=F)
CP_bp<-DGEList(counts=Bp_counts,group=c("1","1","1","1","1","1","1","1","1","1","1","1","1","1"))
CP_bp<-calcNormFactors(CP_bp)        
CP_bp<-estimateCommonDisp(CP_bp)  
CP_bp<-estimateTrendedDisp(CP_bp)
CP_bp<-estimateTagwiseDisp(CP_bp)
RPKM_CP_bp<-rpkm(CP_bp, gene.length=Contig_length$Length, normalized.lib.sizes=T, log=F) # Get a rpkm
write.csv(RPKM_CP_bp, paste(in_dir,"RPKM_norm_bp.csv",sep=""),quote=F)

# Then MetagenomeSeq
library(metagenomeSeq)
Coverage.MR <- newMRexperiment(Read_counts)
p <- cumNormStat(Coverage.MR, pFlag=TRUE)
Coverage.MR <- cumNorm(Coverage.MR, p=p)
normFactors(Coverage.MR)
Coverage.norm <- MRcounts(Coverage.MR, norm=T, log=F)
#export normalized tables
write.csv(Coverage.norm, paste(in_dir,"MGSeq_Read_counts.csv",sep=""),quote=F)
Coverage.MR <- newMRexperiment(Bp_counts)
p <- cumNormStat(Coverage.MR, pFlag=TRUE)
Coverage.MR <- cumNorm(Coverage.MR, p=p)
normFactors(Coverage.MR)
Coverage.norm <- MRcounts(Coverage.MR, norm=T, log=F)
#export normalized tables
write.csv(Coverage.norm, paste(in_dir,"MGSeq_Bp_counts.csv",sep=""),quote=F)
detach("package:metagenomeSeq", unload=TRUE)

# Then DESeq
library(DESeq2)
Fake_c<-read.csv(paste(in_dir,"Library_size.csv",sep=""))
Fake_c<-cbind(c(rep("Control",7),rep("Treatment",7)),Fake_c) # Create this fake condition for DESeq, but we won't use it (thanks to blind=TRUE)
colnames(Fake_c)<-c("condition","library","reads","bp")
row.names(Fake_c)<-Fake_c$library
dds_reads<- DESeqDataSetFromMatrix(countData = Read_counts,colData = Fake_c,design = ~ condition)
geoMeans <- apply(Read_counts, 1, function(row) if (all(row == 0)) 0 else exp(mean(log(row[row != 0])))) # Have to work around the geometric means, because all genes have at least one 0 in this dataset, so instead we use an alternative estimator
dds_reads<-estimateSizeFactors(dds_reads,geoMeans=geoMeans)
vst<-varianceStabilizingTransformation(dds_reads, fitType="local",blind=TRUE)
matrix<-2^assay(vst)
matrix[matrix<1]<-0 # We transform DESeq data back in "read counts", setting to 0 all the ones with less than 1 read 
write.csv(matrix, paste(in_dir,"DESeq_Read_counts.csv",sep=""),quote=F)
dds_reads<- DESeqDataSetFromMatrix(countData = Bp_counts,colData = Fake_c,design = ~ condition)
geoMeans <- apply(Bp_counts, 1, function(row) if (all(row == 0)) 0 else exp(mean(log(row[row != 0])))) # Have to work around the geometric means, because all genes have at least one 0 in this dataset, so instead we use an alternative estimator
dds_reads<-estimateSizeFactors(dds_reads,geoMeans=geoMeans)
vst<-varianceStabilizingTransformation(dds_reads, fitType="local",blind=TRUE)
matrix<-2^assay(vst)
matrix[matrix<1]<-0 # We transform DESeq data back in "read counts", setting to 0 all the ones with less than 1 read 
write.csv(matrix, paste(in_dir,"DESeq_Bp_counts.csv",sep=""),quote=F)

