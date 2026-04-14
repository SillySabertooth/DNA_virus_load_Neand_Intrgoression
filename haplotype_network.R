## script to generate haplotype networks for two archaic candidate loci on chr17

## for all SNPs in LD with the lead SNP report
## (i) aSNP status
## (ii) frequency in YRI
## (iii) LD with lead SNP
## (iii) presence in archaic genomes
## (iv) core haplotype they are associated with
## (v) maybe selection statistics

## meta data
library(data.table)
library(reticulate)
library(parallel)
library(kgp)
library(Biostrings)
library(dplyr)
library(readr)
library(pegas)
library(ape)   # for as.DNAbin
library(RColorBrewer)
library(tibble)  # make sure this is loaded

## generate color vector used for LD and frequency statistics
col_fun <- colorRampPalette(c("blue","green","yellow","orange","red"))
ncolors <- 1000
palette <- col_fun(ncolors)

# Function to map a value in [0,1] to palette index
map_color <- function(x) {
  # clamp to [0,1] just in case
  x <- pmin(pmax(x, 0), 1)
  idx <- ceiling(x * ncolors)
  idx[idx == 0] <- 1        # handle 0 exactly
  palette[idx]
}

## load aSNPs table from Yermakovich et al 2024
a=fread("aSNPs.haplotypes.v1.tsv",data.table=F)

## list of UK Biobank LD matrices
ukbb.ld=c(
    "chr6_26000001_29000001.npz2",
    "chr6_27000001_30000001.npz2",
    "chr6_31000001_34000001.npz2",
    "chr6_32000001_35000001.npz2",
    "chr6_33000001_36000001.npz",
    
    "chr5_94000001_97000001.npz",
    "chr5_95000001_98000001.npz",
    "chr5_96000001_99000001.npz",
    
    "chr17_4000001_7000001.npz",
    
    "chr17_37000001_40000001.npz",
    "chr17_38000001_41000001.npz",
    "chr17_39000001_42000001.npz"
)

#########################################
## first region
ld=c()
for(i in ukbb.ld[grep("chr17_4",ukbb.ld)]){
    if(file.exists(paste0(i,".rdat"))){
        load(paste0(i,".rdat"))
        ld=rbind(ld,ld.with.lead.aSNP)
    }
}

## first virus with association
## GWAS summary stats file
f="EBV_invnorm.bgen.MAF.stats.gz"

## lead aSNP
asnp="17:4664269:T:C"

## tested virus
virus="EBV"

b=fread(cmd=paste0("gunzip -dc ",f),data.table=F)

## haplotype region
hap=r=c(17,4657614,4721917)

## subset GWAS summary stats to region of interest
b1=b[b[,2]==r[1] & b[,3]>(4664269-1000000) & b[,3]<(4664269+1000000),]
b2=b1[paste0("chr",b1[,2],":",b1[,3],":",b1[,5],":",b1[,6]) %in% a[,3],]

## get LD information
id=sapply(1:nrow(b1),function(i) c(grep(gsub("chr","",paste0("chr",b1[i,2],":",b1[i,3],":",b1[i,5],":",b1[i,6])),ld[,1]),
                                   grep(gsub("chr","",paste0("chr",b1[i,2],":",b1[i,3],":",b1[i,5],":",b1[i,6])),ld[,2])))

col <- rep("#808080", nrow(b1))
ll <- rep(-1,nrow(b1))
for(i in 1:length(id)){
    if(length(id[[i]]) == 1){
        col[i] <- map_color(ld[id[[i]],3])
        ll[i] <- ld[id[[i]],3]
    }
    if(length(id[[i]]) == 2){
        col[i] <- map_color(mean(ld[id[[i]],3]))
        ll[i] <- mean(ld[id[[i]],3])
    }   
    if(length(id[[i]]) > 2){
        col[i] <- "#800080"
        ll[i] <- 1.5
    }
}

## get YRI frequencies
## for SNPs in candidate region
gen=read.table("snps_only_reg1.txt",as.is=T)

vep=fread("chr17_reg1_vep.in",data.table=F)

## information on 1,000 Genomes samples
sam=fread("samples.txt",data.table=F,head=F)[,1]

## 1000G meta samples information
meta <- as.data.frame(kgpe)  # 3,202 samples

## Ferquency in YRI
fr.yri=apply(gen[,which(sam %in% meta[meta[,7]=="YRI",2])+4],1,function(x) sum(unlist(sapply(x,function(y) strsplit(y,"\\|")))==1)/(sum(sam %in% meta[meta[,7]=="YRI",2])*2))

col1 <- rep("#808080", nrow(b1))
ll1 <- rep(NA,nrow(b1))

for(i in 1:nrow(b1)){
    if(b1[i,3] %in% gen[,2]) if(sum(gen[,2]==b1[i,3] & gen[,4]==b1[i,6])>0) col1[i]=map_color(fr.yri[gen[,2]==b1[i,3] & gen[,4]==b1[i,6]])
    if(b1[i,3] %in% gen[,2]) if(sum(gen[,2]==b1[i,3] & gen[,4]==b1[i,6])>0) ll1[i]=fr.yri[gen[,2]==b1[i,3] & gen[,4]==b1[i,6]]
}

## combine information on GWAS info and (i-iii)
b11=cbind(b1,YRI.freq=ll1,LD=ll,aSNP=paste0("chr",b1[,2],":",b1[,3],":",b1[,5],":",b1[,6]) %in% a[,3])

## use variants in LD
bv=b11[b11[,3] %in% vep[,2],]

## adjust frequency for SNPs where alleles are swapped in GWAS and 1,000 Genomes genotype information
bv[bv$A1FREQ<0.5,"YRI.freq"]=1-bv[bv$A1FREQ<0.5,"YRI.freq"]

## module load r/4.3.0
## module load bcftools
## module load any/python/3.8.3-conda

############################
##### region 1
## 1. extract all SNPs in 1,000 Genomes
system("bcftools view -v snps -r chr17:4657614-4721917 CCDG_14151_B01_GRM_WGS_2020-08-05_chr17.filtered.shapeit2-duohmm-phased.vcf.gz | bcftools query -f '%CHROM %POS %REF %ALT[\t%GT]\n'  > snps_only.txt")

## get sample information
system("bcftools query -l CCDG_14151_B01_GRM_WGS_2020-08-05_chr17.filtered.shapeit2-duohmm-phased.vcf.gz > samples.txt")

## 2. generate output fasta file
vcfToHaploFasta <- function(infile, outfile, samples_file = NULL) {

    cat("Reading:", infile, "\n")
    dat <- read.table(infile, header = FALSE, stringsAsFactors = FALSE)

    # Load sample names if provided
    if (!is.null(samples_file)) {
        sample_names <- readLines(samples_file)
    } else {
        # Fall back to generic sample names
        n_samples <- ncol(dat) - 4
        sample_names <- paste0("S", 1:n_samples)
    }

    colnames(dat) <- c("CHROM", "POS", "REF", "ALT", sample_names)

    cat("Detected", length(sample_names), "samples.\n")

    # Prepare haplotypes
    hap1 <- setNames(vector("list", length(sample_names)), sample_names)
    hap2 <- setNames(vector("list", length(sample_names)), sample_names)

    for (i in 1:nrow(dat)) {

        ref <- dat$REF[i]
        alt <- unlist(strsplit(dat$ALT[i], ","))

        for (s in sample_names) {

            gt <- dat[i, s]

            if (gt == "./.") {
                allele1 <- "N"
                allele2 <- "N"
            } else {
                alleles <- strsplit(gt, "\\|")[[1]]
                a1 <- alleles[1]
                a2 <- alleles[2]

                allele1 <- if (a1 == "0") ref else alt[as.numeric(a1)]
                allele2 <- if (a2 == "0") ref else alt[as.numeric(a2)]
            }

            hap1[[s]] <- c(hap1[[s]], allele1)
            hap2[[s]] <- c(hap2[[s]], allele2)
        }
    }

    # Write FASTA
    cat("Writing FASTA:", outfile, "\n")
    conn <- file(outfile, "w")

    for (s in sample_names) {
        writeLines(paste0(">", s, "_H1"), conn)
        writeLines(paste0(paste0(hap1[[s]], collapse="")), conn)

        writeLines(paste0(">", s, "_H2"), conn)
        writeLines(paste0(paste0(hap2[[s]], collapse="")), conn)
    }

    close(conn)
    cat("Done!\n")
}

vcfToHaploFasta("snps_only.txt","1000G_hap.fasta","samples.txt")

## install vsearch
## conda config --add channels defaults
## conda config --add channels bioconda
## conda config --add channels conda-forge
## conda config --set channel_priority strict

## conda create -n vsearch_env vsearch

## conda activate vsearch_env

## cluster based on absolute differences
## for n in {51..70}; do
##     vsearch --cluster_fast 1000G_hap.fasta \
##             --id 0.00 \
##             --maxdiffs $n \
##             --centroids 1000G_core_hap${n}nt.fasta \
##             --uc clusters${n}nt.uc \
##             --threads 4
## done

## get the bases from each haplotype

## using results from 
fa <- readDNAStringSet("1000G_core_hap80nt.fasta")
seqs <- as.character(fa)

## calculate the number of alleles matching the associated region in GWAS
match=t(sapply(1:nrow(tag),function(i) substring(seqs,as.numeric(tag[i,2]),as.numeric(tag[i,2]))==tag[i,1]))

## calcuatle the number of aSNPs in each haplotype (max 12 possible)
sapply(colnames(match),function(x) sum(apply(a[as.numeric(tag[match[,x],2]),1:4],1,function(y) paste(y,collapse=":")) %in% e[,3]))

## find haplotypes that carry the lead SNP
table(match[which(as.numeric(tag[,2])==which(a[,2]==d[which.min(as.numeric(d$P_BOLT_LMM)),3])),])

## check haplotype network results
##########
## check which haplotype variants are in LD block
## SNPs in 1000 Genomes
a=read.table("snps_only.txt", header = FALSE,stringsAsFactors=F)

## SNPs in LD block
b=fread("chr17_reg1_vep.reg",data.table=F,sep="\t")

## original GWAS summary stats
d=fread(cmd="gunzip -dc EBV_invnorm.bgen.MAF.stats.gz",data.table=F,sep="\t")
d=d[d[,2]==17 & d[,3] %in% b[b[,2] %in% a[,2],2],]

## Neandertal variants
e=fread("aSNPs.haplotypes.v1.tsv",data.table=F)

## SNPs in haplotypes that are in LD block and the haplotype allele
tag=cbind(a[a[,2] %in% b[,2],4],which(a[,2] %in% b[,2]),a[a[,2] %in% b[,2],c(3,2)])
tag=cbind(tag,d[d[,3] %in% tag[,4],])
tag[tag[,"A1FREQ"]<0.5,1]=tag[tag[,"A1FREQ"]<0.5,"ALLELE1"]

## add each haplotype to bv and indicate which SNPs are part of it
bv=cbind(bv,hap_1=rep(NA,nrow(bv)),hap_2=rep(NA,nrow(bv)),hap_3=rep(NA,nrow(bv)),hap_4=rep(NA,nrow(bv)),hap_5=rep(NA,nrow(bv)),
         hap_6=rep(NA,nrow(bv)),hap_7=rep(NA,nrow(bv)),hap_8=rep(NA,nrow(bv)),hap_9=rep(NA,nrow(bv)),hap_10=rep(NA,nrow(bv)))

bv[bv[,3] %in% tag[,4],20:29]=match

## add archaic genotype information
arch=fread(cmd="grep -v '^##' chr17_reg1_archaic.vcf",data.table=F)
arch=arch[arch[,2] %in% bv[,3],]

bv=cbind(bv,Altai=FALSE,Chagryrskaya=FALSE,Vindija=FALSE,Denisova=FALSE)

bv[bv[,3] %in% arch[,2],30:33]=arch[arch[,2] %in% bv[,3],10:13]!="./."


## haplotype network
meta <- kgpe  # 3,202 samples

similarity <- "80nt"

# -------------------------------
# 1. Load cluster membership from VSEARCH
# -------------------------------
uc <- read_tsv(paste0("clusters",similarity,".uc"), col_names = FALSE)

# Keep only relevant record types: H, C, S
clusters <- uc %>%
  filter(X1 %in% c("H", "C", "S")) %>%
  select(X1, X2, X9) %>%
  rename(record_type = X1, cluster = X2, sequence = X9)

# -------------------------------
# 2. Load sample metadata
# -------------------------------
## ## for populations
## metadata <- meta %>%
##   select(Sample = id, Population = pop)
## for super populations
metadata <- meta %>%
  select(Sample = id, Population = reg)
# Columns: Sample | Population

clusters <- clusters %>%
  mutate(Sample = sapply(sequence, function(x) strsplit(x, "_")[[1]][1])) %>%
    left_join(metadata, by = "Sample")

# -------------------------------
# 3. Prepare core haplotype sequences for pegas
# -------------------------------
# Read representative sequences (centroids/core haplotypes)
core_haplo <- read.dna(paste0("1000G_core_hap",similarity,".fasta"), format="fasta") # DNAbin object

# Rename sequences to match cluster IDs
rep_sequences <- clusters %>%
  filter(record_type %in% c("H", "C")) %>%
  distinct(cluster, sequence)

names(core_haplo) <- paste0("Hap_", rep_sequences$cluster)

# -------------------------------
# 4. Build haplotype object
# -------------------------------
haps <- haplotype(core_haplo)
attr(haps, "names") <- names(core_haplo)

# -------------------------------
# 5. Map all sequences to haplotypes
# -------------------------------
sample_haplo <- clusters %>%
  mutate(haplotype = paste0("Hap_", cluster)) %>%
  select(sequence, haplotype, Population)

# Count haplotype frequencies by population
freq_table <- sample_haplo %>%
  group_by(Population, haplotype) %>%
  summarize(count = n(), samples = paste(sequence, collapse=","), .groups = "drop")

# -------------------------------
# 6. Plot haplotype network
# -------------------------------
net <- haploNet(haps)

# Assign colors to populations
## ## populations
## n_pops <- length(unique(metadata$Population))
## pop_colors <- colorRampPalette(brewer.pal(9, "Set1"))(n_pops)
## names(pop_colors) <- unique(metadata$Population)

## super populations
n_regions <- length(unique(metadata$Population))  # should be 5
region_colors <- brewer.pal(n_regions, "Set1")
names(region_colors) <- unique(metadata$Population)

# Create pies for multi-population clusters
## populations
pies <- sample_haplo %>%
  group_by(haplotype, Population) %>%
  summarize(n = n(), .groups="drop") %>%
  tidyr::pivot_wider(names_from = Population, values_from = n, values_fill = 0) %>%
  tibble::column_to_rownames("haplotype") %>%
  as.matrix()

pies <- pies[, names(region_colors)]

# Plot network
pdf(paste0("hap_network",similarity,"_reg1.pdf"),width=15,height=15)
setHaploNetOptions(pie.colors.function = function(n) region_colors[1:n])
plot(net, size=rep(50,nrow(pies)), pie=pies, show.mutation=FALSE)
legend("topright", legend=names(region_colors), fill=region_colors, bty="n")
dev.off()

## calculate distance of each haplotype to each of the three archaics
a1=arch[rowSums(arch[,10:13]!="./.")==4 & arch[,2] %in% a[,2],]
a1=cbind(a1[,c(1:2,4:5)],do.call(cbind,lapply(a1[,10:13],function(x) t(sapply(x,function(y) strsplit(y,"/")[[1]],USE.NAMES=F)))))

## archaic sequences for position genotyped in all 4 archaics
a1=cbind(a1[,1:2],t(apply(a1,1,function(x) x[3:4][as.numeric(x[5:12])+1])))

## haplotype sequences for positions available in a1
h1=sapply(seqs,function(x) strsplit(x,"")[[1]][a[,2] %in% a1[,2]])

## sequence similarity of archaics with each core haplotype
sapply(1:4,function(y) apply(h1,2,function(x) sum(x==a1[,y*2+1])+sum(x==a1[,y*2+2])))

           [,1] [,2] [,3] [,4]
HG00096_H1 0.08 0.06 0.54 0.06
HG00097_H2 0.92 0.94 0.46 0.94
HG00102_H2 0.48 0.46 0.62 0.46
HG00113_H2 0.08 0.06 0.54 0.06
HG00743_H1 0.36 0.34 0.74 0.34
HG01308_H1 0.28 0.26 0.74 0.26
HG01885_H2 0.16 0.14 0.62 0.14
HG02762_H1 0.32 0.30 0.62 0.30
HG02837_H2 0.56 0.54 0.70 0.54
HG03476_H2 0.16 0.14 0.62 0.14

## numbers of virus-associated alleles in each haplotype
> colSums(match)
HG00096_H1 HG00097_H2 HG00102_H2 HG00113_H2 HG00743_H1 HG01308_H1 HG01885_H2 
         0         64         16          0         12          9          3 
HG02762_H1 HG02837_H2 HG03476_H2 
        11         20          4 

###############################
## second virus with association
## second region
ld=c()
for(i in ukbb.ld[grep("chr17_3",ukbb.ld)]){
    if(file.exists(paste0(i,".rdat"))){
        load(paste0(i,".rdat"))
        ld=rbind(ld,ld.with.lead.aSNP)
    }
}

## GWAS sumstat file
f="EBV_invnorm.bgen.MAF.stats.gz"

## lead aSNP
asnp="17:39893872:C:T"

## second region
hap=r=c(17,39729130,39921232)

b=fread(cmd=paste0("gunzip -dc ",f),data.table=F)

b1=b[b[,2]==r[1] & b[,3]>(r[2]-100000) & b[,3]<(r[3]+120000),]
b2=b1[paste0("chr",b1[,2],":",b1[,3],":",b1[,5],":",b1[,6]) %in% a[,3],]

id=sapply(1:nrow(b1),function(i) c(grep(gsub("chr","",paste0("chr",b1[i,2],":",b1[i,3],":",b1[i,5],":",b1[i,6])),ld[,1]),
                                   grep(gsub("chr","",paste0("chr",b1[i,2],":",b1[i,3],":",b1[i,5],":",b1[i,6])),ld[,2])))

col <- rep("#808080", nrow(b1))
ll <- rep(-1,nrow(b1))
for(i in 1:length(id)){
    if(length(id[[i]]) == 1){
        col[i] <- map_color(ld[id[[i]],3])
        ll[i] <- ld[id[[i]],3]
    }
    if(length(id[[i]]) == 2){
        col[i] <- map_color(mean(ld[id[[i]],3]))
        ll[i] <- mean(ld[id[[i]],3])
    }   
    if(length(id[[i]]) > 2){
        col[i] <- "#800080"
        ll[i] <- 1.5
    }
}

## get YRI frequencies
gen=read.table("snps_only_reg2.txt",as.is=T)

vep=fread("chr17_reg2_vep.in",data.table=F)
sam=fread("samples.txt",data.table=F,head=F)[,1]

###########################
##### region 2
## 1. extract all SNPs in 1,000 Genomes
system("bcftools view -v snps -r chr17:39869651-39931897 CCDG_14151_B01_GRM_WGS_2020-08-05_chr17.filtered.shapeit2-duohmm-phased.vcf.gz | bcftools query -f '%CHROM %POS %REF %ALT[\t%GT]\n'  > snps_only_reg2.txt")

vcfToHaploFasta("snps_only_reg2.txt","1000G_hap_reg2.fasta","samples.txt")

## conda activate vsearch_env

## 3. cluster haplotypes based in sequence similarity
## cluster based on absolute differences
## for n in {0..100}; do
##     vsearch --cluster_fast 1000G_hap_reg2.fasta \
##             --id 0.00 \
##             --maxdiffs $n \
##             --centroids 1000G_core_reg2_hap${n}nt.fasta \
##             --uc clusters_reg2_${n}nt.uc \
##             --threads 4
## done

## 1000G meta samples information
meta <- as.data.frame(kgpe)  # 3,202 samples

fr.yri=apply(gen[,which(sam %in% meta[meta[,7]=="YRI",2])+4],1,function(x) sum(unlist(sapply(x,function(y) strsplit(y,"\\|")))==1)/(sum(sam %in% meta[meta[,7]=="YRI",2])*2))

col1 <- rep("#808080", nrow(b1))
ll1 <- rep(NA,nrow(b1))

for(i in 1:nrow(b1)){
    if(b1[i,3] %in% gen[,2]) if(sum(gen[,2]==b1[i,3] & gen[,4]==b1[i,6])>0) col1[i]=map_color(fr.yri[gen[,2]==b1[i,3] & gen[,4]==b1[i,6]])
    if(b1[i,3] %in% gen[,2]) if(sum(gen[,2]==b1[i,3] & gen[,4]==b1[i,6])>0) ll1[i]=fr.yri[gen[,2]==b1[i,3] & gen[,4]==b1[i,6]]
}

## combine information on GWAS info and (i-iii)
b11=cbind(b1,YRI.freq=ll1,LD=ll,aSNP=paste0("chr",b1[,2],":",b1[,3],":",b1[,5],":",b1[,6]) %in% paste0("chr",b2[,2],":",b2[,3],":",b2[,5],":",b2[,6]))

## use variants in LD
bv=b11[b11[,3] %in% vep[,2],]

## check haplotype network results
##########
## check which haplotype variants are in LD block
## SNPs in 1000 Genomes
a=read.table("snps_only_reg2.txt", header = FALSE,stringsAsFactors=F)

## SNPs in LD block
b=fread("chr17_reg2_vep.in",data.table=F,sep="\t")

## original GWAS summary stats
d=fread(cmd="gunzip -dc EBV_invnorm.bgen.MAF.stats.gz",data.table=F,sep="\t")
d=d[d[,2]==17 & d[,3] %in% b[b[,2] %in% a[,2],2],]

## Neandertal variants
e=fread("aSNPs.haplotypes.v1.tsv",data.table=F)

## SNPs in haplotypes that are in LD block and the haplotype allele
tag=cbind(a[a[,2] %in% b[,2],4],which(a[,2] %in% b[,2]),a[a[,2] %in% b[,2],c(3,2)])
tag=cbind(tag,d[d[,3] %in% tag[,4],])

## get the bases from each haplotype
## using results from 
fa <- readDNAStringSet("1000G_core_reg2_hap54nt.fasta")
seqs <- as.character(fa)

## calculate the number of alleles matching the associated region in GWAS
match=t(sapply(1:nrow(tag),function(i) substring(seqs,as.numeric(tag[i,2]),as.numeric(tag[i,2]))==tag[i,1]))

## calcuatle the number of aSNPs in each haplotype (max 12 possible)
sapply(colnames(match),function(x) sum(a[as.numeric(tag[match[,x],2]),2] %in% e[,2]))

## find haplotypes that carry the lead SNP
table(match[which(as.numeric(tag[,2])==which(a[,2]==d[which.min(as.numeric(d$P_BOLT_LMM)),3])),])


## add each haplotype to bv and indicate which SNPs are part of it
bv=cbind(bv,hap_1=rep(NA,nrow(bv)),hap_2=rep(NA,nrow(bv)),hap_3=rep(NA,nrow(bv)),hap_4=rep(NA,nrow(bv)),hap_5=rep(NA,nrow(bv)),
         hap_6=rep(NA,nrow(bv)),hap_7=rep(NA,nrow(bv)),hap_8=rep(NA,nrow(bv)),hap_9=rep(NA,nrow(bv)),hap_10=rep(NA,nrow(bv)))

bv[bv[,3] %in% tag[,4],20:29]=match

## add archaic genotype information
arch=fread(cmd="grep -v '^##' chr17_reg2_archaic.vcf",data.table=F)
arch=arch[arch[,2] %in% bv[,3],]

bv=cbind(bv,Altai=FALSE,Chagryrskaya=FALSE,Vindija=FALSE,Denisova=FALSE)

bv[bv[,3] %in% arch[,2],30:33]=arch[arch[,2] %in% bv[,3],10:13]!="./."


## haplotype network
meta <- kgpe  # 3,202 samples

similarity <- "54nt"

# -------------------------------
# 1. Load cluster membership from VSEARCH
# -------------------------------
uc <- read_tsv(paste0("clusters_reg2_",similarity,".uc"), col_names = FALSE)

# Keep only relevant record types: H, C, S
clusters <- uc %>%
  filter(X1 %in% c("H", "C", "S")) %>%
  select(X1, X2, X9) %>%
  rename(record_type = X1, cluster = X2, sequence = X9)

# -------------------------------
# 2. Load sample metadata
# -------------------------------
## ## for populations
## metadata <- meta %>%
##   select(Sample = id, Population = pop)
## for super populations
metadata <- meta %>%
  select(Sample = id, Population = reg)
# Columns: Sample | Population

clusters <- clusters %>%
  mutate(Sample = sapply(sequence, function(x) strsplit(x, "_")[[1]][1])) %>%
    left_join(metadata, by = "Sample")

# -------------------------------
# 3. Prepare core haplotype sequences for pegas
# -------------------------------
# Read representative sequences (centroids/core haplotypes)
core_haplo <- read.dna(paste0("1000G_core_reg2_hap",similarity,".fasta"), format="fasta") # DNAbin object

# Rename sequences to match cluster IDs
rep_sequences <- clusters %>%
  filter(record_type %in% c("H", "C")) %>%
  distinct(cluster, sequence)

names(core_haplo) <- paste0("Hap_", rep_sequences$cluster)

# -------------------------------
# 4. Build haplotype object
# -------------------------------
haps <- haplotype(core_haplo)
attr(haps, "names") <- names(core_haplo)

# -------------------------------
# 5. Map all sequences to haplotypes
# -------------------------------
sample_haplo <- clusters %>%
  mutate(haplotype = paste0("Hap_", cluster)) %>%
  select(sequence, haplotype, Population)

# Count haplotype frequencies by population
freq_table <- sample_haplo %>%
  group_by(Population, haplotype) %>%
  summarize(count = n(), samples = paste(sequence, collapse=","), .groups = "drop")

# -------------------------------
# 6. Plot haplotype network
# -------------------------------
net <- haploNet(haps)

# Assign colors to populations
## ## populations
## n_pops <- length(unique(metadata$Population))
## pop_colors <- colorRampPalette(brewer.pal(9, "Set1"))(n_pops)
## names(pop_colors) <- unique(metadata$Population)

## super populations
n_regions <- length(unique(metadata$Population))  # should be 5
region_colors <- brewer.pal(n_regions, "Set1")
names(region_colors) <- unique(metadata$Population)

# Create pies for multi-population clusters
## populations
pies <- sample_haplo %>%
  group_by(haplotype, Population) %>%
  summarize(n = n(), .groups="drop") %>%
  tidyr::pivot_wider(names_from = Population, values_from = n, values_fill = 0) %>%
  tibble::column_to_rownames("haplotype") %>%
  as.matrix()

pies <- pies[, names(region_colors)]

# Plot network
pdf(paste0("hapnetwork",similarity,"_reg2.pdf"),width=15,height=15)
setHaploNetOptions(pie.colors.function = function(n) region_colors[1:n])
plot(net, size=rep(50,nrow(pies)), pie=pies, show.mutation=FALSE)
legend("topright", legend=names(region_colors), fill=region_colors, bty="n")
dev.off()

## calculate distance of each haplotype to each of the three archaics
a1=arch[rowSums(arch[,10:13]!="./.")==4 & arch[,2] %in% a[,2],]
a1=cbind(a1[,c(1:2,4:5)],do.call(cbind,lapply(a1[,10:13],function(x) t(sapply(x,function(y) strsplit(y,"/")[[1]],USE.NAMES=F)))))

## archaic sequences for position genotyped in all 4 archaics
a1=cbind(a1[,1:2],t(apply(a1,1,function(x) x[3:4][as.numeric(x[5:12])+1])))

## haplotype sequences for positions available in a1
h1=sapply(seqs,function(x) strsplit(x,"")[[1]][a[,2] %in% a1[,2]])

## sequence similarity of archaics with each core haplotype
sapply(1:4,function(y) apply(h1,2,function(x) sum(x==a1[,y*2+1])+sum(x==a1[,y*2+2])))/40

           [,1]  [,2] [,3] [,4]
HG00096_H1 0.20 0.175 0.95 0.10
HG00097_H1 0.20 0.175 0.95 0.10
HG00109_H1 0.80 0.825 0.05 0.90
HG00637_H1 0.20 0.175 0.95 0.10
HG01205_H1 0.20 0.175 0.95 0.10
HG01896_H1 0.35 0.325 0.90 0.25
HG03212_H2 0.25 0.225 0.90 0.15
HG03301_H2 0.35 0.325 0.90 0.25
HG03679_H2 0.25 0.225 1.00 0.15
NA20299_H1 0.20 0.175 0.95 0.10
