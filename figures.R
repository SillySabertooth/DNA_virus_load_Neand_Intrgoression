########################################
## script for figure panels associated with study of archaic haplotype and DNA virus load associations

########################################
## Association and selection summary statistics for two candidate haplotypes on chromosome 17 
## first EBV virus association

## GWAS sumstat file
f="EBV_invnorm.bgen.MAF.stats.gz"

## archaic lead SNP
asnp="17:4664269:T:C"

## virus name
virus="EBV"

b=fread(cmd=paste0("gunzip -dc ",f),data.table=F)

## haplotype region
hap=r=c(17,4657614,4721917)

## canclualte LD stats between SNPs in target region
b1=b[b[,2]==r[1] & b[,3]>(4664269-1000000) & b[,3]<(4664269+1000000),]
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

yl=range(-log10(as.numeric(b1[b1[,3]>=(b1[min(which(ll>0.1)),3]-50000) & b1[,3]<=(b1[max(which(ll>0.1)),3]+50000),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")]))[
              is.finite((-log10(as.numeric(b1[b1[,3]>=(b1[min(which(ll>0.1)),3]-50000) & b1[,3]<=(b1[max(which(ll>0.1)),3]+50000),
                                                      ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")]))))])
yl[1]=0


## LD plots
## wide
pdf(paste0(asnp,"_",virus,"_LD.pdf"),width=6,height=6)
plot(b1[order(ll),3],-log10(as.numeric(b1[order(ll),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")])),pch=16,col=col[order(ll)],
     ## xlim=xl,
     ylim=yl,
     xlab=paste0("Chromosome ",hap[1]),ylab="-log10(P)",main=virus)
points(b1[which(col=="#800080"),3],-log10(as.numeric(b1[which(col=="#800080"),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")])),col="#800080",pch=18,cex=1.5)
dev.off()

## narrow
pdf(paste0(asnp,"_",virus,"_LD_narrow.pdf"),width=6,height=6)
plot(b1[order(ll),3],-log10(as.numeric(b1[order(ll),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")])),pch=16,col=col[order(ll)],
     xlim=c(4600000,4750000),
     ylim=yl,
     xlab=paste0("Chromosome ",hap[1]),ylab="-log10(P)",main=virus)
points(b1[which(col=="#800080"),3],-log10(as.numeric(b1[which(col=="#800080"),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")])),col="#800080",pch=18,cex=1.5)
dev.off()


## YRI frequency plots
## frequency of aSNPs and other highly associated SNPs in region 1 in YRI and Africans
system("bcftools view -v snps -r chr17:3664321-5664162 CCDG_14151_B01_GRM_WGS_2020-08-05_chr17.filtered.shapeit2-duohmm-phased.vcf.gz | bcftools query -f '%CHROM %POS %REF %ALT[\t%GT]\n'  > snps_only_reg1.txt")

gen=read.table("snps_only_reg1.txt",as.is=T)

vep=fread("chr17_reg1_vep.in",data.table=F)
sam=fread("samples.txt",data.table=F,head=F)[,1]


## (ii) information on selection peak
## downloaded from AGES database
sel=fread("Scatter-17_4567564_T_C-Pheno(4262).tsv",data.table=F)
rownames(sel)=sel[,1]

## ## liftover coordiantes to match virus GWAS
## ## liftover SNP coordiantes to hg38
## bed=cbind(t(sapply(sel[,1],function(x) strsplit(x,"_")[[1]][c(1,2,2)])),rownames(sel))
## bed[,2]=as.numeric(bed[,2])-1
## bed[,1]=paste0("chr",bed[,1])
## bed=bed[order(as.numeric(bed[,2])),]

## write.table(bed,col.names=F,row.names=F,sep="\t",quote=F,file="chr17_sel_hg19.bed")

## system("liftover -bedPlus=4 chr17_sel_hg19.bed ~/Downloads/hg19ToHg38.over.chain.gz chr17_sel_hg38.bed chr17_sel_hg19.unmapped")

## liftover coordinates (AGES is in hg19)
lo.c=fread("chr17_sel_hg38.bed",data.table=F)
rownames(lo.c)=lo.c[,4]

## add hg38 coordiantes to selection table
sel=cbind(sel,lo.c[sel[,1],3])

## add LD color to selection screen
c1 <- rep("#808080", nrow(sel))
for(i in 1:nrow(sel)){
    c1[i] <- map_color(sel[i,"LD"])
}
c1[sel[,2]=="rs55974786"]="#800080"
sel[sel[,2]=="rs55974786","LD"]=1.5
pch=rep(16,nrow(sel))
pch[sel[,2]=="rs55974786"]=18

## plot selection peaks
pdf(paste0(asnp,"_",virus,"_sel.pdf"),width=6,height=6)
plot(sel[order(sel$LD),ncol(sel)],sel[order(sel$LD),8],col=c1[order(sel$LD)],pch=pch[order(sel$LD)],
     xlim=range(b1[,3]))
dev.off()
pdf(paste0(asnp,"_",virus,"_sel_narrow.pdf"),width=6,height=6)
plot(sel[order(sel$LD),ncol(sel)],sel[order(sel$LD),8],col=c1[order(sel$LD)],pch=pch[order(sel$LD)],
     xlim=c(4600000,4750000))
dev.off()

## plot selection vs GWAS
gwas=cbind(b1,ll,col)
rownames(gwas)=paste0(b1[,2],"_",b1[,3],"_",b1[,5],"_",b1[,6])
s=cbind(sel,c1)
rownames(s)=apply(sel,1,function(x) paste(c(strsplit(x[1],"_")[[1]][c(1,3,4)],x[ncol(sel)])[c(1,4,2,3)],collapse="_"))

com=cbind(gwas[intersect(rownames(s),rownames(gwas)),],s[intersect(rownames(s),rownames(gwas)),])

pch=rep(16,nrow(com))
pch[com[,"RSID"]=="rs55974786"]=18

plot(com$y1[order(com$ll)],-log10(as.numeric(com$P_BOLT_LMM))[order(com$ll)],
     pch=pch[order(com$ll)],col=com$col[order(com$ll)])

pdf(paste0(asnp,"_",virus,"_selvsGWAS.pdf"),width=6,height=6)
plot(-log10(as.numeric(com$P_BOLT_LMM))[order(com$LD)],com$y1[order(com$LD)],
     pch=pch[order(com$ll)],col=com$c1[order(com$LD)])
dev.off()

## trajectories
## downlaoded from AGES
tr=fread("Trajectory-17_4567564_T_C.tsv",data.table=F)

pdf(paste0(asnp,"_",virus,"_reconstructedFrequency.pdf"),width=6,height=6)
plot(tr[,4],tr[,7],type="l",xlim=range(tr[,4])[2:1],ylim=range(unlist(tr[,c(8:9,12:13)])),col="#1f77b4")
polygon(c(tr[,4], rev(tr[,4])), c(tr[,8], rev(tr[,9])), col=adjustcolor("#1f77b4", alpha.f=0.25), border=NA)
lines(tr[,4],tr[,11],col="#ff7f0e")
polygon(c(tr[,4], rev(tr[,4])), c(tr[,12], rev(tr[,13])), col=adjustcolor("#ff7f0e", alpha.f=0.25), border=NA)
dev.off()

pdf(paste0(asnp,"_",virus,"_reconstructedFrequency_reverse.pdf"),width=6,height=6)
plot(tr[,4],1-tr[,7],type="l",xlim=range(tr[,4])[2:1],ylim=range(unlist(1-tr[,c(8:9,12:13)])),col="#1f77b4")
polygon(c(tr[,4], rev(tr[,4])), c(1-tr[,8], rev(1-tr[,9])), col=adjustcolor("#1f77b4", alpha.f=0.25), border=NA)
lines(tr[,4],1-tr[,11],col="#ff7f0e")
polygon(c(tr[,4], rev(tr[,4])), c(1-tr[,12], rev(1-tr[,13])), col=adjustcolor("#ff7f0e", alpha.f=0.25), border=NA)
dev.off()

## frequency distribution in 1,000 Genome Euroasians
## calculaye haplotype frequency of all archaic haplotypes detected in EUR, EAS and SAS 
feu=sapply(unique(a$chr_st_end[a$SupPop=="EUR"]),function(x) a[a$chr_st_end==x & a$SupPop=="EUR","haplo_freq"][1])
fea=sapply(unique(a$chr_st_end[a$SupPop=="EAS"]),function(x) a[a$chr_st_end==x & a$SupPop=="EAS","haplo_freq"][1])
fsa=sapply(unique(a$chr_st_end[a$SupPop=="SAS"]),function(x) a[a$chr_st_end==x & a$SupPop=="SAS","haplo_freq"][1])

library(ggplot2)

df <- data.frame(
  Population = c(rep("EUR",length(feu)),rep("EAS",length(fea)),rep("SAS",length(fsa))),
  Frequency = c(feu,fea,fsa)
)

# Datapoints to highlight (e.g. one per group)
points_df <- data.frame(
  Population = c("EUR", "EAS", "SAS"),
  Frequency = c(0.221169036,0.003418803,0.061564060)
)

pdf(paste0(asnp,"_",virus,"_Frequency1000G.pdf"),width=6,height=6)
ggplot(df, aes(x = Population, y = Frequency, fill = Population)) +
  geom_violin(trim = TRUE,  bw = 0.02,alpha = 0.6, color = NA) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  geom_point(data = points_df, aes(x = Population, y = Frequency),
             color = "red", size = 3) +
  theme_minimal() +
  theme(legend.position = "none") +
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#009E73")) +
  labs(x = "", y = "Value")
dev.off()

#########################################################
## second DNA virus region

library(ggplot2)

## lead aSNP
asnp="17:39893872:C:T"
virus="EBV"

df <- data.frame(
  Population = c(rep("EUR",length(feu)),rep("EAS",length(fea)),rep("SAS",length(fsa))),
  Frequency = c(feu,fea,fsa)
)

# Datapoints to highlight (e.g. one per group)
points_df <- data.frame(
  Population = c("EUR", "EAS", "SAS"),
  Frequency = c(0.03949447,0,0.01830283)
)

pdf(paste0(asnp,"_",virus,"_Frequency1000G.pdf"),width=6,height=6)
ggplot(df, aes(x = Population, y = Frequency, fill = Population)) +
  geom_violin(trim = TRUE,  bw = 0.02,alpha = 0.6, color = NA) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  geom_point(data = points_df, aes(x = Population, y = Frequency),
             color = "red", size = 3) +
  theme_minimal() +
  theme(legend.position = "none") +
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#009E73")) +
  labs(x = "", y = "Value")
dev.off()



## second region
ld=c()
for(i in ukbb.ld[grep("chr17_3",ukbb.ld)]){
    if(file.exists(paste0(i,".rdat"))){
        load(paste0(i,".rdat"))
        ld=rbind(ld,ld.with.lead.aSNP)
    }
}

hap=r=c(17,39729130,39921232)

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

yl=range(-log10(as.numeric(b1[b1[,3]>=(b1[min(which(ll>0.1)),3]-50000) & b1[,3]<=(b1[max(which(ll>0.1)),3]+50000),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")]))[
              is.finite((-log10(as.numeric(b1[b1[,3]>=(b1[min(which(ll>0.1)),3]-50000) & b1[,3]<=(b1[max(which(ll>0.1)),3]+50000),
                                                      ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")]))))])
yl[1]=0

## xl=b1[range(which(ll>0.1)),3]+c(-50000,50000)

## wide Manhattan plots
pdf(paste0(asnp,"_",virus,"_LD.pdf"),width=6,height=6)
plot(b1[order(ll),3],-log10(as.numeric(b1[order(ll),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")])),pch=16,col=col[order(ll)],
     ## xlim=xl,
     ylim=yl,
     xlab=paste0("Chromosome ",hap[1]),ylab="-log10(P)",main=virus)
points(b1[which(col=="#800080"),3],-log10(as.numeric(b1[which(col=="#800080"),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")])),col="#800080",pch=18,cex=1.5)
dev.off()

##############################################################################################
## Supplementary figure with Manhattan plot for all significantly associate archaic haplotypes
## read in GWAS sumstat files for different DNA viruses
bs=lapply(c("EBV_invnorm.bgen.MAF.stats.gz","HHV7_invnorm.bgen.MAF.stats.gz","TTV16_invnorm.bgen.MAF.stats.gz","TTV17_invnorm.bgen.MAF.stats.gz"),
          function(f) fread(cmd=paste0("gunzip -dc ",f),data.table=F))
names(bs)=c("EBV_invnorm.bgen.MAF.stats.gz","HHV7_invnorm.bgen.MAF.stats.gz","TTV16_invnorm.bgen.MAF.stats.gz","TTV17_invnorm.bgen.MAF.stats.gz")

## function to generate annotated Manhattan plots
plotf=function(asnp="",hap,virus,min.ld=1000,ld=ld,pdff=F){
    ld=ld[sort(unique(c(grep(asnp,ld[,1]),grep(asnp,ld[,2])))),]

    ## region: lots of LD - also to stronger associations
    r=hap
    
    b1=b[b[,2]==r[1] & b[,3]>(r[2]-2000000) & b[,3]<(r[3]+2000000),]
    b2=b1[paste0("chr",b1[,2],":",b1[,3],":",b1[,5],":",b1[,6]) %in% a[,3],]
    
    id=mclapply(1:nrow(b1),function(i) c(grep(gsub("chr","",paste0("chr",b1[i,2],":",b1[i,3],":",b1[i,5],":",b1[i,6])),ld[,1]),
                                         grep(gsub("chr","",paste0("chr",b1[i,2],":",b1[i,3],":",b1[i,5],":",b1[i,6])),ld[,2])),
                mc.cores=10)

    col <- rep("#808080", nrow(b1))
    ll <- rep(-1,nrow(b1))
    if(nrow(ld)>min.ld){
        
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
    }

    if(nrow(ld)<=min.ld) col[which(paste0("chr",b1[,2],":",b1[,3],":",b1[,5],":",b1[,6])==asnp)]="#800080"

    if(nrow(ld)>min.ld){
        yl=range(-log10(as.numeric(b1[b1[,3]>=(b1[min(which(ll>0.1)),3]-50000) & b1[,3]<=(b1[max(which(ll>0.1)),3]+50000),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")]))[
                      is.finite((-log10(as.numeric(b1[b1[,3]>=(b1[min(which(ll>0.1)),3]-50000) & b1[,3]<=(b1[max(which(ll>0.1)),3]+50000),
                                                      ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")]))))])
        yl[1]=0
    }

    if(nrow(ld)<=min.ld){
        yl=range(-log10(as.numeric(b1[b1[,3]>(hap[2]-50000) & b1[,3]<hap[3]+50000,ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")]))[
                      is.finite((-log10(as.numeric(b1[b1[,3]>(hap[2]-50000) & b1[,3]<hap[3]+50000,ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")]))))])
        yl[1]=0
    }        
    
    if(min.ld>0) xl=b1[range(which(ll>0.1)),3]+c(-50000,50000) else xl=hap[2:3]+c(-500000,500000)
    
    if(pdff) pdf(paste0(asnp,"_",virus,"_LD.pdf"),width=8,height=8)
    plot(b1[order(ll),3],-log10(as.numeric(b1[order(ll),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")])),pch=16,col=col[order(ll)],
         xlim=xl,
         ylim=yl,
         xlab=paste0("Chromosome ",hap[1]),ylab="-log10(P)",main=paste0(asnp," (",virus,")"))
    points(b1[which(col=="#800080"),3],-log10(as.numeric(b1[which(col=="#800080"),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")])),col="#800080",pch=18,cex=1.5)
    if(pdff) dev.off()
    
    if(pdff) pdf(paste0(asnp,"_",virus,"_aSNPs.pdf"),width=8,height=8)
    plot(b1[,3],-log10(as.numeric(b1[,ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")])),pch=16,col="gray",
         xlim=xl,
         ylim=yl,
         xlab=paste0("Chromosome ",hap[1]),ylab="-log10(P)",main=paste0(asnp," (",virus,")"))
    points(b2[,3],-log10(as.numeric(b2[,ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")])),col="red",pch=16)
    points(b1[which(col=="#800080"),3],-log10(as.numeric(b1[which(col=="#800080"),ifelse("P_BOLT_LMM" %in% colnames(b1),"P_BOLT_LMM","P_BOLT_LMM_INF")])),col="#800080",pch=18,cex=1.5)
    if(pdff) dev.off()
}

## GWAS sumstat file
f="EBV_invnorm.bgen.MAF.stats.gz"

b=fread(cmd=paste0("gunzip -dc ",f),data.table=F)

pdf("FiguresS1.pdf",width=16,height=24)
layout(matrix(1:6,ncol=2,byrow=T))

f="EBV_invnorm.bgen.MAF.stats.gz"

b=bs[[f]]

## 1. chr5:96814490:T:C EBV
plotf(asnp="5:96814490:T:C",c(5,96720669,96877766),"EBV",ld=ld.5)

## 2. chr6:27604700:G:A EBV
plotf(asnp="6:27604700:G:A",c(6,27297456,28324885),"EBV",ld=ld.6)

## 3.6:29555037:G:A
## region: maybe LD to a single stronger associated SNP - not so clear what's going on here
plotf(asnp="6:29555037:G:A",c(6,29308208,29559025),"EBV",ld=ld.6)

## 4. 6:29743233:T:C
## region: looks interesting, but haplotype looks like part of a longer non-archaic haplotype / also a few stronger associated SNP in LD
plotf(asnp="6:29743233:T:C",c(6,29731476,29748973),"EBV",ld=ld.6)

## 5. chr6:29818280:G:T
## region: check this / seems barely any LD values are available for the aSNPs associated here (always 5 or 6 but not more and not among one another)
## r=c(6,29641823,30073259)
plotf(asnp="chr6:29818280:G:T",c(6,29641823,30073259),"EBV",min.ld=0,ld=ld.6)

## 6. 6:31377707:G:A
## region: LD with stronger associated non-aSNPs
plotf(asnp="6:31377707:G:A",c(6,31377707,31457497),"EBV",ld=ld.6)

## 7. 6:32970514:G:C
## region: residual LD to large peaks
plotf(asnp="6:32970514:G:C",c(6,32970514,32985503),"EBV",ld=ld.6)

## 8. 6:32998748:C:G
## region: again, some single non-aSNPs with stronger associations
plotf(asnp="6:32998748:C:G",c(6,32998748,33045534),"EBV",ld=ld.6)

## 9. 6:33094239:T:C
## region: LD to stronger associated non-aSNPs
plotf(asnp="6:33094239:T:C",c(6,33067038,33217801),"EBV",ld=ld.6)

## 10. 6:33637241:G:A
## region: LD to stronger associated non-aSNPs
plotf(asnp="6:33637241:G:A",c(6,33606130,33670120),"EBV",ld=ld.6)

## chr6 associations for other viruses
## HVV7
f="HHV7_invnorm.bgen.MAF.stats.gz"

## b=fread(cmd=paste0("gunzip -dc ",f),data.table=F)

b=bs[[f]]

## 11. chr5:96814490:T:C EBV
plotf(asnp="5:96814490:T:C",c(5,96720669,96877766),"HHV7",ld=ld.5)

## 12. 6:29852036:G:A
## region: lots of LD - also to stronger associations
plotf(asnp="6:29852036:G:A",c(6,29815714,29908412),"HHV7",ld=ld.6)

## 13. 6:31111487:C:T
## region: lots of LD - also to stronger associations
plotf(asnp="6:31111487:C:T",c(6,31077777,31112941),"HHV7",ld=ld.6)

## 14. 6:32950080:A:G
## region: stronger associations in LD but not many
plotf(asnp="6:32950080:A:G",c(6,32950080,32991403),"HHV7",ld=ld.6)

## chr6 associations for other viruses
## TTV16
f="TTV16_invnorm.bgen.MAF.stats.gz"

## b=fread(cmd=paste0("gunzip -dc ",f),data.table=F)

b=bs[[f]]

## 15. 6:29851654:A:G
## region: lots of LD - also to stronger associations
plotf(asnp="6:29851654:A:G",c(6,29815714,29908412),"TTV16",ld=ld.6)

## chr6 associations for other viruses
## TTV17
f="TTV17_invnorm.bgen.MAF.stats.gz"

## b=fread(cmd=paste0("gunzip -dc ",f),data.table=F)

b=bs[[f]]

## 16. 6:29851654:A:G
## region: lots of LD - also to stronger associations
plotf(asnp="6:29851654:A:G",c(6,29815714,29908412),"TTV17",ld=ld.6)

dev.off()
