####gsea gender####
HG_U133A<-read.table("./HG_U133A.chip", sep = "\t", comment.char = "", quote = "", stringsAsFactors = FALSE,fill = TRUE, header = T)

library(DESeq2)
library(tidyverse)
library(msigdbr)
library(tibble)
library(fgsea)
# genest
chrx<-"BMP15	TEX13B	AVPR2	GPR50	RP2	PAK3	TCTE1L	ARD1	ARHGEF9	IRAK1	TMG3	DXS9928E	FLJ22965	GPC4	ED1	SH3BGRL	HADH2	NGFRAP1	ARHGAP6	C1GALT2	VGLL1	FAM3C	ATP6AP1	ACATE2	ITGB1BP2	ARHGAP4	TMSNB	PJA1	GATA1	SMCX	DNASE1L1	HMGB3	EIF2S3	GLRA2	PCSK1N	PPEF1	ASMT	P2RY4	PCTK1	ZNF183	Z39IG	IL9R	PDK3	CUL4B	SLC10A3	MYST2	EGFL6	INHBC	IKBKG	TNMD	GPR143	MST4	FMR1	AMOT	G6PD	LDOC1	FLJ12687	MSN	MECP2	GABRA3	ZNF185	RAB7	USP9X	PAI-RBP1	L1CAM	PGK1	CYLC1	MPP1	MAGEC1	KCTD9	CA5B	TLR8	PIR	SAGE	IL13RA2	RAB33A	PRRG1	BMX	AGTR2	GABRQ	UREB1	GAGED2	GRIA3	DUSP9	API5	KLHL4	POLA	TAZ	JM5	IDS	H105E3	SMPX	MAGEC3	POU3F4	TOMM20	TBL1X	NR3C1	MTMR1	SLC25A5	MSL3L1	GJB1	FLJ14084	MAGEA5	TM4SF6	DT1P1A10	DSIPI	UTX	PLP1	CXorf12	MID1	PLS3	SSR4	DRP2	CSTF2	ASMTL	RAP2C	PHKA1	ALAS2	ZNF75	ACE2	H2AFB	SPANXC	CXorf9	DUSP21	HYPM	MAGEA9	TEX11	PDHA1	FACL4	USP11	FHL1	AMELX	HDGF	ARR3	THOC2	I-4	CXorf6	APEX2	PNMA3	CD99	LOC51270	EIF1A	FLJ12969	GPM6B	FOXP3	CLCN5	ARAF1	STK24	ZNF261	KAL1	SEDL	MAGEA3	EMD	SSX4	NYX	SERPINA7	BGN	MAGEH1	AP1S2	FLJ12649	TAF7L	RPL39	DJ473B4	CDX4	GASP	SSX2	CXCR3	MORF4L2	HOM-TES-85	CNK2	BEX1	CHST7	PFC	GSPT2	STAG2	JM1	ZFX	GK	MCTS1	ARSE	RPL36A	CXX1	SRPUL	RPL10	PCYT1B	FGF13	DLG3	OPN1LW	TIMM8A	WDR13	RPS6KA3	CASK	PCDH11X	ASB9	DMD	UBE2N	RNF12	FLJ20716	MBTPS2	LOC286526	DKC1	OCRL	DIAPH2	HSPB1	ZNF41	C6.1A	PR48	KIAA1280	DKFZP564B147	KCND1	CXorf2	NLGN4	SDCCAG16	MAOA	PRPS2	RNF127	GAGE4	MGC4825	CETN2	LAMP2	ZNF-kaiso	UPF3B	KIAA1111	EFNB1	MAGEB4	NAP1L2	ARHGEF6	MAGEB2	HNRPD	COL4A5	DXS9879E	EBP	CYBB	CLCN4	APXL	GYG2	IRS4	AR	SRPX	NR0B1	RENBP	F8A	CTAG2	TRO	ALEX2	RPS6KA6	SDCCAG33	PLAC1	TM4SF10	FLNA	PLXN3	RPS26	ATP7A	HTR2C	NRF	FAM11A	TMLHE	HTATSF1	SOX3	MDS031	TAF1	OFD1	GPC3	PSMD10	XEDAR	HCCS	PIM2	MAGEA10	CLIC2	XPNPEP2	HT011	CHM	SYP	HCA127	RPS4X	SLC9A6	STRAIT11499	HCFC1	ATP6AP2	MAGEA12	IL1RAPL2	PIGA	CDC40	HDAC6	CRSP2	DKFZp686L20145	SLC35A2	IL2RG	P17.3	FLJ10178	SLC25A14	UBL4	RRAGB	GPR23	UBE2E3	SH2D1A	CDR1	OGT	LOC340562	PRPS1	DKFZp564I1922	GPR64	GAGE1	RAB9A	PQBP1	PPN	NXF2	TNRC11	NOX1	NXT2	SCML1	SLC6A8	FIGF	UBE2A	CALB3	TTC3	ARSD	PLP2	PFKFB1	JM4	STS	my048	MID2	FLJ23018	RBBP7	RPGR	RPL9	SMC1L1	IL13RA1	DXS1283E	COVA1	PGRMC1	DDX3X	PRKX	SPIN2	F9	IGSF1	MAGEA4	AKAP4	AMMECR1	FLJ10097	KLF8	SLC25A6	FLJ20207	MGC39900	TLR7	HEPH	MAGEE1	NRLN1	PHEX	XK	FLJ20811	BCAP31	RGN	RBMX	SEPT6	BTK	PIN4	ZNF6	PLXNB3	TRPC5	SLC16A2	FMR2	SMT3H2	EEF1B2	ELK1	KIF4A	MAGEA1	UBE1	PHKA2	IDH3G	ATP2B3	LOC91966	ABCB7	MTMR8	SYBL1	FSHPRH1	TIMP1	GLA	FLJ20105	FLJ20298	VBP1	IL1RAPL1	MAGEA8	GUCY2F	SSX3	ABCD1	SPANXA1	TEX13A	TED	ATRX	COL4A6	MAGEA2	UXT	TAF9L	TDGF1	TM4SF2	MCF2	RBM10	GRPR	MGC21416	NONO	SSX1	LAMR1	FLJ14103	SSX5	MAGEA6	U2AF1L2	YDD19	BIRC4	TRAG3	FLJ10613	KIAA0522	CITED1	STK23	OTC	WAS	RS1	COX7B	FLJ22679	ELF4	REPS2	FLJ12525	ST13	RAB40A	DCX	BCOR	NXF3	ARSF	PCDH11Y	KCNE1L	GAGEC1	FTSJ1	GDI1	RAI2	TIMM17B	FLJ11362	MBNL3	FLJ21174	VCX-2r	TREX2	TFE3	UNQ8193	NDP	PRDX4	DKFZp564K142	SAT	HPRT1	FLJ22843	NAP1L3	MTM1	MLLT7	PHF16	CAPN6	MGC26706	MTCP1	FLJ20130	FAM3A	ALTE	SMARCA1	CXorf1	ZXDB	ALEX1	MAGEB1	MAGED2	HNRPH2	SRD5A1	GAGEB1	TKTL1	IGBP1	ZCWCC2	NLGN3	CACNA1F	T54	CTAG1	GLUD2	CTPS2	ITM2A	PDCD8	LMO6	CXorf15	ALEX3	RNF128	MAGEB3	NSBP1"
nkt<-"IL2	TGFB2	CCR3	IL4	CSF2	CCR2	CXCR3	IFNGR2	IL4R	IFNGR1	IL12B	IFNG	CCL4	IL12RB1	IL5	IL12RB2	IL12A	CXCR4	CD4	TGFB3	CCR7	CCR4	TNFSF5	CCR5	CCR1	TGFB1	CD28	IL18R1	CCL3"
vitcb<-"COL4A3	SLC2A1	COL4A1	SLC2A3	COL4A5	COL4A6	COL4A2	SLC23A2	SLC23A1	COL4A4	P4HB"

chrx_E <- "ARSH
CXorf28
PRKX
HDHD1
STS
PNPLA4
FAM9C
ACE2
CA5BP1
ZRSR2
S100G
SYAP1
TXLNG
EIF1AX
EIF2S3
ZFX
VENTXP1
LOC347411
CXorf38
DDX3X
FUNDC1
UBA1
INE1
JPX
TAF7L
NXF5
ZCCHC16
GPR112
VGLL1"
chrx_mostlyE <- "GYG2
ARSD
MXRA5
NLGN4X
KAL1
TCEANC
RAB9A
TRAPPC2
OFD1
GPM6B
GEMIN8
CA5B
AP1S2
CTPS2
RBBP7
USP9X
KDM6A
CDK16
KDM5C
IQSEC2
SMC1A
RPS4X
NAP1L3
AK026512
HTR2C
L1CAM"

chrx <- unlist(strsplit(chrx, "\t"))
nkt <- unlist(strsplit(nkt, "\t"))
vitcb <- unlist(strsplit(vitcb, "\t"))
chrx_E <- unlist(strsplit(chrx_E, "\n"))
chrx_E_and_mostlyE <- c(unlist(strsplit(chrx_E, "\n")),unlist(strsplit(chrx_mostlyE, "\n")))
geneset <- list(
  nkt_pathway = nkt,
  vitcb_pathway = vitcb,
  chrx_pathway = chrx,
  chrx_E_pathway = chrx_E,
  chrx_E_and_mostlyE_pathway = chrx_E_and_mostlyE
)


geneset_chip <- list(
  nkt_pathway = HG_U133A$Probe.Set.ID[chipmatch(geneset[[1]])],
  vitcb_pathway = HG_U133A$Probe.Set.ID[chipmatch(geneset[[2]])],
  chrx_pathway = HG_U133A$Probe.Set.ID[chipmatch(geneset[[3]])],
  chrx_E_pathway = HG_U133A$Probe.Set.ID[chipmatch(geneset[[4]])],
  chrx_E_and_mostlyE_pathway = HG_U133A$Probe.Set.ID[chipmatch(geneset[[5]])]
)

#counts
gene_counts<-readLines( "./Gender_hgu133a.gct.txt")
gene_counts_head <- gene_counts[c(1:3)]
gene_counts <- gene_counts[c(-1,-2,-3)]

genenum<-length(gene_counts)
samplename<-unlist(strsplit(gene_counts_head[3], "\\t"))[c(-1,-2)]
counts_chip <- matrix(0, nrow = genenum, ncol = length(samplename))
gene.name <- c()
for (i in 1:genenum) {
  gene.name[i]<-unlist(strsplit(gene_counts[[i]], "\\t"))[1]
  counts_chip[i,] <- as.numeric(unlist(strsplit(gene_counts[[i]], "\\t"))[c(-1,-2)])
}
colnames(counts_chip) <- samplename
rownames(counts_chip) <- gene.name
#group
conditions = data.frame(sample=samplename,
                        group=factor(unlist(strsplit(readLines("./Gender.cls.txt")[[3]]," ")),
                                     levels = c("m","f"))) %>%
  column_to_rownames("sample")

datacounts <- counts_chip
group <- conditions
datasetname <- "gsea"


# not norm
igsea_cor_notlog_chip_notnorm <- pluscode.igsea.geneset(datacounts, group, geneset_chip ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no")


datasetdata <- merge(igsea_cor_notlog_chip_notnorm$igsea_neg, igsea_cor_notlog_chip_notnorm$igsea_pos, by = c( "GS"))
index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result
pos_result


datacounts
group
geneset <- geneset_chip
wd = getwd()
datasetname
sigma.correction="GeneCluster"
method = "twoweight"  #"oneweight" "noweight"
datatype="no"

max(datacounts)
min(datacounts)
# datacounts <- dataclean(datacounts,group)
if(datatype=="norm&log"){
  
  head(datacounts)
  datacounts<-norm.rnaseq(datacounts)
  head(datacounts)
}else if(datatype=="log"){
  datacounts<-log2(datacounts+1)
}else if(datatype=="norm"){
  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
}else if(datatype=="no"){
  
}else{
  warning("datatype should be norm&log or log or no")
}

datacounts<-drop_gene(datacounts)


gene.labels <- rownames(datacounts)
datacounts <- as.matrix(datacounts)


class.v<-numeric()
for (i in 1:length(group$group)) {
  if(group$group[i]==group$group[1])
    class.v[i]<-0
  else
    class.v[i]<-1
}

if(levels(group$group)[1]==group$group[1]){
  reverse.sign <- TRUE
}else{
  reverse.sign <- FALSE
}

geneset <- lapply(geneset, unique)
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)


datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")

gseaplot(igsea_result,1) 


#### c1 and c2  on counts #####
#counts
gene_counts<-readLines( "./Gender_collapsed_symbols.gct.txt")
gene_counts_head <- gene_counts[c(1:3)]
gene_counts <- gene_counts[c(-1,-2,-3)]

genenum<-length(gene_counts)
samplename<-unlist(strsplit(gene_counts_head[3], "\\t"))[c(-1,-2)]
counts <- matrix(0, nrow = genenum, ncol = length(samplename))
gene.name <- c()
for (i in 1:genenum) {
  gene.name[i]<-unlist(strsplit(gene_counts[[i]], "\\t"))[1]
  counts[i,] <- as.numeric(unlist(strsplit(gene_counts[[i]], "\\t"))[c(-1,-2)])
}
colnames(counts) <- samplename
rownames(counts) <- gene.name
#group
conditions = data.frame(sample=samplename,
                        group=factor(unlist(strsplit(readLines("./Gender.cls.txt")[[3]]," ")),
                                     levels = c("m","f"))) %>%
  column_to_rownames("sample")


datacounts <- counts
group <- conditions
datasetname <- "gsea"

temp <- readLines("./c1.symbols.gmt.txt")
temp_list <- lapply(temp, function(x) {
  unlist(strsplit(as.character(x), "\t"))
})
geneset_name <- unlist(lapply(temp_list, function(x) x[1]))
temp_list <- lapply(temp_list, function(x) x[-c(1, 2)])
names(temp_list) <- geneset_name

geneset <- temp_list
# not norm

igsea_cor_notlog_notnorm <- pluscode.igsea.geneset(datacounts, group, geneset ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no")

igsea_cor_notlog_notnorm
datasetdata <- merge(igsea_cor_notlog_notnorm$igsea_neg, igsea_cor_notlog_notnorm$igsea_pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)


temp <- readLines("./c2.symbols.gmt.txt")
temp_list <- lapply(temp, function(x) {
  unlist(strsplit(as.character(x), "\t"))
})
geneset_name <- unlist(lapply(temp_list, function(x) x[1]))
temp_list <- lapply(temp_list, function(x) x[-c(1, 2)])
names(temp_list) <- geneset_name

geneset <- temp_list
# not norm
igsea_cor_notlog_notnorm <- pluscode.igsea.geneset(datacounts, group, geneset ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no")

igsea_cor_notlog_notnorm
datasetdata <- merge(igsea_cor_notlog_notnorm$igsea_neg, igsea_cor_notlog_notnorm$igsea_pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)


####gsea p53####
gene_counts<-readLines( "./P53_collapsed_symbols.gct.txt")
gene_counts_head <- gene_counts[c(1:3)]
gene_counts <- gene_counts[c(-1,-2,-3)]

genenum<-length(gene_counts)
samplename<-unlist(strsplit(gene_counts_head[3], "\\t"))[c(-1,-2)]
counts <- matrix(0, nrow = genenum, ncol = length(samplename))
gene.name <- c()
for (i in 1:genenum) {
  gene.name[i]<-unlist(strsplit(gene_counts[[i]], "\\t"))[1]
  counts[i,] <- as.numeric(unlist(strsplit(gene_counts[[i]], "\\t"))[c(-1,-2)])
}
colnames(counts) <- samplename
rownames(counts) <- gene.name


conditions = data.frame(sample=samplename,
                        group=factor(unlist(strsplit(readLines("./P53.cls.txt")[[3]]," ")),
                                     levels = c("MUT","WT"))) %>%
  column_to_rownames("sample")

temp <- readLines("./c2.symbols.gmt.txt")
temp_list <- lapply(temp, function(x) {
  unlist(strsplit(as.character(x), "\t"))
})
geneset_name <- unlist(lapply(temp_list, function(x) x[1]))
temp_list <- lapply(temp_list, function(x) x[-c(1, 2)])
names(temp_list) <- geneset_name

geneset <- temp_list

datacounts <- counts
group <- conditions
datasetname <- "gsea"
igsea_cor_notlog_notnorm <- pluscode.igsea.geneset(datacounts, group, geneset ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no")

igsea_cor_notlog_notnorm
datasetdata <- merge(igsea_cor_notlog_notnorm$igsea_neg, igsea_cor_notlog_notnorm$igsea_pos, by = c( "GS"))
index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)


####gsea leukemia####
gene_counts<-readLines( "./Leukemia_collapsed_symbols.gct.txt")
gene_counts_head <- gene_counts[c(1:3)]
gene_counts <- gene_counts[c(-1,-2,-3)]

genenum<-length(gene_counts)
samplename<-unlist(strsplit(gene_counts_head[3], "\\t"))[c(-1,-2)]
counts <- matrix(0, nrow = genenum, ncol = length(samplename))
gene.name <- c()
for (i in 1:genenum) {
  gene.name[i]<-unlist(strsplit(gene_counts[[i]], "\\t"))[1]
  counts[i,] <- as.numeric(unlist(strsplit(gene_counts[[i]], "\\t"))[c(-1,-2)])
}
colnames(counts) <- samplename
rownames(counts) <- gene.name


conditions = data.frame(sample=samplename,
                        group=factor(unlist(strsplit(readLines("./Leukemia.cls.txt")[[3]]," ")),
                                     levels = c("AML","ALL"))) %>%
  column_to_rownames("sample")

temp <- readLines("./c1.symbols.gmt.txt")
temp_list <- lapply(temp, function(x) {
  unlist(strsplit(as.character(x), "\t"))
})
geneset_name <- unlist(lapply(temp_list, function(x) x[1]))
temp_list <- lapply(temp_list, function(x) x[-c(1, 2)])
names(temp_list) <- geneset_name

geneset <- temp_list

datacounts <- counts
group <- conditions
datasetname <- "gsea"

igsea_cor_notlog_notnorm <- pluscode.igsea.geneset(datacounts, group, geneset ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no")

igsea_cor_notlog_notnorm
datasetdata <- merge(igsea_cor_notlog_notnorm$igsea_neg, igsea_cor_notlog_notnorm$igsea_pos, by = c( "GS"))
index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)

####GSE1297#### 
library(dplyr)
library(tibble)
library(oligo)
library(affy)
# significant
celFiles <- list.celfiles("./identifying/GSE1297_RAW", full.names = TRUE)
Data <- read.celfiles(celFiles)
eset.rma <- oligo::rma(Data)
exp.rma <- exprs(eset.rma)
exp.rma <- cbind(rownames(exp.rma),exp.rma)
counts <- as.data.frame(exp.rma)

# 96
annot_file <- "./identifying/GPL96.annot"
lines <- readLines(annot_file)
start_line <- which(lines == "!platform_table_begin")
if (length(start_line) > 0) {
  data_lines <- lines[(start_line + 1):(length(lines)-1)]
  annot_data <- read.delim(text = paste(data_lines, collapse = "\n"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  head(annot_data)
} else {
  stop("not finding '!platform_table_begin' ")
}

annot <- annot_data
annot$Gene.symbol <-  sapply(strsplit(annot$Gene.symbol, "///"), `[`, 1)

# counts <- transform(counts, V1 = annot$Gene.symbol[match(V1, annot$ID)])

counts$gene <- annot$Gene.symbol[match(counts$V1, annot$ID)]

counts <- counts[!is.na(counts$gene),]
counts <- counts[!duplicated(counts$gene),] 
rownames(counts) <- counts$gene
counts <- counts[,-ncol(counts)] 
counts <- counts[,-1]

sample_titles <- c("Severe 701", "Incipient 715", "Incipient 720", "Severe 723", "Severe 807", 
                   "Severe 819", "Moderate 826", "Moderate 832", "Moderate 856", "Severe 867", 
                   "Severe 872", "Moderate 965", "Control 976", "Incipient 994", "Control 1003", 
                   "Control 1008", "Control 1012", "Control 1015", "Control 1018", "Incipient 1019", 
                   "Moderate 1020", "Moderate 1025", "Incipient 1029", "Control 1030", 
                   "Moderate 1031", "Incipient 1034", "Severe 1036", "Moderate 1037", 
                   "Control 1039", "Control 1040", "Incipient 1043")
conditions = data.frame(sample=colnames(counts),
                        group=factor(ifelse(colnames(counts) %in% colnames(counts)[which(sapply(strsplit(sample_titles, " "), `[`, 1) !="Control")],"experiment","control"),
                                     levels = c("control","experiment"))) %>%
  column_to_rownames("sample")
group <- conditions
datacounts <- counts

rownames_original <- rownames(datacounts)
colnames_original <- colnames(datacounts)

datacounts_numeric <- as.data.frame(lapply(datacounts, as.numeric))

# datacounts_transformed <- 2^datacounts_numeric
datacounts_transformed <- datacounts_numeric

rownames(datacounts_transformed) <- rownames_original
colnames(datacounts_transformed) <- colnames_original

str(datacounts_transformed)
datacounts <- datacounts_transformed



kegg <- readRDS(file = "./identifying/kegg_geneset.rds")
geneset <- kegg$kegg_geneset


datacounts
group
datasetname <- "igsea"
sigma.correction="GeneCluster"
method = "twoweight"  #"oneweight" "noweight" "twoweight"
datatype="no"

max(datacounts)
min(datacounts)
# datacounts <- dataclean(datacounts,group)
if(datatype=="norm&log"){
  
  head(datacounts)
  datacounts<-norm.rnaseq(datacounts)
  head(datacounts)
}else if(datatype=="log"){
  datacounts<-log2(datacounts+1)
}else if(datatype=="norm"){
  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
}else if(datatype=="no"){
  
}else{
  warning("datatype should be norm&log or log or no")
}

datacounts<-drop_gene(datacounts)


gene.labels <- rownames(datacounts)
datacounts <- as.matrix(datacounts)


class.v<-numeric()
for (i in 1:length(group$group)) {
  if(group$group[i]==group$group[1])
    class.v[i]<-0
  else
    class.v[i]<-1
}

if(levels(group$group)[1]==group$group[1]){
  reverse.sign <- TRUE
}else{
  reverse.sign <- FALSE
}

geneset <- lapply(geneset, unique)
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

# method = "oneweight"
# igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
#                                 method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)
# datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))
# 
# method = "noweight"
# igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
#                            method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)
# datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))


#limma
design <- model.matrix(~0+factor(group$group))
colnames(design)=levels(factor(group$group))
rownames(design)=rownames(group)
fit <- lmFit(datacounts,design)
contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)
gsva_result <- topTable(fit2, n=Inf)

nrDEG = na.omit(gsva_result)
head(nrDEG)
alldiff <- nrDEG[order(nrDEG$logFC,decreasing = T),]
ranks <- alldiff$t
names(ranks) <- rownames(alldiff)

igsea_result<- iGSEA_rank(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                          method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign,rank = ranks)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

method = "oneweight"
igsea_result<- iGSEA_rank(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                          method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign,rank = ranks)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))


method = "noweight"
igsea_result<- iGSEA_rank(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                          method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign,rank = ranks)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

common_names <- intersect(names(igsea_result$cor), rownames(nrDEG))
snr_vals <- igsea_result$cor[common_names]
logfc_vals <- (nrDEG[common_names,])$logFC
stat_vals <- (nrDEG[common_names,])$t

df <- data.frame(stat = stat_vals, logFC = logfc_vals, SNR = snr_vals)

df_long <- data.table::melt(df)
ggplot(df_long, aes(x = value, fill = variable)) +
  geom_density(alpha = 0.6) +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )

library(corrplot)
cor_result <- cor(df, method = "spearman")

corrplot(cor_result,
         method = "color",
         type = "upper",
         tl.col = "black",
         addCoef.col = "black")




index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname,nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname,nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")

gseaplot(igsea_result, "Alzheimer disease")


a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)
a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
a_plot <- a[1:15,]

ggplot(a_plot, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "Gene Set Enrichment Analysis") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )


library(DESeq2)
library(ggplot2)


pcaData <- plotPCA(rld, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))

ggplot(pcaData, aes(PC1, PC2, color=condition)) +
  geom_point(size=3) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_bw()





####GSE6956####
# not significant
celFiles <- list.celfiles("./identifying/GSE6956_RAW", full.names = TRUE)
Data <- read.celfiles(celFiles)
eset.rma <- oligo::rma(Data)
exp.rma <- exprs(eset.rma)
exp.rma <- cbind(rownames(exp.rma),exp.rma)
counts <- as.data.frame(exp.rma)

# 571
annot_file <- "./identifying/GPL571.annot"
lines <- readLines(annot_file)
start_line <- which(lines == "!platform_table_begin")
if (length(start_line) > 0) {
  data_lines <- lines[(start_line + 1):(length(lines)-1)]
  annot_data <- read.delim(text = paste(data_lines, collapse = "\n"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  head(annot_data)
} else {
  stop("not finding '!platform_table_begin' ")
}


annot <- annot_data
annot$Gene.symbol <-  sapply(strsplit(annot$Gene.symbol, "///"), `[`, 1)

# counts <- transform(counts, V1 = annot$Gene.symbol[match(V1, annot$ID)])

counts$gene <- annot$Gene.symbol[match(counts$V1, annot$ID)]

counts <- counts[!is.na(counts$gene),]
counts <- counts[!duplicated(counts$gene),] 
rownames(counts) <- counts$gene
counts <- counts[,-ncol(counts)] 
counts <- counts[,-1]

library(GEOquery)


gse <- getGEO("GSE6956", GSEMatrix = TRUE)


pheno_data <- pData(gse[[1]])
head(pheno_data)
sample_titles <- pheno_data$source_name_ch1
sample_name <- rownames(pheno_data)

group <- ifelse(grepl("Normal", sample_titles, ignore.case = TRUE), "control", "experiment")

conditions <- data.frame(sample = sample_name,
                         group = factor(group, levels = c("control", "experiment"))) %>%
  tibble::column_to_rownames("sample")


group <- conditions
datacounts <- counts

rownames_original <- rownames(datacounts)
colnames_original <- colnames(datacounts)

datacounts_numeric <- as.data.frame(lapply(datacounts, as.numeric))

# datacounts_transformed <- 2^datacounts_numeric
datacounts_transformed <- datacounts_numeric

rownames(datacounts_transformed) <- rownames_original
colnames(datacounts_transformed) <- colnames_original

str(datacounts_transformed)
datacounts <- datacounts_transformed



kegg <- readRDS(file = "./identifying/kegg_geneset.rds")
geneset <- kegg$kegg_geneset


datacounts
group
datasetname <- "igsea"
sigma.correction="GeneCluster"
method = "twoweight"  #"oneweight" "noweight" "twoweight"
datatype="no"

max(datacounts)
min(datacounts)
# datacounts <- dataclean(datacounts,group)
if(datatype=="norm&log"){
  
  head(datacounts)
  datacounts<-norm.rnaseq(datacounts)
  head(datacounts)
}else if(datatype=="log"){
  datacounts<-log2(datacounts+1)
}else if(datatype=="norm"){
  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
}else if(datatype=="no"){
  
}else{
  warning("datatype should be norm&log or log or no")
}

datacounts<-drop_gene(datacounts)


gene.labels <- rownames(datacounts)
datacounts <- as.matrix(datacounts)


class.v<-numeric()
for (i in 1:length(group$group)) {
  if(group$group[i]==group$group[1])
    class.v[i]<-0
  else
    class.v[i]<-1
}

if(levels(group$group)[1]==group$group[1]){
  reverse.sign <- TRUE
}else{
  reverse.sign <- FALSE
}

geneset <- lapply(geneset, unique)
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)

method = "oneweight"
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

method = "noweight"
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname,nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname,nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")


gseaplot(igsea_result, "Prostate cancer")



a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)
a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
a_plot <- a[1:15,]

ggplot(a_plot, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "Gene Set Enrichment Analysis") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )




####GSE9476####
celFiles <- list.celfiles("./identifying/GSE9476_RAW", full.names = TRUE)
Data <- read.celfiles(celFiles)
eset.rma <- oligo::rma(Data)
exp.rma <- exprs(eset.rma)
exp.rma <- cbind(rownames(exp.rma),exp.rma)
counts <- as.data.frame(exp.rma)

# 96
annot_file <- "./GPL96.annot"
lines <- readLines(annot_file)
start_line <- which(lines == "!platform_table_begin")
if (length(start_line) > 0) {
  data_lines <- lines[(start_line + 1):(length(lines)-1)]
  annot_data <- read.delim(text = paste(data_lines, collapse = "\n"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  head(annot_data)
} else {
  stop("not finding '!platform_table_begin' ")
}


annot <- annot_data
annot$Gene.symbol <-  sapply(strsplit(annot$Gene.symbol, "///"), `[`, 1)

# counts <- transform(counts, V1 = annot$Gene.symbol[match(V1, annot$ID)])

counts$gene <- annot$Gene.symbol[match(counts$V1, annot$ID)]

counts <- counts[!is.na(counts$gene),]
counts <- counts[!duplicated(counts$gene),] 
rownames(counts) <- counts$gene
counts <- counts[,-ncol(counts)] 
counts <- counts[,-1]

library(GEOquery)


gse <- getGEO("GSE9476", GSEMatrix = TRUE)


pheno_data <- pData(gse[[1]])
head(pheno_data)
sample_titles <- pheno_data$source_name_ch1
sample_name <- rownames(pheno_data)

group <- ifelse(grepl("Leukemia", sample_titles, ignore.case = TRUE), "experiment", "control")

conditions <- data.frame(sample = sample_name,
                         group = factor(group, levels = c("control", "experiment"))) %>%
  tibble::column_to_rownames("sample")


group <- conditions
datacounts <- counts

rownames_original <- rownames(datacounts)
colnames_original <- colnames(datacounts)

datacounts_numeric <- as.data.frame(lapply(datacounts, as.numeric))

# datacounts_transformed <- 2^datacounts_numeric
datacounts_transformed <- datacounts_numeric

rownames(datacounts_transformed) <- rownames_original
colnames(datacounts_transformed) <- colnames_original

str(datacounts_transformed)
datacounts <- datacounts_transformed



kegg <- readRDS(file = "./identifying/kegg_geneset.rds")
geneset <- kegg$kegg_geneset
gsea_notlog_chip_notnorm <- pluscode.gsea.geneset(datacounts, group, geneset, wd = getwd(), datasetname, sigma.correction="GeneCluster",datatype="no",weighted.score.type = 1)

datacounts
group
datasetname <- "igsea"
sigma.correction="GeneCluster"
method = "twoweight"  #"oneweight" "noweight" "twoweight"
datatype="no"

max(datacounts)
min(datacounts)
# datacounts <- dataclean(datacounts,group)
if(datatype=="norm&log"){
  
  head(datacounts)
  datacounts<-norm.rnaseq(datacounts)
  head(datacounts)
}else if(datatype=="log"){
  datacounts<-log2(datacounts+1)
}else if(datatype=="norm"){
  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
}else if(datatype=="no"){
  
}else{
  warning("datatype should be norm&log or log or no")
}

datacounts<-drop_gene(datacounts)

gene.labels <- rownames(datacounts)
datacounts <- as.matrix(datacounts)

class.v<-numeric()
for (i in 1:length(group$group)) {
  if(group$group[i]==group$group[1])
    class.v[i]<-0
  else
    class.v[i]<-1
}

if(levels(group$group)[1]==group$group[1]){
  reverse.sign <- TRUE
}else{
  reverse.sign <- FALSE
}

geneset <- lapply(geneset, unique)
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)
###limma###
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

method = "oneweight"
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))


method = "noweight"
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))


#limma
design <- model.matrix(~0+factor(group$group))
colnames(design)=levels(factor(group$group))
rownames(design)=rownames(group)
fit <- lmFit(datacounts,design)
contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)
gsva_result <- topTable(fit2, n=Inf)

nrDEG = na.omit(gsva_result)
head(nrDEG)
alldiff <- nrDEG[order(nrDEG$logFC,decreasing = T),]
ranks <- alldiff$t
names(ranks) <- rownames(alldiff)

igsea_result<- iGSEA_rank(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                          method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign,rank = ranks)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

method = "oneweight"
igsea_result<- iGSEA_rank(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                          method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign,rank = ranks)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))


method = "noweight"
igsea_result<- iGSEA_rank(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                          method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign,rank = ranks)
datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))


common_names <- intersect(names(igsea_result$cor), rownames(nrDEG))
snr_vals <- igsea_result$cor[common_names]
logfc_vals <- (nrDEG[common_names,])$logFC
stat_vals <- (nrDEG[common_names,])$t

df <- data.frame(stat = stat_vals, logFC = logfc_vals, SNR = snr_vals)


df_long <- data.table::melt(df)
ggplot(df_long, aes(x = value, fill = variable)) +
  geom_density(alpha = 0.6) +
  facet_wrap(~ variable, scales = "free") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )

library(corrplot)
cor_result <- cor(df, method = "spearman")


corrplot(cor_result,
         method = "color",
         type = "upper",
         tl.col = "black",
         addCoef.col = "black")


index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname,nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname,nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")


gseaplot(igsea_result, "Acute myeloid leukemia")



a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)
a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
a_plot <- a[1:15,]


ggplot(a_plot, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "Gene Set Enrichment Analysis") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )


####GSE1297 6956 9476#####
library(ggplot2)

df1 <- data.frame(
  Dataset = rep("GSE9476",9),
  Method = c(
    "noweight_logFC", "noweight_t", "noweight",
    "oneweight_logFC", "oneweight_t", "oneweight",
    "twoweight_logFC", "twoweight_t", "twoweight"
  ),
  Significant_Percent = c(
    33.53, 22.35, 27.65,
    89.12, 88.53, 87.65,
    33.53, 22.35, 10.59
  )
)

df2 <- data.frame(
  Dataset = rep("GSE1297",9),
  Method = c(
    "noweight_logFC", "noweight_t", "noweight",
    "oneweight_logFC", "oneweight_t", "oneweight",
    "twoweight_logFC", "twoweight_t", "twoweight"
  ),
  Significant_Percent = c(
    33.82, 26.47, 19.11,
    88.23, 86.17, 83.23,
    33.8, 20, 10
  )
)
df3 <- data.frame(
  Dataset = rep("GSE6956",3),
  Method = c(
    "noweight",
    "oneweight",
    "twoweight"
  ),
  Significant_Percent = c(
    14.4,86.7,10
  )
)

df <- rbind(df1, df2, df3)

df$Method <- factor(df$Method, levels = c(
  "noweight_logFC", "noweight_t", "noweight",
  "oneweight_logFC", "oneweight_t", "oneweight",
  "twoweight_logFC", "twoweight_t", "twoweight"
))
df <- subset(df, Method %in% c("noweight", "oneweight", "twoweight"))
summary_df <- df %>%
  group_by(Method) %>%
  summarise(
    Mean = mean(Significant_Percent),
    SD = sd(Significant_Percent)
  )

ggplot(summary_df, aes(x = Method, y = Mean)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD), width = 0.2) +
  labs(
    x = "Weight",
    y = "Significant Pathways / %"
  ) +
  theme_minimal(base_size = 14) +
  scale_y_continuous(limits = c(0, 100))+
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )


####simulation3 simulation####
source("./sourcedocument_igsea.R")

set.seed(123)
library(MASS)

geneset <- c()
for (i in 1:2) {
  geneset_name <- paste0("geneset", i)
  geneset[[geneset_name]] <- paste0("g", 1:1000)[(60*(i-1)+1):(60*i)]
}

simulate_data2 <- function(n = 60, p = 1000, de_genes = 30, de_genes2 = 60,
                           signal_strength = c("strong", "weak")) {
  stopifnot(n %% 2 == 0)  
  signal_strength <- match.arg(signal_strength)
  
  
  mu_de1 <- ifelse(signal_strength == "strong", 1, 0.5)
  mu_de2 <- -mu_de1
  sigma_de <- 0.5
  mu_non_de <- 0
  sigma_non_de <- 1
  
 
  group <- rep(c("Exp", "Con"), each = n/2)
  

  Y <- matrix(0, nrow = p, ncol = n)
  
  # Gene-specific effect (probe effect)
  alpha <- rnorm(p, mean = 0, sd = 1)
  

  for (i in 1:p) {
    for (j in 1:n) {
      
      
      is_de1 <- i <= de_genes
      is_de2 <- (i > de_genes) && (i <= de_genes2)
      is_case <- j <= n/2  
      
      
      if (is_case) {
        if (is_de1) {
          mu <- mu_de1
          sigma <- sigma_de
        } else if (is_de2) {
          mu <- mu_de2
          sigma <- sigma_de
        } else {
          mu <- mu_non_de
          sigma <- sigma_non_de
        }
      } else { 
        mu <- mu_non_de
        sigma <- sigma_non_de
      }
      
      beta_j <- rnorm(1, mean = mu, sd = sigma)
      epsilon_ij <- rnorm(1, mean = 0, sd = 1)
      
      Y[i, j] <- alpha[i] + beta_j + epsilon_ij
    }
  }
  
  return(list(Y = Y, group = group, col_names = paste0("sample", 1:n), row_names = paste0("g", 1:p)))
}

library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
n_list <- c(6, 10, 20, 40)
de_gene_list <- c(25,30,40)
signal_strength_list <- c("strong", "weak")
methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")

result_list <- list()

for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (signal in signal_strength_list) {
      
      zscore_DE <- c()
      zscore_NDE <- c()
      gsva_DE <- c()
      gsva_NDE <- c()
      ssgsea_DE <- c()
      ssgsea_NDE <- c()
      plage_DE <- c()
      plage_NDE <- c()
      for (i in c(1:50)) {
        set.seed(i)
        result <- simulate_data2(n = n, p = 200, de_genes = de_genes, de_genes2 = 50,
                                 signal_strength = signal)
        datacounts <- result$Y
        colnames(datacounts) <- result$col_names
        rownames(datacounts) <- result$row_names
        group <- data.frame(sample=result$col_names,
                            group=factor(result$group,
                                         levels = c("Con","Exp"))) %>%
          column_to_rownames("sample")
        
        datacounts<-drop_gene(datacounts)
        datacounts <- as.matrix(datacounts)
        
        zscore_Param<-zscoreParam(datacounts,geneset,minSize=5, maxSize=1000)
        gsva_mat <- gsva(zscore_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        zscore_result <- topTable(fit2, n=Inf)
        zscore_DE[i] <- zscore_result["geneset1",]$P.Value
        zscore_NDE[i] <- zscore_result["geneset2",]$P.Value
        
        gsva_Param<-gsvaParam(datacounts,geneset,minSize=5, maxSize=1000, kcdf="Gaussian")
        gsva_mat <- gsva(gsva_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        gsva_result <- topTable(fit2, n=Inf)
        gsva_DE[i] <- gsva_result["geneset1",]$P.Value
        gsva_NDE[i] <- gsva_result["geneset2",]$P.Value
        
        ssgsea_Param<-ssgseaParam(datacounts,geneset,minSize=5, maxSize=1000)
        gsva_mat <- gsva(ssgsea_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        ssgsea_result <- topTable(fit2, n=Inf)
        ssgsea_DE[i] <- ssgsea_result["geneset1",]$P.Value
        ssgsea_NDE[i] <- ssgsea_result["geneset2",]$P.Value
        
        plage_Param<-plageParam(datacounts,geneset,minSize=5, maxSize=1000)
        gsva_mat <- gsva(plage_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        plage_result <- topTable(fit2, n=Inf)
        plage_DE[i] <- plage_result["geneset1",]$P.Value
        plage_NDE[i] <- plage_result["geneset2",]$P.Value
        
      }
      result_list <- list(
        zscore_DE = zscore_DE,
        zscore_NDE = zscore_NDE,
        GSVA_DE = gsva_DE,
        GSVA_NDE = gsva_NDE,
        ssGSEA_DE = ssgsea_DE,
        ssGSEA_NDE = ssgsea_NDE,
        PLAGE_DE = plage_DE,
        PLAGE_NDE = plage_NDE
      )
      saveRDS(result_list, paste0("./modification/simulation3_gsva_n",n,"_",signal ,"_",de_genes,".rds"))
      
      
    }
  }
}

rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation3_gsva_.*\\.rds$", full.names = TRUE)
methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")


summary_results <- data.frame()

for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation3_gsva_n(\\d+)_([a-z]+)_(\\d+)\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in methods) {
    DE_prop <- mean(results[[paste0(method, "_DE")]] < 0.05, na.rm = TRUE)
    NDE_prop <- mean(results[[paste0(method, "_NDE")]] < 0.05, na.rm = TRUE)
    print(data.frame(n = n, de_genes = de_genes, signal = signal,
                     method = method,
                     DE_prop = DE_prop,
                     NDE_prop = NDE_prop))
    summary_results <- rbind(summary_results,
                             data.frame(n = n, de_genes = de_genes, signal = signal,
                                        method = method,
                                        DE_prop = DE_prop,
                                        NDE_prop = NDE_prop))
  }
}

library(ggplot2)
library(dplyr)


df <- summary_results


ggplot(df, aes(x = factor(n), y = DE_prop, color = method, group = method)) +
  geom_line(size = 1) +
  geom_point() +
  facet_grid(signal ~ de_genes, labeller = label_both) +
  labs(title = "DE", x = "n", y = "power") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "none"  
  )

# NDE 
ggplot(df, aes(x = factor(n), y = NDE_prop, color = method, group = method)) +
  geom_line(size = 1) +
  geom_point() +
  facet_grid(signal ~ de_genes, labeller = label_both) +
  labs(title = "NDE", x = "n", y = "error") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "none"  
  )




library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
library(DESeq2)
library(fgsea)
n_list <- c(6, 10, 20, 40)
de_gene_list <- c(25,30,40)
signal_strength_list <- c("strong", "weak")
result_list <- list()

for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (signal in signal_strength_list) {
      
      iGSEA_DE <- c()
      iGSEA_NDE <- c()
      GSEA_DE <- c()
      GSEA_NDE <- c()
      FGSEA_DE <- c()
      FGSEA_NDE <- c()
      FGSEAMULTI_DE <- c()
      FGSEAMULTI_NDE <- c()
      for (i in c(1:50)) {
        print(i)
        set.seed(i)
        result <- simulate_data2(n = n, p = 200, de_genes = de_genes, de_genes2 = 50,
                                 signal_strength = signal)
        datacounts <- result$Y
        colnames(datacounts) <- result$col_names
        rownames(datacounts) <- result$row_names
        group <- data.frame(sample=result$col_names,
                            group=factor(result$group,
                                         levels = c("Con","Exp"))) %>%
          column_to_rownames("sample")
        
        datacounts<-drop_gene(datacounts)
        datacounts <- as.matrix(datacounts)
        # not norm
        igsea_cor_notlog_notnorm <- pluscode.igsea.geneset(datacounts, group, geneset ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no")
        
        igsea_cor_notlog_notnorm
        datasetdata <- merge(igsea_cor_notlog_notnorm$igsea_neg, igsea_cor_notlog_notnorm$igsea_pos, by = c( "GS"))
        index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
        neg_result<-datasetdata[which(index == -1),1:15]
        pos_result<-datasetdata[which(index == 1),c(1,16:29)]
        neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
        pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
        neg_result<-neg_result[order(neg_result$NES),]
        pos_result<-pos_result[order(pos_result$NES),]
        neg_result<-data.frame(
          side=rep("neg",nrow(neg_result)),neg_result)
        pos_result<-data.frame(
          side=rep("pos",nrow(pos_result)),pos_result)
        colnames(pos_result) <- c("side","GS","SIZE", "side.size",
                                  "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                                  "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                                  "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
        colnames(neg_result) <- c("side","GS","SIZE", "side.size",
                                  "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                                  "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                                  "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
        a <- rbind(pos_result,neg_result)
        iGSEA_DE[i] <- a[a$GS == "geneset1", "p.vals"]
        iGSEA_NDE[i] <- a[a$GS == "geneset2", "p.vals"]
        
        gene.labels <- rownames(datacounts)
        
        
        class.v<-numeric()
        for (k in 1:length(group$group)) {
          if(group$group[k]==group$group[1])
            class.v[k]<-0
          else
            class.v[k]<-1
        }
        
        if(levels(group$group)[1]==group$group[1]){
          reverse.sign <- TRUE
        }else{
          reverse.sign <- FALSE
        }
        
        
        geneMatrix = datacounts
        # gene.labels 
        class.labels = class.v
        exact = NULL
        Param = 1
        method = "twoweight"
        gs.size.threshold.min = 5
        gs.size.threshold.max = 1000
        cor.size.threshold = 2
        sigma.correction = "GeneCluster"
        
        
        cols <- length(geneMatrix[1, ])
        rows <- length(geneMatrix[, 1])
        
        
        
        col.index <- order(class.labels, decreasing = F)
        class.labels <- class.labels[col.index]
        for (j in 1:rows) {
          geneMatrix[j, ] <- geneMatrix[j, col.index]
        }
        
        
        max.Ng <- length(geneset) 
        gs<-geneset
        
        drop.gs.index<-vector( mode = "numeric")
        gs.size.org <- vector(length = max.Ng, mode = "numeric")
        gs.size <- vector(length = max.Ng, mode = "numeric")

        
        if (length(drop.gs.index) == 0) {
          gs.size.final<-gs.size
        } else {
          gs <- gs[-drop.gs.index]
          gs.size.final <- gs.size[-drop.gs.index]
        }
        
        
        ##check gs num
        if(length(gs)!= (max.Ng-length(drop.gs.index)))
          warning("dropping geneset has problem")
        
        gs.names <- names(gs)
        Ng <- length(gs)
        max.size <- max(gs.size.final)
        min.size <- min(gs.size.final)
        
        cor.result <- calculatecor(geneMatrix, class.labels, sigma.correction)
        cor <- cor.result$cor
        
        indexinf <- is.finite(cor)
        cordrop <- length(cor)-length(indexinf)
        cor <- cor[indexinf]
        gene.labels <- gene.labels[indexinf]
        
        if(reverse.sign == T)
          cor <- -cor
        cor.dec <- cor.result$cor.dec
        genes <- names(cor.dec)
        values <- cor.dec
        ranks <- setNames(values, genes)
        
        
        fgsea<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000, nperm = 1000)
        FGSEA_DE[i] <- as.numeric(fgsea[fgsea$pathway == "geneset1", "pval"])
        FGSEA_NDE[i] <- as.numeric(fgsea[fgsea$pathway == "geneset2", "pval"])
        fgseamulti<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000)
        FGSEAMULTI_DE[i] <- as.numeric(fgseamulti[fgseamulti$pathway == "geneset1", "pval"])
        FGSEAMULTI_NDE[i] <- as.numeric(fgseamulti[fgseamulti$pathway == "geneset2", "pval"])
        
        
      }
      result_list <- list(
        iGSEA_DE = iGSEA_DE,
        iGSEA_NDE = iGSEA_NDE,

        FGSEA_DE = FGSEA_DE,
        FGSEA_NDE = FGSEA_NDE,
        FGSEAMULTI_DE = FGSEAMULTI_DE,
        FGSEAMULTI_NDE = FGSEAMULTI_NDE
      )
      saveRDS(result_list, paste0("./modification/simulation3_igsea_n",n,"_",signal ,"_",de_genes,".rds"))
      
    }
  }
}

library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
library(DESeq2)
library(fgsea)
n_list <- c(6, 10, 20, 40)
de_gene_list <- c(25,30,40)
signal_strength_list <- c("strong")
result_list <- list()

for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (signal in signal_strength_list) {
      
      iGSEA_DE <- c()
      iGSEA_NDE <- c()
      GSEA_DE <- c()
      GSEA_NDE <- c()
      FGSEA_DE <- c()
      FGSEA_NDE <- c()
      FGSEAMULTI_DE <- c()
      FGSEAMULTI_NDE <- c()
      for (i in c(1:10)) {
        set.seed(i)
        result <- simulate_data2(n = n, p = 200, de_genes = de_genes, de_genes2 = 50,
                                 signal_strength = signal)
        datacounts <- result$Y
        colnames(datacounts) <- result$col_names
        rownames(datacounts) <- result$row_names
        group <- data.frame(sample=result$col_names,
                            group=factor(result$group,
                                         levels = c("Con","Exp"))) %>%
          column_to_rownames("sample")
        
        datacounts<-drop_gene(datacounts)
        datacounts <- as.matrix(datacounts)
        
        gsea <- pluscode.gsea.geneset(datacounts, group, geneset, wd = getwd(), datasetname, sigma.correction="GeneCluster",datatype="no",weighted.score.type = 1)
        gsea_all <- rbind(gsea$gsea_pos, gsea$gsea_neg)
        gsea_all_unique <- unique(gsea_all)
        
        GSEA_DE[i] <- as.numeric(gsea_all_unique[gsea_all_unique$GS == "geneset1", "NOM p-val"])
        GSEA_NDE[i] <- as.numeric(gsea_all_unique[gsea_all_unique$GS == "geneset2", "NOM p-val"])
        
        
      }
      
      result_list <- list(

        GSEA_DE = GSEA_DE,
        GSEA_NDE = GSEA_NDE

      )
      saveRDS(result_list, paste0("./modification/simulation3_gsea_n",n,"_",signal ,"_",de_genes,".rds"))
      
    }
  }
}



geneset <- stack(geneset)  
write.csv(geneset, "./modification/geneset_simulation3.csv", row.names = FALSE)




import blitzgsea as blitz
import pandas as pd

import pyreadr
import numpy as np

import json
import os

n_list = [6, 10, 20, 40, 60]
de_gene_list = [15, 24]
signal_strength_list = ["strong", "weak"]


for n in n_list:
  for de_genes in de_gene_list:
  for signal in signal_strength_list:
  pval_list1 = np.array([])
pval_list2 = np.array([])
for i in range(1, 1000):
  print(i)
filename = f"./modification/simulation3/simulation3_n{n}_{signal}_{de_genes}_{i}.tsv"


if os.path.exists(filename):
  signature = pd.read_csv(filename, sep="\t")
else:
  print(f"File not found: {filename}")

df = pd.read_csv('./modification/geneset_simulation3.csv')
kegg_dict = df.groupby('ind')['values'].apply(list).to_dict()

library = kegg_dict

pvalue = pd.Series()
result = blitz.gsea(signature, library)
result_reset = result.reset_index()
# print(result_reset.columns)
pval = result_reset.loc[result_reset['Term'] == 'geneset1', 'pval'].values[0]
pval_list1 = np.append(pval_list1, pval)
pval = result_reset.loc[result_reset['Term'] == 'geneset2', 'pval'].values[0]
pval_list2 = np.append(pval_list2, pval)   
df = pd.DataFrame({
  'blitz_DE': pval_list1,
  'blitz_NDE': pval_list2
})
save_path = f"./modification/simulation3_blitz_n{n}_{signal}_{de_genes}.rds"
pyreadr.write_rds(save_path, df)  





rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation3_gsva_.*\\.rds$", full.names = TRUE)
methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")


summary_results <- data.frame()

for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation3_gsva_n(\\d+)_([a-z]+)_(\\d+)\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in methods) {
    DE_prop <- mean(results[[paste0(method, "_DE")]] < 0.05, na.rm = TRUE)
    NDE_prop <- mean(results[[paste0(method, "_NDE")]] < 0.05, na.rm = TRUE)
    print(data.frame(n = n, de_genes = de_genes, signal = signal,
                     method = method,
                     DE_prop = DE_prop,
                     NDE_prop = NDE_prop))
    summary_results <- rbind(summary_results,
                             data.frame(n = n, de_genes = de_genes, signal = signal,
                                        method = method,
                                        DE_prop = DE_prop,
                                        NDE_prop = NDE_prop))
  }
}

rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation3_igsea_.*\\.rds$", full.names = TRUE)


# summary_results <- data.frame()

for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation3_igsea_n(\\d+)_([a-z]+)_(\\d+)\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in c("iGSEA","FGSEA","FGSEAMULTI")) {
    DE_prop <- mean(results[[paste0(method, "_DE")]] < 0.05, na.rm = TRUE)
    NDE_prop <- mean(results[[paste0(method, "_NDE")]] < 0.05, na.rm = TRUE)
    print(data.frame(n = n, de_genes = de_genes, signal = signal,
                     method = method,
                     DE_prop = DE_prop,
                     NDE_prop = NDE_prop))
    summary_results <- rbind(summary_results,
                             data.frame(n = n, de_genes = de_genes, signal = signal,
                                        method = method,
                                        DE_prop = DE_prop,
                                        NDE_prop = NDE_prop))
  }
}

library(ggplot2)
library(dplyr)


df <- summary_results


ggplot(df, aes(x = factor(n), y = DE_prop, color = method, group = method)) +
  geom_line(size = 1) +
  geom_point() +
  facet_grid(signal ~ de_genes, labeller = label_both) +
  labs(title = "DE", x = "n", y = "power") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)  
  )

# NDE 
ggplot(df, aes(x = factor(n), y = NDE_prop, color = method, group = method)) +
  geom_line(size = 1) +
  geom_point() +
  facet_grid(signal ~ de_genes, labeller = label_both) +
  labs(title = "NDE", x = "n", y = "error") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)  
  )

####simulation5 simulation final的留####
set.seed(123)
library(MASS)

geneset <- c()
for (i in 1:2) {
  geneset_name <- paste0("geneset", i)
  geneset[[geneset_name]] <- paste0("g", 1:1000)[(100*(i-1)+1):(100*i)]
}

simulate_data2 <- function(n = 60, p = 1000, de_genes = 30, de_genes2 = 60,
                           signal_strength = c("strong", "weak")) {
  stopifnot(n %% 2 == 0)  
  signal_strength <- match.arg(signal_strength)
  
  
  mu_de1 <- ifelse(signal_strength == "strong", 1, 0.5)
  mu_de2 <- -mu_de1
  sigma_de <- 0.5
  mu_non_de <- 0
  sigma_non_de <- 1
  
 
  group <- rep(c("Exp", "Con"), each = n/2)
  

  Y <- matrix(0, nrow = p, ncol = n)
  
  # Gene-specific effect (probe effect)
  alpha <- rnorm(p, mean = 0, sd = 1)
  

  for (i in 1:p) {
    for (j in 1:n) {
      
      
      is_de1 <- i <= de_genes
      is_de2 <- (i > de_genes) && (i <= de_genes2)
      is_case <- j <= n/2  
      
      
      if (is_case) {
        if (is_de1) {
          mu <- mu_de1
          sigma <- sigma_de
        } else if (is_de2) {
          mu <- mu_de2
          sigma <- sigma_de
        } else {
          mu <- mu_non_de
          sigma <- sigma_non_de
        }
      } else { 
        mu <- mu_non_de
        sigma <- sigma_non_de
      }
      
      beta_j <- rnorm(1, mean = mu, sd = sigma)
      epsilon_ij <- rnorm(1, mean = 0, sd = 1)
      
      Y[i, j] <- alpha[i] + beta_j + epsilon_ij
    }
  }
  
  return(list(Y = Y, group = group, col_names = paste0("sample", 1:n), row_names = paste0("g", 1:p)))
}

setwd("./modification/area")
library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
n_list <- c(6, 10, 20, 30)
de_gene_list <- c(25,30,40)
de_gene2_list <- c(50,80)
signal_strength_list <- c("strong", "weak")
methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")

result_list <- list()

for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (de_genes2 in de_gene2_list) {
      for (signal in signal_strength_list) {
        
        zscore_DE <- c()
        zscore_NDE <- c()
        gsva_DE <- c()
        gsva_NDE <- c()
        ssgsea_DE <- c()
        ssgsea_NDE <- c()
        plage_DE <- c()
        plage_NDE <- c()
        for (i in c(1:50)) {
          set.seed(i)
          result <- simulate_data2(n = n, p = 200, de_genes = de_genes, de_genes2 = de_genes2,
                                   signal_strength = signal)
          datacounts <- result$Y
          colnames(datacounts) <- result$col_names
          rownames(datacounts) <- result$row_names
          group <- data.frame(sample=result$col_names,
                              group=factor(result$group,
                                           levels = c("Con","Exp"))) %>%
            column_to_rownames("sample")
          
          datacounts<-drop_gene(datacounts)
          datacounts <- as.matrix(datacounts)
          
          zscore_Param<-zscoreParam(datacounts,geneset,minSize=5, maxSize=1000)
          gsva_mat <- gsva(zscore_Param)
          gsva_mat<-data.frame(gsva_mat)
          model.matrix(~0+factor(group$group))
          design <- model.matrix(~0+factor(group$group))
          colnames(design)=levels(factor(group$group))
          rownames(design)=colnames(datacounts)
          fit <- lmFit(gsva_mat,design)
          contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
          fit2 <- contrasts.fit(fit, contrast.matrix)
          fit2 <- eBayes(fit2)
          zscore_result <- topTable(fit2, n=Inf)
          zscore_DE[i] <- zscore_result["geneset1",]$P.Value
          zscore_NDE[i] <- zscore_result["geneset2",]$P.Value
          
          gsva_Param<-gsvaParam(datacounts,geneset,minSize=5, maxSize=1000, kcdf="Gaussian")
          gsva_mat <- gsva(gsva_Param)
          gsva_mat<-data.frame(gsva_mat)
          model.matrix(~0+factor(group$group))
          design <- model.matrix(~0+factor(group$group))
          colnames(design)=levels(factor(group$group))
          rownames(design)=colnames(datacounts)
          fit <- lmFit(gsva_mat,design)
          contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
          fit2 <- contrasts.fit(fit, contrast.matrix)
          fit2 <- eBayes(fit2)
          gsva_result <- topTable(fit2, n=Inf)
          gsva_DE[i] <- gsva_result["geneset1",]$P.Value
          gsva_NDE[i] <- gsva_result["geneset2",]$P.Value
          
          ssgsea_Param<-ssgseaParam(datacounts,geneset,minSize=5, maxSize=1000)
          gsva_mat <- gsva(ssgsea_Param)
          gsva_mat<-data.frame(gsva_mat)
          model.matrix(~0+factor(group$group))
          design <- model.matrix(~0+factor(group$group))
          colnames(design)=levels(factor(group$group))
          rownames(design)=colnames(datacounts)
          fit <- lmFit(gsva_mat,design)
          contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
          fit2 <- contrasts.fit(fit, contrast.matrix)
          fit2 <- eBayes(fit2)
          ssgsea_result <- topTable(fit2, n=Inf)
          ssgsea_DE[i] <- ssgsea_result["geneset1",]$P.Value
          ssgsea_NDE[i] <- ssgsea_result["geneset2",]$P.Value
          
          plage_Param<-plageParam(datacounts,geneset,minSize=5, maxSize=1000)
          gsva_mat <- gsva(plage_Param)
          gsva_mat<-data.frame(gsva_mat)
          model.matrix(~0+factor(group$group))
          design <- model.matrix(~0+factor(group$group))
          colnames(design)=levels(factor(group$group))
          rownames(design)=colnames(datacounts)
          fit <- lmFit(gsva_mat,design)
          contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
          fit2 <- contrasts.fit(fit, contrast.matrix)
          fit2 <- eBayes(fit2)
          plage_result <- topTable(fit2, n=Inf)
          plage_DE[i] <- plage_result["geneset1",]$P.Value
          plage_NDE[i] <- plage_result["geneset2",]$P.Value
          
        }
        result_list <- list(
          zscore_DE = zscore_DE,
          zscore_NDE = zscore_NDE,
          GSVA_DE = gsva_DE,
          GSVA_NDE = gsva_NDE,
          ssGSEA_DE = ssgsea_DE,
          ssGSEA_NDE = ssgsea_NDE,
          PLAGE_DE = plage_DE,
          PLAGE_NDE = plage_NDE
        )
        saveRDS(result_list, paste0("./modification/simulation5_gsva_n", n, "_", signal, "_", de_genes, "_", de_genes2, ".rds"))
        
      }
    }
  }
}




library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
library(DESeq2)
library(fgsea)
n_list <- c(6, 10, 20, 30)
de_gene_list <- c(25,30,40)
de_gene2_list <- c(50,80)
signal_strength_list <- c("strong", "weak")
result_list <- list()

for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (de_genes2 in de_gene2_list) {
      for (signal in signal_strength_list) {
        
        
        iGSEA_DE <- c()
        iGSEA_NDE <- c()
        GSEA_DE <- c()
        GSEA_NDE <- c()
        FGSEA_DE <- c()
        FGSEA_NDE <- c()
        FGSEAMULTI_DE <- c()
        FGSEAMULTI_NDE <- c()
        for (i in c(1:50)) {
          print(i)
          set.seed(i)
          result <- simulate_data2(n = n, p = 200, de_genes = de_genes, de_genes2 = 50,
                                   signal_strength = signal)
          datacounts <- result$Y
          colnames(datacounts) <- result$col_names
          rownames(datacounts) <- result$row_names
          group <- data.frame(sample=result$col_names,
                              group=factor(result$group,
                                           levels = c("Con","Exp"))) %>%
            column_to_rownames("sample")
          
          datacounts<-drop_gene(datacounts)
          datacounts <- as.matrix(datacounts)
          # not norm
          igsea_cor_notlog_notnorm <- pluscode.igsea.geneset(datacounts, group, geneset ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no")
          
          igsea_cor_notlog_notnorm
          datasetdata <- merge(igsea_cor_notlog_notnorm$igsea_neg, igsea_cor_notlog_notnorm$igsea_pos, by = c( "GS"))
          index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
          neg_result<-datasetdata[which(index == -1),1:15]
          pos_result<-datasetdata[which(index == 1),c(1,16:29)]
          neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
          pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
          neg_result<-neg_result[order(neg_result$NES),]
          pos_result<-pos_result[order(pos_result$NES),]
          neg_result<-data.frame(
            side=rep("neg",nrow(neg_result)),neg_result)
          pos_result<-data.frame(
            side=rep("pos",nrow(pos_result)),pos_result)
          colnames(pos_result) <- c("side","GS","SIZE", "side.size",
                                    "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                                    "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                                    "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
          colnames(neg_result) <- c("side","GS","SIZE", "side.size",
                                    "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                                    "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                                    "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
          a <- rbind(pos_result,neg_result)
          iGSEA_DE[i] <- a[a$GS == "geneset1", "p.vals"]
          iGSEA_NDE[i] <- a[a$GS == "geneset2", "p.vals"]
          
          gene.labels <- rownames(datacounts)
          
          
          class.v<-numeric()
          for (k in 1:length(group$group)) {
            if(group$group[k]==group$group[1])
              class.v[k]<-0
            else
              class.v[k]<-1
          }
          
          if(levels(group$group)[1]==group$group[1]){
            reverse.sign <- TRUE
          }else{
            reverse.sign <- FALSE
          }
          
          
          geneMatrix = datacounts
          # gene.labels 
          class.labels = class.v
          exact = NULL
          Param = 1
          method = "twoweight"
          gs.size.threshold.min = 5
          gs.size.threshold.max = 1000
          cor.size.threshold = 2
          sigma.correction = "GeneCluster"
          
          
          cols <- length(geneMatrix[1, ])
          rows <- length(geneMatrix[, 1])
          
          
          
          col.index <- order(class.labels, decreasing = F)
          class.labels <- class.labels[col.index]
          for (j in 1:rows) {
            geneMatrix[j, ] <- geneMatrix[j, col.index]
          }
          
          
          max.Ng <- length(geneset) 
          gs<-geneset
          
          drop.gs.index<-vector( mode = "numeric")
          gs.size.org <- vector(length = max.Ng, mode = "numeric")
          gs.size <- vector(length = max.Ng, mode = "numeric")

          
          if (length(drop.gs.index) == 0) {
            gs.size.final<-gs.size
          } else {
            gs <- gs[-drop.gs.index]
            gs.size.final <- gs.size[-drop.gs.index]
          }
          
          
          ##check gs num
          if(length(gs)!= (max.Ng-length(drop.gs.index)))
            warning("dropping geneset has problem")
          
          gs.names <- names(gs)
          Ng <- length(gs)
          max.size <- max(gs.size.final)
          min.size <- min(gs.size.final)
          
          cor.result <- calculatecor(geneMatrix, class.labels, sigma.correction)
          cor <- cor.result$cor
          
          indexinf <- is.finite(cor)
          cordrop <- length(cor)-length(indexinf)
          cor <- cor[indexinf]
          gene.labels <- gene.labels[indexinf]
          
          if(reverse.sign == T)
            cor <- -cor
          cor.dec <- cor.result$cor.dec
          genes <- names(cor.dec)
          values <- cor.dec
          ranks <- setNames(values, genes)
          
          
          
          fgsea<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000, nperm = 1000)
          FGSEA_DE[i] <- as.numeric(fgsea[fgsea$pathway == "geneset1", "pval"])
          FGSEA_NDE[i] <- as.numeric(fgsea[fgsea$pathway == "geneset2", "pval"])
          fgseamulti<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000)
          FGSEAMULTI_DE[i] <- as.numeric(fgseamulti[fgseamulti$pathway == "geneset1", "pval"])
          FGSEAMULTI_NDE[i] <- as.numeric(fgseamulti[fgseamulti$pathway == "geneset2", "pval"])
     
          
        }
        result_list <- list(
          iGSEA_DE = iGSEA_DE,

          FGSEA_DE = FGSEA_DE,
          FGSEA_NDE = FGSEA_NDE,
          FGSEAMULTI_DE = FGSEAMULTI_DE,
          FGSEAMULTI_NDE = FGSEAMULTI_NDE
        )
        saveRDS(result_list, paste0("./modification/simulation5_igsea_n", n, "_", signal, "_", de_genes, "_", de_genes2, ".rds"))
      }  
    }
  }
}

library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
library(DESeq2)
library(fgsea)
n_list <- c(6, 10, 20, 30)
de_gene_list <- c(25,30,40)
de_gene2_list <- c(50,80)
signal_strength_list <- c("strong", "weak")
result_list <- list()

for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (de_genes2 in de_gene2_list) {
      for (signal in signal_strength_list) {
        
        iGSEA_DE <- c()
        iGSEA_NDE <- c()
        GSEA_DE <- c()
        GSEA_NDE <- c()
        FGSEA_DE <- c()
        FGSEA_NDE <- c()
        FGSEAMULTI_DE <- c()
        FGSEAMULTI_NDE <- c()
        for (i in c(1:10)) {
          set.seed(i)
          result <- simulate_data2(n = n, p = 200, de_genes = de_genes, de_genes2 = 50,
                                   signal_strength = signal)
          datacounts <- result$Y
          colnames(datacounts) <- result$col_names
          rownames(datacounts) <- result$row_names
          group <- data.frame(sample=result$col_names,
                              group=factor(result$group,
                                           levels = c("Con","Exp"))) %>%
            column_to_rownames("sample")
          
          datacounts<-drop_gene(datacounts)
          datacounts <- as.matrix(datacounts)
          
          gsea <- pluscode.gsea.geneset(datacounts, group, geneset, wd = getwd(), datasetname, sigma.correction="GeneCluster",datatype="no",weighted.score.type = 1)
          gsea_all <- rbind(gsea$gsea_pos, gsea$gsea_neg)
          gsea_all_unique <- unique(gsea_all)
          
          GSEA_DE[i] <- as.numeric(gsea_all_unique[gsea_all_unique$GS == "geneset1", "NOM p-val"])
          GSEA_NDE[i] <- as.numeric(gsea_all_unique[gsea_all_unique$GS == "geneset2", "NOM p-val"])
          
          
        }
        
        result_list <- list(

          GSEA_DE = GSEA_DE,
          GSEA_NDE = GSEA_NDE
      
        )
        saveRDS(result_list, paste0("./modification/simulation5_gsea_n", n, "_", signal, "_", de_genes, "_", de_genes2, ".rds"))
      }  
    }
  }
}



geneset <- stack(geneset)  
write.csv(geneset, "./modification/geneset_simulation5.csv", row.names = FALSE)




import blitzgsea as blitz
import pandas as pd

import pyreadr
import numpy as np

import json
import os

n_list = [6, 10, 20, 40, 60]
de_gene_list = [15, 24]
signal_strength_list = ["strong", "weak"]


for n in n_list:
  for de_genes in de_gene_list:
  for signal in signal_strength_list:
  pval_list1 = np.array([])
pval_list2 = np.array([])
for i in range(1, 1000):
  print(i)
filename = f"./modification/simulation5/simulation5_n{n}_{signal}_{de_genes}_{i}.tsv"


if os.path.exists(filename):
  signature = pd.read_csv(filename, sep="\t")
else:
  print(f"File not found: {filename}")

df = pd.read_csv('./modification/geneset_simulation5.csv')
kegg_dict = df.groupby('ind')['values'].apply(list).to_dict()

library = kegg_dict

pvalue = pd.Series()
result = blitz.gsea(signature, library)
result_reset = result.reset_index()
# print(result_reset.columns)
pval = result_reset.loc[result_reset['Term'] == 'geneset1', 'pval'].values[0]
pval_list1 = np.append(pval_list1, pval)
pval = result_reset.loc[result_reset['Term'] == 'geneset2', 'pval'].values[0]
pval_list2 = np.append(pval_list2, pval)   
df = pd.DataFrame({
  'blitz_DE': pval_list1,
  'blitz_NDE': pval_list2
})
save_path = f"./modification/simulation5_blitz_n{n}_{signal}_{de_genes}.rds"
pyreadr.write_rds(save_path, df)  



rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation5_gsva_.*\\.rds$", full.names = TRUE)
methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")


summary_results <- data.frame()

for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation5_gsva_n(\\d+)_([a-z]+)_(\\d+)_(\\d+)\\.rds", "\\1_\\2_\\3_\\4", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  de_genes2 <- as.numeric(info_split[4])
  
  
  
  for (method in methods) {
    DE_prop <- mean(results[[paste0(method, "_DE")]] < 0.05, na.rm = TRUE)
    NDE_prop <- mean(results[[paste0(method, "_NDE")]] < 0.05, na.rm = TRUE)
    print(data.frame(n = n, de_genes = de_genes, de_genes2 = de_genes2, signal = signal,
                     method = method,
                     DE_prop = DE_prop,
                     NDE_prop = NDE_prop))
    summary_results <- rbind(summary_results,
                             data.frame(n = n, de_genes = de_genes, de_genes2 = de_genes2, 
                                        signal = signal,
                                        method = method,
                                        DE_prop = DE_prop,
                                        NDE_prop = NDE_prop))
    
  }
}

rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation5_igsea_.*\\.rds$", full.names = TRUE)


# summary_results <- data.frame()

for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation5_igsea_n(\\d+)_([a-z]+)_(\\d+)_(\\d+)\\.rds", "\\1_\\2_\\3_\\4", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  de_genes2 <- as.numeric(info_split[4])
  
  
  
  for (method in c("iGSEA","FGSEA","FGSEAMULTI")) {
    DE_prop <- mean(results[[paste0(method, "_DE")]] < 0.05, na.rm = TRUE)
    NDE_prop <- mean(results[[paste0(method, "_NDE")]] < 0.05, na.rm = TRUE)
    print(data.frame(n = n, de_genes = de_genes, de_genes2 = de_genes2, signal = signal,
                     method = method,
                     DE_prop = DE_prop,
                     NDE_prop = NDE_prop))
    summary_results <- rbind(summary_results,
                             data.frame(n = n, de_genes = de_genes, de_genes2 = de_genes2,
                                        signal = signal,
                                        method = method,
                                        DE_prop = DE_prop,
                                        NDE_prop = NDE_prop))
  }
}

library(ggplot2)
library(dplyr)


df <- summary_results


# DE 
ggplot(df, aes(x = factor(n), y = DE_prop, color = method, group = method)) +
  geom_line(size = 1) +
  geom_point() +
  facet_grid(signal ~ de_genes + de_genes2, labeller = label_both) + 
  labs(title = "DE", x = "n", y = "power") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  )


# NDE 
ggplot(df, aes(x = factor(n), y = NDE_prop, color = method, group = method)) +
  geom_line(size = 1) +
  geom_point() +
  facet_grid(signal ~ de_genes + de_genes2, labeller = label_both) + 
  labs(title = "NDE", x = "n", y = "error") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  )

####simulation6 ####
all_genes <- paste0("g", 1:10000)
geneset1 <- c()
for (i in 1:500) {
  geneset_name <- paste0("geneset", i)
  set.seed(i)
  sample1 <- sample(1:1000, 50, replace = FALSE)
  sample2 <- sample(1001:2000, 30, replace = FALSE)
  sample3 <- sample(2001:10000, 20, replace = FALSE)
  geneset1[[geneset_name]] <- all_genes[c(sample1,sample2,sample3)]
}

for (i in 501:1000) {
  geneset_name <- paste0("geneset", i)
  set.seed(i)
  sample <- sample(2001:10000, 100, replace = FALSE)
  geneset1[[geneset_name]] <- all_genes[c(sample)]
}



simulate_data2 <- function(n = 60, p = 1000, de_genes = 30, de_genes2 = 60,
                           signal_strength = c("strong", "weak")) {
  stopifnot(n %% 2 == 0)  
  signal_strength <- match.arg(signal_strength)
  
  
  mu_de1 <- ifelse(signal_strength == "strong", 1, 0.5)
  mu_de2 <- -mu_de1
  sigma_de <- 0.5
  mu_non_de <- 0
  sigma_non_de <- 1
  
 
  group <- rep(c("Exp", "Con"), each = n/2)
  

  Y <- matrix(0, nrow = p, ncol = n)
  
  # Gene-specific effect (probe effect)
  alpha <- rnorm(p, mean = 0, sd = 1)
  

  for (i in 1:p) {
    for (j in 1:n) {
      
      
      is_de1 <- i <= de_genes
      is_de2 <- (i > de_genes) && (i <= de_genes2)
      is_case <- j <= n/2  
      
      
      if (is_case) {
        if (is_de1) {
          mu <- mu_de1
          sigma <- sigma_de
        } else if (is_de2) {
          mu <- mu_de2
          sigma <- sigma_de
        } else {
          mu <- mu_non_de
          sigma <- sigma_non_de
        }
      } else { 
        mu <- mu_non_de
        sigma <- sigma_non_de
      }
      
      beta_j <- rnorm(1, mean = mu, sd = sigma)
      epsilon_ij <- rnorm(1, mean = 0, sd = 1)
      
      Y[i, j] <- alpha[i] + beta_j + epsilon_ij
    }
  }
  
  return(list(Y = Y, group = group, col_names = paste0("sample", 1:n), row_names = paste0("g", 1:p)))
}

setwd("./modification/area")
library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
n_list <- c(6,10,20)
de_gene_list <- c(1000)
signal_strength_list <- c("strong","weak")
methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")
geneset <- geneset1
p_cutoff <- 0.05
result_list <- list()

for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (signal in signal_strength_list) {
      
      zscore_accuracy <- c()
      gsva_accuracy <- c()
      ssgsea_accuracy <- c()
      plage_accuracy <- c()
      zscore_p <- list()
      gsva_p <- list()
      ssgsea_p <- list()
      plage_p <- list()
      for (i in c(1:100)) {
        set.seed(i)
        true_labels <- c(rep(1, 500), rep(0, 500))
        result <- simulate_data2(n = n, p = 10000, de_genes = de_genes, de_genes2 = 2000,
                                 signal_strength = signal)
        datacounts <- result$Y
        colnames(datacounts) <- result$col_names
        rownames(datacounts) <- result$row_names
        group <- data.frame(sample=result$col_names,
                            group=factor(result$group,
                                         levels = c("Con","Exp"))) %>%
          column_to_rownames("sample")
        
        datacounts<-drop_gene(datacounts)
        datacounts <- as.matrix(datacounts)
        
        zscore_Param<-zscoreParam(datacounts,geneset,minSize=5, maxSize=1000)
        gsva_mat <- gsva(zscore_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        zscore_result <- topTable(fit2, n=Inf)
        zscore_result <- zscore_result[names(geneset), ]
        p_values <- zscore_result$P.Value
        zscore_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        zscore_accuracy[i] <- correct_predictions / length(true_labels)
        
        gsva_Param<-gsvaParam(datacounts,geneset,minSize=5, maxSize=1000, kcdf="Gaussian")
        gsva_mat <- gsva(gsva_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        gsva_result <- topTable(fit2, n=Inf)
        gsva_result <- gsva_result[names(geneset), ]
        p_values <- gsva_result$P.Value
        gsva_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        gsva_accuracy[i] <- correct_predictions / length(true_labels)
        
        ssgsea_Param<-ssgseaParam(datacounts,geneset,minSize=5, maxSize=1000)
        gsva_mat <- gsva(ssgsea_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        ssgsea_result <- topTable(fit2, n=Inf)
        ssgsea_result <- ssgsea_result[names(geneset), ]
        p_values <- ssgsea_result$P.Value
        ssgsea_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        ssgsea_accuracy[i] <- correct_predictions / length(true_labels)
        
        plage_Param<-plageParam(datacounts,geneset,minSize=5, maxSize=1000)
        gsva_mat <- gsva(plage_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        plage_result <- topTable(fit2, n=Inf)
        plage_result <- plage_result[names(geneset), ]
        p_values <- plage_result$P.Value
        plage_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        plage_accuracy[i] <- correct_predictions / length(true_labels)
        
      }
      result_list <- list(
        zscore = zscore_accuracy,
        GSVA = gsva_accuracy,
        ssGSEA = ssgsea_accuracy,
        PLAGE = plage_accuracy,
        zscore_p = zscore_p,
        GSVA_p = gsva_p,
        ssGSEA_p = ssgsea_p,
        PLAGE_p = plage_p
      )
      saveRDS(result_list, paste0("./modification/simulation6_gsva_n",n,"_",signal ,"_",de_genes,"_geneset1.rds"))
      
      
    }
  }
}



library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
library(DESeq2)
library(fgsea)
n_list <- c(6,10,20)
de_gene_list <- c(1000)
signal_strength_list <- c("strong","weak")
geneset <- geneset1
result_list <- list()
for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (signal in signal_strength_list) {
      
      iGSEA_accuracy <- c()
      GSEA_accuracy <- c()
      FGSEA_accuracy <- c()
      FGSEAMULTI_accuracy <- c()
      iGSEA_p <- list()
      GSEA_p <- list()
      FGSEA_p <- list()
      FGSEAMULTI_p <- list()
      for (i in c(1:100)) {
        print(i)
        set.seed(i)
        true_labels <- c(rep(1, 500), rep(0, 500))
        result <- simulate_data2(n = n, p = 10000, de_genes = de_genes, de_genes2 = 2000,
                                 signal_strength = signal)
        datacounts <- result$Y
        colnames(datacounts) <- result$col_names
        rownames(datacounts) <- result$row_names
        group <- data.frame(sample=result$col_names,
                            group=factor(result$group,
                                         levels = c("Con","Exp"))) %>%
          column_to_rownames("sample")
        
        datacounts<-drop_gene(datacounts)
        datacounts <- as.matrix(datacounts)
        # not norm
        igsea_cor_notlog_notnorm <- pluscode.igsea.geneset(datacounts, group, geneset ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no")
        
        igsea_cor_notlog_notnorm
        datasetdata <- merge(igsea_cor_notlog_notnorm$igsea_neg, igsea_cor_notlog_notnorm$igsea_pos, by = c( "GS"))
        index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
        neg_result<-datasetdata[which(index == -1),1:15]
        pos_result<-datasetdata[which(index == 1),c(1,16:29)]
        neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
        pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
        neg_result<-neg_result[order(neg_result$NES),]
        pos_result<-pos_result[order(pos_result$NES),]
        neg_result<-data.frame(
          side=rep("neg",nrow(neg_result)),neg_result)
        pos_result<-data.frame(
          side=rep("pos",nrow(pos_result)),pos_result)
        colnames(pos_result) <- c("side","GS","SIZE", "side.size",
                                  "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                                  "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                                  "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
        colnames(neg_result) <- c("side","GS","SIZE", "side.size",
                                  "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                                  "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                                  "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
        a <- rbind(pos_result,neg_result)
        a <-a[match(names(geneset), a$GS), ]
        p_values <- a$p.vals
        iGSEA_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        iGSEA_accuracy[i] <- correct_predictions / length(true_labels)
        
        gene.labels <- rownames(datacounts)
        
        
        class.v<-numeric()
        for (k in 1:length(group$group)) {
          if(group$group[k]==group$group[1])
            class.v[k]<-0
          else
            class.v[k]<-1
        }
        
        if(levels(group$group)[1]==group$group[1]){
          reverse.sign <- TRUE
        }else{
          reverse.sign <- FALSE
        }
        
        
        geneMatrix = datacounts
        # gene.labels 
        class.labels = class.v
        exact = NULL
        Param = 1
        method = "twoweight"
        gs.size.threshold.min = 5
        gs.size.threshold.max = 1000
        cor.size.threshold = 2
        sigma.correction = "GeneCluster"
        
        
        cols <- length(geneMatrix[1, ])
        rows <- length(geneMatrix[, 1])
        
        
        
        col.index <- order(class.labels, decreasing = F)
        class.labels <- class.labels[col.index]
        for (j in 1:rows) {
          geneMatrix[j, ] <- geneMatrix[j, col.index]
        }
        
        
        max.Ng <- length(geneset) 
        gs<-geneset
        
        drop.gs.index<-vector( mode = "numeric")
        gs.size.org <- vector(length = max.Ng, mode = "numeric")
        gs.size <- vector(length = max.Ng, mode = "numeric")

        if (length(drop.gs.index) == 0) {
          gs.size.final<-gs.size
        } else {
          gs <- gs[-drop.gs.index]
          gs.size.final <- gs.size[-drop.gs.index]
        }
        
        
        ##check gs num
        if(length(gs)!= (max.Ng-length(drop.gs.index)))
          warning("dropping geneset has problem")
        
        gs.names <- names(gs)
        Ng <- length(gs)
        max.size <- max(gs.size.final)
        min.size <- min(gs.size.final)
        
        cor.result <- calculatecor(geneMatrix, class.labels, sigma.correction)
        cor <- cor.result$cor
        
        indexinf <- is.finite(cor)
        cordrop <- length(cor)-length(indexinf)
        cor <- cor[indexinf]
        gene.labels <- gene.labels[indexinf]
        
        if(reverse.sign == T)
          cor <- -cor
        cor.dec <- cor.result$cor.dec
        genes <- names(cor.dec)
        values <- cor.dec
        ranks <- setNames(values, genes)
        
        fgsea<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000, nperm = 1000)
        fgsea <- fgsea[match(names(geneset), fgsea$pathway), ]
        p_values <- fgsea$padj
        FGSEA_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        FGSEA_accuracy[i] <- correct_predictions / length(true_labels)
        fgseamulti<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000)
        fgseamulti <- fgseamulti[match(names(geneset), fgseamulti$pathway), ]
        p_values <- fgseamulti$padj
        FGSEAMULTI_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        FGSEAMULTI_accuracy[i] <- correct_predictions / length(true_labels)
        
      }
      result_list <- list(
        iGSEA = iGSEA_accuracy,
        # GSEA = GSEA_accuracy,
        FGSEA = FGSEA_accuracy,
        FGSEAMULTI = FGSEAMULTI_accuracy,
        iGSEA_p = iGSEA_p,
        # GSEA_p = GSEA_p,
        FGSEA_p = FGSEA_p,
        FGSEAMULTI_p = FGSEAMULTI_p
      )
      saveRDS(result_list, paste0("./modification/simulation6_igsea_n",n,"_",signal ,"_",de_genes,"_geneset1.rds"))
      
    }
  }
}

library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
library(DESeq2)
library(fgsea)
n_list <- c(6,10,20)
de_gene_list <- c(1000)
signal_strength_list <- c("strong","weak")
result_list <- list()

for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (signal in signal_strength_list) {
      
      iGSEA_accuracy <- c()
      GSEA_accuracy <- c()
      FGSEA_accuracy <- c()
      FGSEAMULTI_accuracy <- c()
      GSEA_p <- list()
      for (i in c(1:100)) {
        print(i)
        set.seed(i)
        true_labels <- c(rep(1, 500), rep(0, 500))
        result <- simulate_data2(n = n, p = 10000, de_genes = de_genes, de_genes2 = 2000,
                                 signal_strength = signal)
        datacounts <- result$Y
        colnames(datacounts) <- result$col_names
        rownames(datacounts) <- result$row_names
        group <- data.frame(sample=result$col_names,
                            group=factor(result$group,
                                         levels = c("Con","Exp"))) %>%
          column_to_rownames("sample")
        
        datacounts<-drop_gene(datacounts)
        datacounts <- as.matrix(datacounts)
        
        gsea <- pluscode.gsea.geneset(datacounts, group, geneset, wd = getwd(), datasetname, sigma.correction="GeneCluster",datatype="no",weighted.score.type = 1)
        gsea_all <- rbind(gsea$gsea_pos, gsea$gsea_neg)
        gsea_all_unique <- unique(gsea_all)
        gsea_all_unique <- gsea_all_unique[match(names(geneset), gsea_all_unique$GS), ]
        p_values <- as.numeric(gsea_all_unique$`NOM p-val`)
        GSEA_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        GSEA_accuracy[i] <- correct_predictions / length(true_labels)
        
        
      }
      
      result_list <- list(
        GSEA = GSEA_accuracy,
        GSEA_p = GSEA_p

      )
      saveRDS(result_list, paste0("./modification/simulation6_gsea_n",n,"_",signal ,"_",de_genes,"_geneset1.rds"))
      
    }
  }
}


geneset <- stack(geneset)  
write.csv(geneset, "./modification/geneset_simulation6.csv", row.names = FALSE)


import blitzgsea as blitz
import pandas as pd

import pyreadr
import numpy as np

import json
import os

n_list = [6, 10, 20]
de_gene_list = [1000]
signal_strength_list = ["strong", "weak"]

for n in n_list:
  for de_genes in de_gene_list:
  for signal in signal_strength_list:
  blitz_p = []
blitzGSEA = []
for i in range(1, 101):
  print(i)
filename = f"./modification/simulation8/simulation8_n{n}_{signal}_{de_genes}_{i}.tsv"


if os.path.exists(filename):
  signature = pd.read_csv(filename, sep="\t")
else:
  print(f"File not found: {filename}")

df = pd.read_csv('./modification/geneset_simulation6.csv')
kegg_dict = df.groupby('ind')['values'].apply(list).to_dict()

library = kegg_dict

pvalue = pd.Series()
result = blitz.gsea(signature, library)
result_reset = result.reset_index()
# print(result_reset.columns)
geneset_list = [f"geneset{i}" for i in range(1, 1001)]
true_labels = np.repeat([1, 0], repeats=[500, 500])
result_reset = result_reset.set_index('Term').loc[geneset_list]
pval = result_reset['pval'].values.tolist()
blitz_p.append(pval)
pval_array = np.array(pval)
predicted_labels = (pval_array < 0.05).astype(int)
correct_predictions = np.sum(predicted_labels == true_labels)
blitzGSEA.append(correct_predictions / len(true_labels))
df = pd.DataFrame({
  'blitz': blitzGSEA,
  'blitz_p': blitz_p
})
save_path = f"./modification/simulation6_blitz_n{n}_{signal}_{de_genes}_geneset1.rds"
pyreadr.write_rds(save_path, df)  



####6plus####
rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation6_gsva_.*\\.rds$", full.names = TRUE)

methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")  
DE_results <- data.frame()  

for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation6_gsva_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in methods) {
    p_list <- results[[paste0(method, "_p")]] 
    DE_list <- numeric(length(p_list))  
    NDE_list <- numeric(length(p_list))  
    acc_list <- numeric(length(p_list))     
    for (i in seq_along(p_list)) {
      p_values <- p_list[[i]]
      p_values <- p_values[c(1:50,501:1000)]
      true_labels <- c(rep(1, 50), rep(0, 500))
      predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
      accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
      DE_list[i] <- sum(p_values[1:50] < p_cutoff)/500
      NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
      acc_list[i] <- accuracy
    }
    DE_results <- rbind(DE_results, 
                        data.frame(
                          n = rep(n, length(results[[method]])),
                          signal = rep(signal, length(results[[method]])),
                          de_genes = rep(de_genes, length(results[[method]])),
                          method = rep(method, length(results[[method]])),
                          DE_list = DE_list,
                          NDE_list = NDE_list,
                          acc_list = acc_list,
                          accuracy = results[[method]]
                        )
    )
  }
}
rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation6_igsea_.*\\.rds$", full.names = TRUE)


for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation6_igsea_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in c("iGSEA","FGSEA","FGSEAMULTI")) {
    p_list <- results[[paste0(method, "_p")]] 
    DE_list <- numeric(length(p_list))  
    NDE_list <- numeric(length(p_list))  
    acc_list <- numeric(length(p_list))     
    for (i in seq_along(p_list)) {
      p_values <- p_list[[i]]
      p_values <- p_values[c(1:50,501:1000)]
      true_labels <- c(rep(1, 50), rep(0, 500))
      predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
      accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
      DE_list[i] <- sum(p_values[1:50] < p_cutoff)/500
      NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
      acc_list[i] <- accuracy
    }
    DE_results <- rbind(DE_results, 
                        data.frame(
                          n = rep(n, length(results[[method]])),
                          signal = rep(signal, length(results[[method]])),
                          de_genes = rep(de_genes, length(results[[method]])),
                          method = rep(method, length(results[[method]])),
                          DE_list = DE_list,
                          NDE_list = NDE_list,
                          acc_list = acc_list,
                          accuracy = results[[method]]
                        )
    )
  }
}

rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation6_gsea_.*\\.rds$", full.names = TRUE)


for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation6_gsea_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in c("GSEA")) {
    p_list <- results[[paste0(method, "_p")]] 
    DE_list <- numeric(length(p_list))  
    NDE_list <- numeric(length(p_list))  
    acc_list <- numeric(length(p_list))     
    for (i in seq_along(p_list)) {
      p_values <- p_list[[i]]
      
      true_labels <- c(rep(1, 500), rep(0, 500))
      predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
      accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
      DE_list[i] <- sum(p_values[1:500] < p_cutoff)/500
      NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
      acc_list[i] <- accuracy
    }
    DE_results <- rbind(DE_results, 
                        data.frame(
                          n = rep(n, length(results[[method]])),
                          signal = rep(signal, length(results[[method]])),
                          de_genes = rep(de_genes, length(results[[method]])),
                          method = rep(method, length(results[[method]])),
                          DE_list = DE_list,
                          NDE_list = NDE_list,
                          acc_list = acc_list,
                          accuracy = results[[method]]
                        )
    )
  }
}


rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation6_blitz_.*\\.rds$", full.names = TRUE)

library(jsonlite)
method="blitz"
for (file in rds_files) {
  results <- readRDS(file)
  results$blitz_p <- lapply(results$blitz_p, fromJSON)
  
  fname <- basename(file)
  info <- gsub("simulation6_blitz_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  p_list <- results[[paste0(method, "_p")]] 
  DE_list <- numeric(length(p_list))  
  NDE_list <- numeric(length(p_list))  
  acc_list <- numeric(length(p_list))     
  for (i in seq_along(p_list)) {
    p_values <- p_list[[i]]
    p_values <- p_values[c(1:50,501:1000)]
    true_labels <- c(rep(1, 50), rep(0, 500))
    predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
    accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
    DE_list[i] <- sum(p_values[1:50] < p_cutoff)/500
    NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
    acc_list[i] <- accuracy
  }
  DE_results <- rbind(DE_results, 
                      data.frame(
                        n = rep(n, length(results[[method]])),
                        signal = rep(signal, length(results[[method]])),
                        de_genes = rep(de_genes, length(results[[method]])),
                        method = rep(method, length(results[[method]])),
                        DE_list = DE_list,
                        NDE_list = NDE_list,
                        acc_list = acc_list,
                        accuracy = results[[method]]
                      )
  )
}


library(ggplot2)
DE_results$method[DE_results$method == "blitz"] <- "blitzGSEA"
custom_colors <- c(
  "iGSEA"       = "#D95F5F",  
  "GSEA"        = "#A6B1D4",  
  "PLAGE"       = "#5D8CA4",  
  "zscore"      = "#4C90A4",  
  "ssGSEA"      = "#74A9A1",  
  "GSVA"        = "#BCCF9B",  
  "FGSEA"       = "#97C1A9",  
  "FGSEAMULTI"  = "#E6C97F",  
  "blitzGSEA"       = "#E6A24F"   
)
method_levels <- c("iGSEA", "GSEA", "PLAGE", "zscore", 
                   "ssGSEA", "GSVA", "FGSEA", "FGSEAMULTI", "blitzGSEA")
DE_results$method <- factor(DE_results$method, levels = method_levels)
ggplot(DE_results, aes(x = method, y = acc_list, fill = method, color = method)) +
  geom_boxplot(width = 0.2, alpha = 0.7, outlier.shape = NA, color = "black") +
  geom_jitter(width = 0.2, size = 1.2, alpha = 0.3) +
  facet_grid(signal ~ n, labeller = custom_labeller) +
  scale_fill_manual(values = custom_colors) +
  scale_color_manual(values = custom_colors) +
  labs( x = "Method", y = "Accuracy") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    legend.position = "none"
  )
ggsave("./modification/simulation6_plus_plot.pdf", width = 10, height =  6, dpi = 300)

####simulation8 ####
all_genes <- paste0("g", 1:10000)
geneset1 <- c()

for (i in 1:500) {
  geneset_name <- paste0("geneset", i)
  set.seed(i)
  sample1 <- sample(1:1000, 30, replace = FALSE)
  sample2 <- sample(1001:2000, 20, replace = FALSE)
  sample3 <- sample(2001:10000, 50, replace = FALSE)
  geneset1[[geneset_name]] <- all_genes[c(sample1,sample2,sample3)]
}

for (i in 501:1000) {
  geneset_name <- paste0("geneset", i)
  set.seed(i)
  sample <- sample(2001:10000, 100, replace = FALSE)
  geneset1[[geneset_name]] <- all_genes[c(sample)]
}


simulate_data2 <- function(n = 60, p = 1000, de_genes = 30, de_genes2 = 60,
                           signal_strength = c("strong", "weak")) {
  stopifnot(n %% 2 == 0)  
  signal_strength <- match.arg(signal_strength)
  
  
  mu_de1 <- ifelse(signal_strength == "strong", 1, 0.5)
  mu_de2 <- -mu_de1
  sigma_de <- 0.5
  mu_non_de <- 0
  sigma_non_de <- 1
  
  group <- rep(c("Exp", "Con"), each = n/2)
  
  Y <- matrix(0, nrow = p, ncol = n)
  
  # Gene-specific effect (probe effect)
  alpha <- rnorm(p, mean = 0, sd = 1)

  for (i in 1:p) {
    for (j in 1:n) {
      
      
      is_de1 <- i <= de_genes
      is_de2 <- (i > de_genes) && (i <= de_genes2)
      is_case <- j <= n/2  
      
      
      if (is_case) {
        if (is_de1) {
          mu <- mu_de1
          sigma <- sigma_de
        } else if (is_de2) {
          mu <- mu_de2
          sigma <- sigma_de
        } else {
          mu <- mu_non_de
          sigma <- sigma_non_de
        }
      } else { 
        mu <- mu_non_de
        sigma <- sigma_non_de
      }
      
      beta_j <- rnorm(1, mean = mu, sd = sigma)
      epsilon_ij <- rnorm(1, mean = 0, sd = 1)
      
      Y[i, j] <- alpha[i] + beta_j + epsilon_ij
    }
  }
  
  return(list(Y = Y, group = group, col_names = paste0("sample", 1:n), row_names = paste0("g", 1:p)))
}

setwd("./modification/area")
library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
n_list <- c(6,10,20)
de_gene_list <- c(1000)
signal_strength_list <- c("strong","weak")
methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")
geneset <- geneset1
p_cutoff <- 0.05
result_list <- list()

for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (signal in signal_strength_list) {
      
      zscore_accuracy <- c()
      gsva_accuracy <- c()
      ssgsea_accuracy <- c()
      plage_accuracy <- c()
      zscore_p <- list()
      gsva_p <- list()
      ssgsea_p <- list()
      plage_p <- list()
      for (i in c(1:100)) {
        set.seed(i)
        true_labels <- c(rep(1, 500), rep(0, 500))
        result <- simulate_data2(n = n, p = 10000, de_genes = de_genes, de_genes2 = 2000,
                                 signal_strength = signal)
        datacounts <- result$Y
        colnames(datacounts) <- result$col_names
        rownames(datacounts) <- result$row_names
        group <- data.frame(sample=result$col_names,
                            group=factor(result$group,
                                         levels = c("Con","Exp"))) %>%
          column_to_rownames("sample")
        
        datacounts<-drop_gene(datacounts)
        datacounts <- as.matrix(datacounts)
        
        zscore_Param<-zscoreParam(datacounts,geneset,minSize=5, maxSize=1000)
        gsva_mat <- gsva(zscore_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        zscore_result <- topTable(fit2, n=Inf)
        zscore_result <- zscore_result[names(geneset), ]
        p_values <- zscore_result$P.Value
        zscore_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        zscore_accuracy[i] <- correct_predictions / length(true_labels)
        
        gsva_Param<-gsvaParam(datacounts,geneset,minSize=5, maxSize=1000, kcdf="Gaussian")
        gsva_mat <- gsva(gsva_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        gsva_result <- topTable(fit2, n=Inf)
        gsva_result <- gsva_result[names(geneset), ]
        p_values <- gsva_result$P.Value
        gsva_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        gsva_accuracy[i] <- correct_predictions / length(true_labels)
        
        ssgsea_Param<-ssgseaParam(datacounts,geneset,minSize=5, maxSize=1000)
        gsva_mat <- gsva(ssgsea_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        ssgsea_result <- topTable(fit2, n=Inf)
        ssgsea_result <- ssgsea_result[names(geneset), ]
        p_values <- ssgsea_result$P.Value
        ssgsea_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        ssgsea_accuracy[i] <- correct_predictions / length(true_labels)
        
        plage_Param<-plageParam(datacounts,geneset,minSize=5, maxSize=1000)
        gsva_mat <- gsva(plage_Param)
        gsva_mat<-data.frame(gsva_mat)
        model.matrix(~0+factor(group$group))
        design <- model.matrix(~0+factor(group$group))
        colnames(design)=levels(factor(group$group))
        rownames(design)=colnames(datacounts)
        fit <- lmFit(gsva_mat,design)
        contrast.matrix<-makeContrasts(contrasts=paste(levels(group$group)[2],"-",levels(group$group)[1]), levels=design)
        fit2 <- contrasts.fit(fit, contrast.matrix)
        fit2 <- eBayes(fit2)
        plage_result <- topTable(fit2, n=Inf)
        plage_result <- plage_result[names(geneset), ]
        p_values <- plage_result$P.Value
        plage_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        plage_accuracy[i] <- correct_predictions / length(true_labels)
        
      }
      result_list <- list(
        zscore = zscore_accuracy,
        GSVA = gsva_accuracy,
        ssGSEA = ssgsea_accuracy,
        PLAGE = plage_accuracy,
        zscore_p = zscore_p,
        GSVA_p = gsva_p,
        ssGSEA_p = ssgsea_p,
        PLAGE_p = plage_p
      )
      saveRDS(result_list, paste0("./modification/simulation8_gsva_n",n,"_",signal ,"_",de_genes,"_geneset1.rds"))
      
      
    }
  }
}



library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
library(DESeq2)
library(fgsea)
n_list <- c(6,10,20)
de_gene_list <- c(1000)
signal_strength_list <- c("strong","weak")
geneset <- geneset1
result_list <- list()
for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (signal in signal_strength_list) {
      
      iGSEA_accuracy <- c()
      GSEA_accuracy <- c()
      FGSEA_accuracy <- c()
      FGSEAMULTI_accuracy <- c()
      iGSEA_p <- list()
      GSEA_p <- list()
      FGSEA_p <- list()
      FGSEAMULTI_p <- list()
      for (i in c(1:100)) {
        print(i)
        set.seed(i)
        true_labels <- c(rep(1, 500), rep(0, 500))
        result <- simulate_data2(n = n, p = 10000, de_genes = de_genes, de_genes2 = 2000,
                                 signal_strength = signal)
        datacounts <- result$Y
        colnames(datacounts) <- result$col_names
        rownames(datacounts) <- result$row_names
        group <- data.frame(sample=result$col_names,
                            group=factor(result$group,
                                         levels = c("Con","Exp"))) %>%
          column_to_rownames("sample")
        
        datacounts<-drop_gene(datacounts)
        datacounts <- as.matrix(datacounts)
        # not norm
        igsea_cor_notlog_notnorm <- pluscode.igsea.geneset(datacounts, group, geneset ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no")
        
        igsea_cor_notlog_notnorm
        datasetdata <- merge(igsea_cor_notlog_notnorm$igsea_neg, igsea_cor_notlog_notnorm$igsea_pos, by = c( "GS"))
        index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
        neg_result<-datasetdata[which(index == -1),1:15]
        pos_result<-datasetdata[which(index == 1),c(1,16:29)]
        neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
        pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
        neg_result<-neg_result[order(neg_result$NES),]
        pos_result<-pos_result[order(pos_result$NES),]
        neg_result<-data.frame(
          side=rep("neg",nrow(neg_result)),neg_result)
        pos_result<-data.frame(
          side=rep("pos",nrow(pos_result)),pos_result)
        colnames(pos_result) <- c("side","GS","SIZE", "side.size",
                                  "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                                  "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                                  "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
        colnames(neg_result) <- c("side","GS","SIZE", "side.size",
                                  "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                                  "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                                  "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
        a <- rbind(pos_result,neg_result)
        a <-a[match(names(geneset), a$GS), ]
        p_values <- a$p.vals
        iGSEA_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        iGSEA_accuracy[i] <- correct_predictions / length(true_labels)
        
        gene.labels <- rownames(datacounts)
        
        
        class.v<-numeric()
        for (k in 1:length(group$group)) {
          if(group$group[k]==group$group[1])
            class.v[k]<-0
          else
            class.v[k]<-1
        }
        
        if(levels(group$group)[1]==group$group[1]){
          reverse.sign <- TRUE
        }else{
          reverse.sign <- FALSE
        }
        
        
        geneMatrix = datacounts
        # gene.labels 
        class.labels = class.v
        exact = NULL
        Param = 1
        method = "twoweight"
        gs.size.threshold.min = 5
        gs.size.threshold.max = 1000
        cor.size.threshold = 2
        sigma.correction = "GeneCluster"
        
        
        cols <- length(geneMatrix[1, ])
        rows <- length(geneMatrix[, 1])
        
        
        
        col.index <- order(class.labels, decreasing = F)
        class.labels <- class.labels[col.index]
        for (j in 1:rows) {
          geneMatrix[j, ] <- geneMatrix[j, col.index]
        }
        
        
        max.Ng <- length(geneset) 
        gs<-geneset
        
        drop.gs.index<-vector( mode = "numeric")
        gs.size.org <- vector(length = max.Ng, mode = "numeric")
        gs.size <- vector(length = max.Ng, mode = "numeric")
        
        if (length(drop.gs.index) == 0) {
          gs.size.final<-gs.size
        } else {
          gs <- gs[-drop.gs.index]
          gs.size.final <- gs.size[-drop.gs.index]
        }
        
        
        ##check gs num
        if(length(gs)!= (max.Ng-length(drop.gs.index)))
          warning("dropping geneset has problem")
        
        gs.names <- names(gs)
        Ng <- length(gs)
        max.size <- max(gs.size.final)
        min.size <- min(gs.size.final)
        
        cor.result <- calculatecor(geneMatrix, class.labels, sigma.correction)
        cor <- cor.result$cor
        
        indexinf <- is.finite(cor)
        cordrop <- length(cor)-length(indexinf)
        cor <- cor[indexinf]
        gene.labels <- gene.labels[indexinf]
        
        if(reverse.sign == T)
          cor <- -cor
        cor.dec <- cor.result$cor.dec
        genes <- names(cor.dec)
        values <- cor.dec
        ranks <- setNames(values, genes)

        fgsea<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000, nperm = 1000)
        fgsea <- fgsea[match(names(geneset), fgsea$pathway), ]
        p_values <- fgsea$padj
        FGSEA_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        FGSEA_accuracy[i] <- correct_predictions / length(true_labels)
        fgseamulti<- fgsea(geneset, stats = ranks, minSize=5, maxSize=1000)
        fgseamulti <- fgseamulti[match(names(geneset), fgseamulti$pathway), ]
        p_values <- fgseamulti$padj
        FGSEAMULTI_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        FGSEAMULTI_accuracy[i] <- correct_predictions / length(true_labels)
        
        
      }
      result_list <- list(
        iGSEA = iGSEA_accuracy,
        # GSEA = GSEA_accuracy,
        FGSEA = FGSEA_accuracy,
        FGSEAMULTI = FGSEAMULTI_accuracy,
        iGSEA_p = iGSEA_p,
        # GSEA_p = GSEA_p,
        FGSEA_p = FGSEA_p,
        FGSEAMULTI_p = FGSEAMULTI_p
      )
      saveRDS(result_list, paste0("./modification/simulation8_igsea_n",n,"_",signal ,"_",de_genes,"_geneset1.rds"))
      
    }
  }
}

library(GSVA)
library(limma) 
library(dbplyr)
library(tibble)
library(DESeq2)
library(fgsea)
n_list <- c(6,10,20)
de_gene_list <- c(1000)
signal_strength_list <- c("strong","weak")
result_list <- list()

for (n in n_list) {
  for (de_genes in de_gene_list) {
    for (signal in signal_strength_list) {
      
      iGSEA_accuracy <- c()
      GSEA_accuracy <- c()
      FGSEA_accuracy <- c()
      FGSEAMULTI_accuracy <- c()
      GSEA_p <- list()
      for (i in c(1:100)) {
        print(i)
        set.seed(i)
        true_labels <- c(rep(1, 500), rep(0, 500))
        result <- simulate_data2(n = n, p = 10000, de_genes = de_genes, de_genes2 = 2000,
                                 signal_strength = signal)
        datacounts <- result$Y
        colnames(datacounts) <- result$col_names
        rownames(datacounts) <- result$row_names
        group <- data.frame(sample=result$col_names,
                            group=factor(result$group,
                                         levels = c("Con","Exp"))) %>%
          column_to_rownames("sample")
        
        datacounts<-drop_gene(datacounts)
        datacounts <- as.matrix(datacounts)
        
        gsea <- pluscode.gsea.geneset(datacounts, group, geneset, wd = getwd(), datasetname, sigma.correction="GeneCluster",datatype="no",weighted.score.type = 1)
        gsea_all <- rbind(gsea$gsea_pos, gsea$gsea_neg)
        gsea_all_unique <- unique(gsea_all)
        gsea_all_unique <- gsea_all_unique[match(names(geneset), gsea_all_unique$GS), ]
        p_values <- as.numeric(gsea_all_unique$`NOM p-val`)
        GSEA_p[[i]] <- p_values
        predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
        correct_predictions <- sum(predicted_labels == true_labels)
        GSEA_accuracy[i] <- correct_predictions / length(true_labels)
        
        
      }
      
      result_list <- list(
        # iGSEA = iGSEA_accuracy,
        GSEA = GSEA_accuracy,
        GSEA_p = GSEA_p
        # FGSEA = FGSEA_accuracy,
        # FGSEAMULTI = FGSEAMULTI_accuracy
      )
      saveRDS(result_list, paste0("./modification/simulation8_gsea_n",n,"_",signal ,"_",de_genes,"_geneset1.rds"))
      
    }
  }
}
geneset <- stack(geneset)  
write.csv(geneset, "./modification/geneset_simulation8.csv", row.names = FALSE)
import blitzgsea as blitz
import pandas as pd

import pyreadr
import numpy as np

import json
import os

n_list = [6, 10, 20]
de_gene_list = [1000]
signal_strength_list = ["strong", "weak"]

for n in n_list:
  for de_genes in de_gene_list:
  for signal in signal_strength_list:
  blitz_p = []
blitzGSEA = []
for i in range(1, 101):
  print(i)
filename = f"./modification/simulation8/simulation8_n{n}_{signal}_{de_genes}_{i}.tsv"


if os.path.exists(filename):
  signature = pd.read_csv(filename, sep="\t")
else:
  print(f"File not found: {filename}")

df = pd.read_csv('./modification/geneset_simulation8.csv')
kegg_dict = df.groupby('ind')['values'].apply(list).to_dict()

library = kegg_dict

pvalue = pd.Series()
result = blitz.gsea(signature, library)
result_reset = result.reset_index()
# print(result_reset.columns)
geneset_list = [f"geneset{i}" for i in range(1, 1001)]
true_labels = np.repeat([1, 0], repeats=[500, 500])
result_reset = result_reset.set_index('Term').loc[geneset_list]
pval = result_reset['pval'].values.tolist()
blitz_p.append(pval)
pval_array = np.array(pval)
predicted_labels = (pval_array < 0.05).astype(int)
correct_predictions = np.sum(predicted_labels == true_labels)
blitzGSEA.append(correct_predictions / len(true_labels))
df = pd.DataFrame({
  'blitz': blitzGSEA,
  'blitz_p': blitz_p
})
save_path = f"./modification/simulation8_blitz_n{n}_{signal}_{de_genes}_geneset1.rds"
pyreadr.write_rds(save_path, df)  





rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_gsva_.*\\.rds$", full.names = TRUE)

methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")  
accuracy_results <- data.frame()  

for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation8_gsva_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in methods) {
    accuracy_results <- rbind(accuracy_results, 
                              data.frame(
                                n = rep(n, length(results[[method]])),
                                signal = rep(signal, length(results[[method]])),
                                de_genes = rep(de_genes, length(results[[method]])),
                                method = rep(method, length(results[[method]])),
                                accuracy = results[[method]]
                              )
    )
  }
}




rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_gsva_.*\\.rds$", full.names = TRUE)

methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")  
accuracy_results <- data.frame()  

for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation8_gsva_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in methods) {
    accuracy_results <- rbind(accuracy_results, 
                              data.frame(
                                n = rep(n, length(results[[method]])),
                                signal = rep(signal, length(results[[method]])),
                                de_genes = rep(de_genes, length(results[[method]])),
                                method = rep(method, length(results[[method]])),
                                accuracy = results[[method]]
                              )
    )
  }
}
rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_igsea_.*\\.rds$", full.names = TRUE)


for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation8_igsea_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in c("iGSEA","FGSEA","FGSEAMULTI")) {
    accuracy_results <- rbind(accuracy_results, 
                              data.frame(
                                n = rep(n, length(results[[method]])),
                                signal = rep(signal, length(results[[method]])),
                                de_genes = rep(de_genes, length(results[[method]])),
                                method = rep(method, length(results[[method]])),
                                accuracy = results[[method]]
                              )
    )
  }
}
rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_gsea_.*\\.rds$", full.names = TRUE)


for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation8_gsea_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in c("GSEA")) {
    accuracy_results <- rbind(accuracy_results, 
                              data.frame(
                                n = rep(n, length(results[[method]])),
                                signal = rep(signal, length(results[[method]])),
                                de_genes = rep(de_genes, length(results[[method]])),
                                method = rep(method, length(results[[method]])),
                                accuracy = results[[method]]
                              )
    )
  }
}
rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_blitz_.*\\.rds$", full.names = TRUE)

library(jsonlite)
method="blitz"
for (file in rds_files) {
  results <- readRDS(file)
  results$blitz_p <- lapply(results$blitz_p, fromJSON)
  
  fname <- basename(file)
  info <- gsub("simulation8_blitz_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  accuracy_results <- rbind(accuracy_results, 
                            data.frame(
                              n = rep(n, length(results[[method]])),
                              signal = rep(signal, length(results[[method]])),
                              de_genes = rep(de_genes, length(results[[method]])),
                              method = rep(method, length(results[[method]])),
                              accuracy = results[[method]]
                            )
  )
}


rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_gsva_.*\\.rds$", full.names = TRUE)

methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")  
DE_results <- data.frame()  

for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation8_gsva_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in methods) {
    p_list <- results[[paste0(method, "_p")]] 
    DE_list <- numeric(length(p_list))  
    NDE_list <- numeric(length(p_list))  
    acc_list <- numeric(length(p_list))     
    for (i in seq_along(p_list)) {
      p_values <- p_list[[i]]
      
      true_labels <- c(rep(1, 500), rep(0, 500))
      predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
      accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
      DE_list[i] <- sum(p_values[1:500] < p_cutoff)/500
      NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
      acc_list[i] <- accuracy
    }
    DE_results <- rbind(DE_results, 
                        data.frame(
                          n = rep(n, length(results[[method]])),
                          signal = rep(signal, length(results[[method]])),
                          de_genes = rep(de_genes, length(results[[method]])),
                          method = rep(method, length(results[[method]])),
                          DE_list = DE_list,
                          NDE_list = NDE_list,
                          acc_list = acc_list,
                          accuracy = results[[method]]
                        )
    )
  }
}
rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_igsea_.*\\.rds$", full.names = TRUE)


for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation8_igsea_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in c("iGSEA","FGSEA","FGSEAMULTI")) {
    p_list <- results[[paste0(method, "_p")]] 
    DE_list <- numeric(length(p_list))  
    NDE_list <- numeric(length(p_list))  
    acc_list <- numeric(length(p_list))     
    for (i in seq_along(p_list)) {
      p_values <- p_list[[i]]
      
      true_labels <- c(rep(1, 500), rep(0, 500))
      predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
      accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
      DE_list[i] <- sum(p_values[1:500] < p_cutoff)/500
      NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
      acc_list[i] <- accuracy
    }
    DE_results <- rbind(DE_results, 
                        data.frame(
                          n = rep(n, length(results[[method]])),
                          signal = rep(signal, length(results[[method]])),
                          de_genes = rep(de_genes, length(results[[method]])),
                          method = rep(method, length(results[[method]])),
                          DE_list = DE_list,
                          NDE_list = NDE_list,
                          acc_list = acc_list,
                          accuracy = results[[method]]
                        )
    )
  }
}

rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_gsea_.*\\.rds$", full.names = TRUE)


for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation8_gsea_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in c("GSEA")) {
    p_list <- results[[paste0(method, "_p")]] 
    DE_list <- numeric(length(p_list))  
    NDE_list <- numeric(length(p_list))  
    acc_list <- numeric(length(p_list))     
    for (i in seq_along(p_list)) {
      p_values <- p_list[[i]]
      
      true_labels <- c(rep(1, 500), rep(0, 500))
      predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
      accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
      DE_list[i] <- sum(p_values[1:500] < p_cutoff)/500
      NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
      acc_list[i] <- accuracy
    }
    DE_results <- rbind(DE_results, 
                        data.frame(
                          n = rep(n, length(results[[method]])),
                          signal = rep(signal, length(results[[method]])),
                          de_genes = rep(de_genes, length(results[[method]])),
                          method = rep(method, length(results[[method]])),
                          DE_list = DE_list,
                          NDE_list = NDE_list,
                          acc_list = acc_list,
                          accuracy = results[[method]]
                        )
    )
  }
}

rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_blitz_.*\\.rds$", full.names = TRUE)

library(jsonlite)
method="blitz"
for (file in rds_files) {
  results <- readRDS(file)
  results$blitz_p <- lapply(results$blitz_p, fromJSON)
  
  fname <- basename(file)
  info <- gsub("simulation8_blitz_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  p_list <- results[[paste0(method, "_p")]] 
  DE_list <- numeric(length(p_list))  
  NDE_list <- numeric(length(p_list))  
  acc_list <- numeric(length(p_list))     
  for (i in seq_along(p_list)) {
    p_values <- p_list[[i]]
    
    true_labels <- c(rep(1, 500), rep(0, 500))
    predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
    accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
    DE_list[i] <- sum(p_values[1:500] < p_cutoff)/500
    NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
    acc_list[i] <- accuracy
  }
  DE_results <- rbind(DE_results, 
                      data.frame(
                        n = rep(n, length(results[[method]])),
                        signal = rep(signal, length(results[[method]])),
                        de_genes = rep(de_genes, length(results[[method]])),
                        method = rep(method, length(results[[method]])),
                        DE_list = DE_list,
                        NDE_list = NDE_list,
                        acc_list = acc_list,
                        accuracy = results[[method]]
                      )
  )
}


library(ggplot2)
accuracy_results$method[accuracy_results$method == "blitz"] <- "blitzGSEA"
custom_colors <- c(
  "iGSEA"       = "#D95F5F",  
  "GSEA"        = "#A6B1D4",  
  "PLAGE"       = "#5D8CA4",  
  "zscore"      = "#4C90A4",  
  "ssGSEA"      = "#74A9A1",  
  "GSVA"        = "#BCCF9B",  
  "FGSEA"       = "#97C1A9",  
  "FGSEAMULTI"  = "#E6C97F",  
  "blitzGSEA"       = "#E6A24F"   
)
method_levels <- c("iGSEA", "GSEA", "PLAGE", "zscore", 
                   "ssGSEA", "GSVA", "FGSEA", "FGSEAMULTI", "blitzGSEA")
accuracy_results$method <- factor(accuracy_results$method, levels = method_levels)
ggplot(accuracy_results, aes(x = method, y = accuracy, fill = method, color = method)) +
  geom_boxplot(width = 0.2, alpha = 0.7, outlier.shape = NA, color = "black") +
  geom_jitter(width = 0.2, size = 1.2, alpha = 0.3) +
  facet_grid(signal ~ n, labeller = custom_labeller) +
  scale_fill_manual(values = custom_colors) +
  scale_color_manual(values = custom_colors) +
  labs( x = "Method", y = "Accuracy") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    legend.position = "none"
  )
ggsave("./modification/simulation8_plot.pdf", width = 10, height =  6, dpi = 300)

####8plus####
rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_gsva_.*\\.rds$", full.names = TRUE)

methods <- c("zscore", "GSVA", "ssGSEA", "PLAGE")  
DE_results <- data.frame()  

for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation8_gsva_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in methods) {
    p_list <- results[[paste0(method, "_p")]] 
    DE_list <- numeric(length(p_list))  
    NDE_list <- numeric(length(p_list))  
    acc_list <- numeric(length(p_list))     
    for (i in seq_along(p_list)) {
      p_values <- p_list[[i]]
      p_values <- p_values[c(1:50,501:1000)]
      true_labels <- c(rep(1, 50), rep(0, 500))
      predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
      accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
      DE_list[i] <- sum(p_values[1:50] < p_cutoff)/500
      NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
      acc_list[i] <- accuracy
    }
    DE_results <- rbind(DE_results, 
                        data.frame(
                          n = rep(n, length(results[[method]])),
                          signal = rep(signal, length(results[[method]])),
                          de_genes = rep(de_genes, length(results[[method]])),
                          method = rep(method, length(results[[method]])),
                          DE_list = DE_list,
                          NDE_list = NDE_list,
                          acc_list = acc_list,
                          accuracy = results[[method]]
                        )
    )
  }
}
rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_igsea_.*\\.rds$", full.names = TRUE)


for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation8_igsea_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in c("iGSEA","FGSEA","FGSEAMULTI")) {
    p_list <- results[[paste0(method, "_p")]] 
    DE_list <- numeric(length(p_list))  
    NDE_list <- numeric(length(p_list))  
    acc_list <- numeric(length(p_list))     
    for (i in seq_along(p_list)) {
      p_values <- p_list[[i]]
      p_values <- p_values[c(1:50,501:1000)]
      true_labels <- c(rep(1, 50), rep(0, 500))
      predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
      accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
      DE_list[i] <- sum(p_values[1:50] < p_cutoff)/500
      NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
      acc_list[i] <- accuracy
    }
    DE_results <- rbind(DE_results, 
                        data.frame(
                          n = rep(n, length(results[[method]])),
                          signal = rep(signal, length(results[[method]])),
                          de_genes = rep(de_genes, length(results[[method]])),
                          method = rep(method, length(results[[method]])),
                          DE_list = DE_list,
                          NDE_list = NDE_list,
                          acc_list = acc_list,
                          accuracy = results[[method]]
                        )
    )
  }
}

rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_gsea_.*\\.rds$", full.names = TRUE)


for (file in rds_files) {
  results <- readRDS(file)
  
  
  fname <- basename(file)
  info <- gsub("simulation8_gsea_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  
  for (method in c("GSEA")) {
    p_list <- results[[paste0(method, "_p")]] 
    DE_list <- numeric(length(p_list))  
    NDE_list <- numeric(length(p_list))  
    acc_list <- numeric(length(p_list))     
    for (i in seq_along(p_list)) {
      p_values <- p_list[[i]]
      
      true_labels <- c(rep(1, 500), rep(0, 500))
      predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
      accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
      DE_list[i] <- sum(p_values[1:500] < p_cutoff)/500
      NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
      acc_list[i] <- accuracy
    }
    DE_results <- rbind(DE_results, 
                        data.frame(
                          n = rep(n, length(results[[method]])),
                          signal = rep(signal, length(results[[method]])),
                          de_genes = rep(de_genes, length(results[[method]])),
                          method = rep(method, length(results[[method]])),
                          DE_list = DE_list,
                          NDE_list = NDE_list,
                          acc_list = acc_list,
                          accuracy = results[[method]]
                        )
    )
  }
}


rds_path <- "./modification/"
rds_files <- list.files(rds_path, pattern = "simulation8_blitz_.*\\.rds$", full.names = TRUE)

library(jsonlite)
method="blitz"
for (file in rds_files) {
  results <- readRDS(file)
  results$blitz_p <- lapply(results$blitz_p, fromJSON)
  
  fname <- basename(file)
  info <- gsub("simulation8_blitz_n(\\d+)_([a-z]+)_(\\d+)_geneset1\\.rds", "\\1_\\2_\\3", fname)
  info_split <- strsplit(info, "_")[[1]]
  n <- as.numeric(info_split[1])
  signal <- info_split[2]
  de_genes <- as.numeric(info_split[3])
  
  p_list <- results[[paste0(method, "_p")]] 
  DE_list <- numeric(length(p_list))  
  NDE_list <- numeric(length(p_list))  
  acc_list <- numeric(length(p_list))     
  for (i in seq_along(p_list)) {
    p_values <- p_list[[i]]
    p_values <- p_values[c(1:50,501:1000)]
    true_labels <- c(rep(1, 50), rep(0, 500))
    predicted_labels <- ifelse(p_values < p_cutoff, 1, 0)
    accuracy <- sum(predicted_labels == true_labels) / length(true_labels)
    DE_list[i] <- sum(p_values[1:50] < p_cutoff)/500
    NDE_list[i] <- sum(p_values[501:500] < p_cutoff)/500
    acc_list[i] <- accuracy
  }
  DE_results <- rbind(DE_results, 
                      data.frame(
                        n = rep(n, length(results[[method]])),
                        signal = rep(signal, length(results[[method]])),
                        de_genes = rep(de_genes, length(results[[method]])),
                        method = rep(method, length(results[[method]])),
                        DE_list = DE_list,
                        NDE_list = NDE_list,
                        acc_list = acc_list,
                        accuracy = results[[method]]
                      )
  )
}


library(ggplot2)
DE_results$method[DE_results$method == "blitz"] <- "blitzGSEA"
custom_colors <- c(
  "iGSEA"       = "#D95F5F",  
  "GSEA"        = "#A6B1D4",  
  "PLAGE"       = "#5D8CA4",  
  "zscore"      = "#4C90A4",  
  "ssGSEA"      = "#74A9A1",  
  "GSVA"        = "#BCCF9B",  
  "FGSEA"       = "#97C1A9",  
  "FGSEAMULTI"  = "#E6C97F",  
  "blitzGSEA"       = "#E6A24F"   
)
method_levels <- c("iGSEA", "GSEA", "PLAGE", "zscore", 
                   "ssGSEA", "GSVA", "FGSEA", "FGSEAMULTI", "blitzGSEA")
DE_results$method <- factor(DE_results$method, levels = method_levels)
ggplot(DE_results, aes(x = method, y = acc_list, fill = method, color = method)) +
  geom_boxplot(width = 0.2, alpha = 0.7, outlier.shape = NA, color = "black") +
  geom_jitter(width = 0.2, size = 1.2, alpha = 0.3) +
  facet_grid(signal ~ n, labeller = custom_labeller) +
  scale_fill_manual(values = custom_colors) +
  scale_color_manual(values = custom_colors) +
  labs( x = "Method", y = "Accuracy") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    legend.position = "none"
  )


library(dplyr)

mean_df <- DE_results %>%
  group_by(method, signal, n) %>%
  summarise(
    mean_accuracy = mean(acc_list, na.rm = TRUE),
    sd_accuracy = sd(acc_list, na.rm = TRUE),
    .groups = "drop"
  )

print(mean_df)

####disease####
kegg <- readRDS(file = "./disease/kegg_geneset.rds")
geneset <- kegg$kegg_geneset
geneset <- stack(geneset)  
write.csv(geneset, "./disease/geneset_kegg_disease.csv", row.names = FALSE)


folder_path <- "./disease"
rds_files <- list.files(path = folder_path, pattern = "\\.rds$", full.names = TRUE)

file_names <- sapply(rds_files, function(x) {
  split_path <- strsplit(x, "/")[[1]]  # 按照"/"拆分路径
  tail(split_path, n = 1)              # 取最后一个元素
})

library(readxl)
file_path <- "./disease/disease.xlsx"
data <- read_excel(file_path, sheet = 3)

# file_xlsx <- data$GEO
file_names <- gsub("\\.rds$", "", file_names)
write.table(file_names, file = "./disease/datasetname.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)

library("readxl")
library("openxlsx")
library("msigdbr")
library("ggplot2")
library("reshape2")
library("remotes")
library("utils")
library("tools")
library("dplyr")
library("DESeq2")
library("tidyverse")
library("msigdbr")
library("openxlsx")
library("fgsea")
library(clusterProfiler)
library(GSVA)
library(GSEABase)
library(pheatmap)
library(limma)
library(BiocParallel)

for(j in c(1,3:18,20:155,157:length(rds_files))){
  rds <- readRDS(rds_files[j])
  datacounts=rds$counts
  
  rownames_original <- rownames(datacounts)
  colnames_original <- colnames(datacounts)
  
  datacounts_numeric <- as.data.frame(lapply(datacounts, as.numeric))
  
  # datacounts_transformed <- 2^datacounts_numeric
  datacounts_transformed <- datacounts_numeric
  
  rownames(datacounts_transformed) <- rownames_original
  colnames(datacounts_transformed) <- colnames_original
  
  str(datacounts_transformed)
  datacounts <- datacounts_transformed
  group=rds$group
  this_datasetname = file_names[j]
  print(group)
  
  
  
  max(datacounts)
  min(datacounts)
  datatype="no"
  # datacounts <- dataclean(datacounts,group)
  if(datatype=="norm&log"){
    
    head(datacounts)
    datacounts<-norm.rnaseq(datacounts)
    head(datacounts)
  }else if(datatype=="log"){
    datacounts<-log2(datacounts+1)
  }else if(datatype=="norm"){
    datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
  }else if(datatype=="no"){
    
  }else{
    warning("datatype should be norm&log or log or no")
  }
  
  datacounts<-drop_gene(datacounts)
  
  
  gene.labels <- rownames(datacounts)
  datacounts <- as.matrix(datacounts)
  
  
  class.v<-numeric()
  for (i in 1:length(group$group)) {
    if(group$group[i]==group$group[1])
      class.v[i]<-0
    else
      class.v[i]<-1
  }
  
  if(levels(group$group)[1]==group$group[1]){
    reverse.sign <- TRUE
  }else{
    reverse.sign <- FALSE
  }
  
  geneset <- lapply(geneset, unique)
  
  
  geneMatrix = datacounts
  gene.labels 
  class.labels = class.v
  exact = NULL
  Param = 1
  method = "twoweight"
  gs.size.threshold.min = 5
  gs.size.threshold.max = 1000
  cor.size.threshold = 2
  sigma.correction = "GeneCluster"
  
  
  if(gs.size.threshold.min<=0)
    warning("geneset should at least have one gene")
  # row_sd <- apply(geneMatrix, 1, sd)
  # drop.g.index <- which(row_sd==0)
  # print(paste("drop", length(drop.g.index) ,"genes where sd = 0"))
  # if(length(drop.g.index)!=0){
  #   geneMatrix<-geneMatrix[-drop.g.index,]
  #   gene.labels<-gene.labels[-drop.g.index]
  # }
  
  # dim(geneMatrix)
  cols <- length(geneMatrix[1, ])
  rows <- length(geneMatrix[, 1])
  if(rows<5000){
    warning("The number of remaining genes is less than 5,000")
  }
  # sort samples according to phenotype
  
  col.index <- order(class.labels, decreasing = F)
  class.labels <- class.labels[col.index]
  for (j in 1:rows) {
    geneMatrix[j, ] <- geneMatrix[j, col.index]
  }
  # colnames(geneMatrix) <- sample.names
  # rownames(geneMatrix) <- gene.labels
  # Read input gene set database
  # geneset<-examplePathways
  
  
  
  max.Ng <- length(geneset) 
  gs<-geneset
  
  drop.gs.index<-vector( mode = "numeric")
  gs.size.org <- vector(length = max.Ng, mode = "numeric")
  gs.size <- vector(length = max.Ng, mode = "numeric")
  for (i in 1:max.Ng) {
    gs.tags<-unlist(strsplit(gs[[i]], "\\t"))
    gs.tags<-unique(gs.tags)
    gs.size.org[i] <- length(gs.tags)
    existing.set <- is.element(gs.tags, gene.labels)
    gs.size[i] <- length(existing.set[existing.set == T])
    gs[[i]] <-c(gs.tags[existing.set]) 
    if ((gs.size[i] < gs.size.threshold.min) || (gs.size[i] > gs.size.threshold.max)){
      drop.gs.index <- c(drop.gs.index,i)
    }
    # if(gs.size.org[i]!=gs.size[i])
    #   print(paste(gs.size.org[i],gs.size[i]))
  }
  
  if (length(drop.gs.index) == 0) {
    gs.size.final<-gs.size
  } else {
    gs <- gs[-drop.gs.index]
    gs.size.final <- gs.size[-drop.gs.index]
  }
  
  
  ##check gs num
  if(length(gs)!= (max.Ng-length(drop.gs.index)))
    warning("dropping geneset has problem")
  
  gs.names <- names(gs)
  Ng <- length(gs)
  max.size <- max(gs.size.final)
  min.size <- min(gs.size.final)
  
  cor.result <- calculatecor(geneMatrix, class.labels, sigma.correction)
  cor <- cor.result$cor
  
  indexinf <- is.finite(cor)
  cordrop <- length(cor)-length(indexinf)
  cor <- cor[indexinf]
  gene.labels <- gene.labels[indexinf]
  
  if(reverse.sign == T)
    cor <- -cor
  cor.dec <- cor.result$cor.dec
  genes <- names(cor.dec)
  values <- cor.dec
  
  data <- data.frame(Gene = genes, Value = values)
  colnames(data) <- c(0, 1)
  write.table(data, paste0("/Users/ziyan/Desktop/overleaf_igsea/blitzgsea_disease_org/",this_datasetname,".tsv"), sep = "\t", row.names = FALSE, col.names = TRUE, fileEncoding = "UTF-8")
}

# 
# for(j in c(1,2,3)){
#   for (j in c(4,5)) {
#     print(j)
#     
#   }
# }
import blitzgsea as blitz
import pandas as pd

import pyreadr
import numpy as np

import json

df = pd.read_csv('./disease/geneset_kegg_disease.csv')
kegg_dict = df.groupby('ind')['values'].apply(list).to_dict()
print(kegg_dict)
kegg_dict
list(kegg_dict.keys())[:5]
list(kegg_dict.values())[:3]

# import time
library = kegg_dict
elapsed_times = []
data = pd.read_csv('./disease/datasetname.txt', sep='\t', header=None)
data = data[0]

indices = [0] + list(range(2, 18)) + list(range(19, 155)) + list(range(156, 177))
data = data.iloc[indices]

print(type(data))
for i in data: 
  print(i)

pvalue = pd.Series()
for i in data:
  print(i)
  filename = "./disease/" + i + ".tsv"
  signature = pd.read_csv(filename, sep='\t')
  result = blitz.gsea(signature, library)
  result_reset = result.reset_index()
  # print(result_reset.iloc[0, :])
  # print(result_reset)
  result_reset.to_csv("./disease/result_" + i + ".csv", index=False)

blitzgsea <- c()
for(j in c(1,3:18,20:155,157:length(rds_files))){
  this_datasetname = file_names[j]
  df <- read.csv(paste0("./disease/result_",this_datasetname,".csv"))
  df <- data.frame(datasetname=rep(this_datasetname,nrow(df)),GS=df$Term,df)
  blitzgsea <- rbind(blitzgsea,df)
}
saveRDS(blitzgsea, file = "./disease/blitzgsea.rds") 

####compare####
dataname <- c()
for(j in c(1,3:18,20:147,149:155,157:length(data$GEO))){
  dataname <- c(dataname,data$GEO[j])
}

blitzgsea <- readRDS("./disease/blitzgsea.rds")
colnames(blitzgsea) <- c( "datasetname" , "GS"      ,     "Term"   ,      "es"        ,   "NES"     ,     "pval"     ,    "sidak"       , "fdr"      ,    "geneset_size" ,"leading_edge")

result <- readRDS("./disease/result/disease_2exp.rds")
result_notnorm_gsva <- readRDS("./disease/result/disease_2exp_gsva_notnorm.rds")

# blitzgsea <- readRDS("/Users/ziyan/Desktop/overleaf_igsea/blitzgsea_disease_org/blitzgsea.rds")
# colnames(blitzgsea) <- c( "datasetname" , "GS"      ,     "Term"   ,      "es"        ,   "NES"     ,     "pval"     ,    "sidak"       , "fdr"      ,    "geneset_size" ,"leading_edge")
# result <- readRDS("./disease/result/disease.rds")
# result_notnorm_gsva <- readRDS("./disease/result/disease_gsva_notnorm.rds")
igsea_twoweight <- result$igsea_twoweight
gsea <- result$gsea
fgsea <- result$fgsea
fgseamulti <- result$fgseamulti
zscore_norm <- result$zscore_norm
plage_norm <- result$plage_norm
ssgsea_norm <- result$ssgsea_norm
gsva_norm_Gaussian <- result$gsva_norm_Gaussian
zscore_notnorm <- result_notnorm_gsva$zscore_notnorm
plage_notnorm <- result_notnorm_gsva$plage_notnorm
ssgsea_notnorm <- result_notnorm_gsva$ssgsea_notnorm
gsva_notnorm_Poisson <- result_notnorm_gsva$gsva_notnorm_Poisson

result_notnorm_gsva <- readRDS("./disease/result/disease_2exp_gaussian.rds")
gsva_notnorm_Gaussian <- result_notnorm_gsva$gsva_notnorm_Gaussian
# result_notnorm_gsva <- readRDS("./disease/result/disease_gaussian.rds")
# gsva_notnorm_Gaussian <- result_notnorm_gsva$gsva_notnorm_Gaussian





results_df <- gsea
split_results <- split(results_df, results_df$datasetname)


get_pathway_rank <- function(dataset_results,targetpathway) {
  sorted_results <- dataset_results[order(-abs(as.numeric(dataset_results$NES))), ]
  pathway_rank <- which(sorted_results$GS == targetpathway)
  if (length(pathway_rank) > 0) {
    return(pathway_rank)
  } else {
    return(NA)
  }
}
get_pathway_rank_p <- function(dataset_results,targetpathway) {
  sorted_results <- dataset_results[order((as.numeric(dataset_results$P.Value))), ]
  pathway_rank <- which(sorted_results$GS == targetpathway)
  if (length(pathway_rank) > 0) {
    return(pathway_rank)
  } else {
    return(NA)
  }
}
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank(dataset_results,targetpathway)
}

gsea_rank <- pathway_ranks
# rank_set <- get_pathway_rank(split_results[[1]],"Cell cycle")

results_df <- blitzgsea
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank(dataset_results,targetpathway)
}
blitzgsea_rank <- pathway_ranks


results_df <- igsea_twoweight
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank(dataset_results,targetpathway)
}
igsea_twoweight_rank <- pathway_ranks

results_df <- fgsea
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank(dataset_results,targetpathway)
}
fgsea_rank <- pathway_ranks

results_df <- fgseamulti
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank(dataset_results,targetpathway)
}
fgseamulti_rank <- pathway_ranks

results_df <- zscore_norm
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank_p(dataset_results,targetpathway)
}
zscore_norm_rank <- pathway_ranks

results_df <- plage_norm
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank_p(dataset_results,targetpathway)
}
plage_norm_rank <- pathway_ranks

results_df <- ssgsea_norm
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank_p(dataset_results,targetpathway)
}
ssgsea_norm_rank <- pathway_ranks

results_df <- gsva_norm_Gaussian
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank_p(dataset_results,targetpathway)
}
gsva_norm_Gaussian_rank <- pathway_ranks

results_df <- zscore_notnorm
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank_p(dataset_results,targetpathway)
}
zscore_notnorm_rank <- pathway_ranks

results_df <- plage_notnorm
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank_p(dataset_results,targetpathway)
}
plage_notnorm_rank <- pathway_ranks

results_df <- ssgsea_notnorm
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank_p(dataset_results,targetpathway)
}
ssgsea_notnorm_rank <- pathway_ranks

results_df <- gsva_notnorm_Gaussian
split_results <- split(results_df, results_df$datasetname)
pathway_ranks <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_ranks[i] <- get_pathway_rank_p(dataset_results,targetpathway)
}
gsva_notnorm_Gaussian_rank <- pathway_ranks


dataframe <- data.frame(
  igsea_twoweight_rank = igsea_twoweight_rank,
  blitzgsea_rank = blitzgsea_rank,
  gsea_rank = gsea_rank,
  fgsea_rank = fgsea_rank,
  fgseamulti_rank = fgseamulti_rank,
  # zscore_norm_rank = zscore_norm_rank,
  # plage_norm_rank = plage_norm_rank,
  # ssgsea_norm_rank = ssgsea_norm_rank,
  # gsva_norm_Gaussian_rank = gsva_norm_Gaussian_rank,
  zscore_notnorm_rank = zscore_notnorm_rank,
  plage_notnorm_rank = plage_notnorm_rank,
  ssgsea_notnorm_rank = ssgsea_notnorm_rank,
  gsva_notnorm_Gaussian_rank = gsva_notnorm_Gaussian_rank
)
####fliter 50
# dataframe <- dataframe %>%
#   filter(if_any(everything(), ~ . < 50))

library(data.table)
df <- as.data.table(dataframe)
library(ggplot2)
library(ggpubr)
# nature_colors <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", 
#                    "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85", "#2E2F31","#E69F00","#009E73") #"#56B4E9"
nature_colors <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", 
                   "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85", "#2E2F31","#E69F00","#009E73", 
                   "#56B4E9", "#D55E00", "#CC79A7", "#999999", "#0072B2" ,
                   "#8B0000", "#8A2BE2", "#5F9EA0", "#FF1493", "#00CED1", "#FFD700" )#"#56B4E9""#F0E442"
df <- data.table::melt(df)
comparisons <- list(c("igsea_twoweight_rank", "gsea_rank"), c("igsea_twoweight_rank", "fgsea_rank"), c("igsea_twoweight_rank", "fgseamulti_rank"),
                    c("igsea_twoweight_rank", "zscore_notnorm_rank"), c("igsea_twoweight_rank", "plage_notnorm_rank"),c("igsea_twoweight_rank", "ssgsea_notnorm_rank"), c("igsea_twoweight_rank", "gsva_notnorm_Gaussian_rank"))
df <- df[is.finite(df$value), ]
desired_order <- c("igsea_twoweight_rank",  "gsea_rank", "plage_notnorm_rank", "zscore_notnorm_rank", "ssgsea_notnorm_rank", "gsva_notnorm_Gaussian_rank", "fgsea_rank", "fgseamulti_rank", "blitzgsea_rank")
df$variable <- factor(df$variable, levels = desired_order)
p <- ggplot(df, aes(x = variable, y = value, fill = variable)) +
  geom_boxplot(color = "black", size = 0.5, outlier.color = "red", outlier.size = 3) +  
  scale_fill_manual(values = nature_colors) +
  labs(title = "Boxplot Example",
       x = "Group",
       y = "Value") +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "none"  
  ) 
ggsave("./disease/disease_rank_all.pdf", plot = p, device = "pdf", width = 10, height = 10)
ggsave("./disease/disease_rank_50.pdf", plot = p, device = "pdf", width = 10, height = 10)


####p值的box####

results_df <- blitzgsea
split_results <- split(results_df, results_df$datasetname)


pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))
}

blitzgsea_p <- pathway_p




results_df <- gsea
split_results <- split(results_df, results_df$datasetname)


pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$NOM.p.val))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$NOM.p.val))
}

gsea_p <- pathway_p
# rank_set <- get_pathway_rank(split_results[[1]],"Cell cycle")



results_df <- igsea_twoweight
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$p.vals))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$p.vals))
}
igsea_twoweight_p <- pathway_p

results_df <- fgsea
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))
}
fgsea_p <- pathway_p

results_df <- fgseamulti
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))
}
fgseamulti_p <- pathway_p

results_df <- zscore_notnorm
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))
}
zscore_notnorm_p <- pathway_p

results_df <- plage_notnorm
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))
}
plage_notnorm_p <- pathway_p

results_df <- ssgsea_notnorm
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))
}
ssgsea_notnorm_p <- pathway_p

results_df <- gsva_notnorm_Gaussian
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))
}
gsva_notnorm_Gaussian_p <- pathway_p

dataframe <- data.frame(
  igsea_twoweight_p = igsea_twoweight_p,
  blitzgsea_p = blitzgsea_p,
  gsea_p = gsea_p,
  fgsea_p = fgsea_p,
  fgseamulti_p = fgseamulti_p,
  # zscore_norm_p = zscore_norm_p,
  # plage_norm_p = plage_norm_p,
  # ssgsea_norm_p = ssgsea_norm_p,
  # gsva_norm_Gaussian_p = gsva_norm_Gaussian_p,
  zscore_notnorm_p = zscore_notnorm_p,
  plage_notnorm_p = plage_notnorm_p,
  ssgsea_notnorm_p = ssgsea_notnorm_p,
  gsva_notnorm_Gaussian_p = gsva_notnorm_Gaussian_p
)

# dataframe <- dataframe %>%
#   filter(if_any(everything(), ~ . < 0.05))

df <- as.data.table(dataframe)
df <- data.table::melt(df)
comparisons <- list(c("igsea_twoweight_p", "gsea_p"), c("igsea_twoweight_p", "fgsea_p"), c("igsea_twoweight_p", "fgseamulti_p"),
                    c("igsea_twoweight_p", "zscore_notnorm_p"), c("igsea_twoweight_p", "plage_notnorm_p"),c("igsea_twoweight_p", "ssgsea_notnorm_p"), c("igsea_twoweight_p", "gsva_notnorm_Gaussian_p"))
df <- df[is.finite(df$value), ]
desired_order <- c("igsea_twoweight_p",  "gsea_p", "plage_notnorm_p", "zscore_notnorm_p", "ssgsea_notnorm_p", "gsva_notnorm_Gaussian_p", "fgsea_p", "fgseamulti_p", "blitzgsea_p")
df$variable <- factor(df$variable, levels = desired_order)
p <- ggplot(df, aes(x = variable, y = value, fill = variable)) +
  geom_boxplot(color = "black", size = 0.5, outlier.color = "red", outlier.size = 3) +  
  scale_fill_manual(values = nature_colors) +
  labs(title = "Boxplot Example",
       x = "Group",
       y = "Value") +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "none"  
  )
ggsave("./disease/disease_p_all.pdf", plot = p, device = "pdf", width = 10, height = 10)
ggsave("./disease/disease_p_005.pdf", plot = p, device = "pdf", width = 10, height = 10)

####target percent####
dataframe <- data.frame(
  igsea_twoweight_p = igsea_twoweight_p,
  blitzgsea_p = blitzgsea_p,
  gsea_p = gsea_p,
  fgsea_p = fgsea_p,
  fgseamulti_p = fgseamulti_p,
  zscore_notnorm_p = zscore_notnorm_p,
  plage_notnorm_p = plage_notnorm_p,
  ssgsea_notnorm_p = ssgsea_notnorm_p,
  gsva_notnorm_Gaussian_p = gsva_notnorm_Gaussian_p
)

dataframe <- dataframe %>%
  filter(if_any(everything(), ~ . < 0.05))

alpha <- 0.05
signif_ratio <- sapply(dataframe, function(p) mean(p < alpha, na.rm = TRUE))

df <- as.data.frame(signif_ratio)
df$method <- rownames(df)
df$not_signif_ratio <- 1-df$signif_ratio
melted_long <- melt(df, id.vars = "method", measure.vars = c("signif_ratio", "not_signif_ratio"), variable.name = "Significance", value.name = "Ratio")
# melted_long$Significance <- factor(melted_long$Significance, levels = c("signif_ratio","not_signif_ratio"))
melted_long$Significance <- factor(melted_long$Significance, levels = c("not_signif_ratio","signif_ratio"))
desired_order <- c("igsea_twoweight_p",  "gsea_p", "plage_notnorm_p", "zscore_notnorm_p", "ssgsea_notnorm_p", "gsva_notnorm_Gaussian_p", "fgsea_p", "fgseamulti_p", "blitzgsea_p")
melted_long$method <- factor(melted_long$method, levels = desired_order)
p <- ggplot(melted_long, aes(x = method, y = Ratio, fill = Significance)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("not_signif_ratio" = "grey","signif_ratio" = "#F39B7F"), 
                    labels = c("Not Significant" , "Significant")) +
  labs(title = "Proportion of Significant and Non-Significant p-values",
       x = "Algorithm",
       y = "Proportion") +
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
  )
ggsave("./disease/disease_p_percent.pdf", plot = p, device = "pdf", width = 10, height = 10)
ggsave("./disease/disease_p_percent_filter005.pdf", plot = p, device = "pdf", width = 10, height = 10)

####整体一起过滤的结果####
dataframe1 <- data.frame(
  igsea_twoweight_rank = igsea_twoweight_rank,
  blitzgsea_rank = blitzgsea_rank,
  gsea_rank = gsea_rank,
  fgsea_rank = fgsea_rank,
  fgseamulti_rank = fgseamulti_rank,
  # zscore_norm_rank = zscore_norm_rank,
  # plage_norm_rank = plage_norm_rank,
  # ssgsea_norm_rank = ssgsea_norm_rank,
  # gsva_norm_Gaussian_rank = gsva_norm_Gaussian_rank,
  zscore_notnorm_rank = zscore_notnorm_rank,
  plage_notnorm_rank = plage_notnorm_rank,
  ssgsea_notnorm_rank = ssgsea_notnorm_rank,
  gsva_notnorm_Gaussian_rank = gsva_notnorm_Gaussian_rank
)
dataframe2 <- data.frame(
  igsea_twoweight_p = igsea_twoweight_p,
  blitzgsea_p = blitzgsea_p,
  gsea_p = gsea_p,
  fgsea_p = fgsea_p,
  fgseamulti_p = fgseamulti_p,
  # zscore_norm_p = zscore_norm_p,
  # plage_norm_p = plage_norm_p,
  # ssgsea_norm_p = ssgsea_norm_p,
  # gsva_norm_Gaussian_p = gsva_norm_Gaussian_p,
  zscore_notnorm_p = zscore_notnorm_p,
  plage_notnorm_p = plage_notnorm_p,
  ssgsea_notnorm_p = ssgsea_notnorm_p,
  gsva_notnorm_Gaussian_p = gsva_notnorm_Gaussian_p
)
dataframe <- cbind(dataframe1,dataframe2)

dataframe <- dataframe %>%
  filter(if_any(1:9, ~ . < 50))
dataframe <- dataframe %>%
  filter(if_any(10:18, ~ . < 0.05))

library(data.table)
df <- as.data.table(dataframe)[,1:9]
library(ggplot2)
library(ggpubr)
# nature_colors <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", 
#                    "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85", "#2E2F31","#E69F00","#009E73") #"#56B4E9"
nature_colors <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", 
                   "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85", "#2E2F31","#E69F00","#009E73", 
                   "#56B4E9", "#D55E00", "#CC79A7", "#999999", "#0072B2" ,
                   "#8B0000", "#8A2BE2", "#5F9EA0", "#FF1493", "#00CED1", "#FFD700") #"#56B4E9""#F0E442"
df <- data.table::melt(df)
comparisons <- list(c("igsea_twoweight_rank", "gsea_rank"), c("igsea_twoweight_rank", "fgsea_rank"), c("igsea_twoweight_rank", "fgseamulti_rank"),
                    c("igsea_twoweight_rank", "zscore_notnorm_rank"), c("igsea_twoweight_rank", "plage_notnorm_rank"),c("igsea_twoweight_rank", "ssgsea_notnorm_rank"), c("igsea_twoweight_rank", "gsva_notnorm_Gaussian_rank"))
addy <- 50
df <- df[is.finite(df$value), ]
desired_order <- c("igsea_twoweight_rank",  "gsea_rank", "plage_notnorm_rank", "zscore_notnorm_rank", "ssgsea_notnorm_rank", "gsva_notnorm_Gaussian_rank", "fgsea_rank", "fgseamulti_rank", "blitzgsea_rank")
df$variable <- factor(df$variable, levels = desired_order)
p <- ggplot(df, aes(x = variable, y = value, fill = variable)) +
  geom_boxplot(color = "black", size = 0.5, outlier.color = "red", outlier.size = 3) +  
  scale_fill_manual(values = nature_colors) +
  labs(title = "Boxplot Example",
       x = "Group",
       y = "Value") +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "none"  
  ) 
ggsave("./disease/disease_rank_filter_整体筛选.pdf", plot = p, device = "pdf", width = 10, height = 10)



df <- as.data.table(dataframe)[,10:18]
df <- data.table::melt(df)
comparisons <- list(c("igsea_twoweight_p", "gsea_p"), c("igsea_twoweight_p", "fgsea_p"), c("igsea_twoweight_p", "fgseamulti_p"),
                    c("igsea_twoweight_p", "zscore_notnorm_p"), c("igsea_twoweight_p", "plage_notnorm_p"),c("igsea_twoweight_p", "ssgsea_notnorm_p"), c("igsea_twoweight_p", "gsva_notnorm_Gaussian_p"))
addy <- 0.2
df <- df[is.finite(df$value), ]
desired_order <- c("igsea_twoweight_p",  "gsea_p", "plage_notnorm_p", "zscore_notnorm_p", "ssgsea_notnorm_p", "gsva_notnorm_Gaussian_p", "fgsea_p", "fgseamulti_p", "blitzgsea_p")
df$variable <- factor(df$variable, levels = desired_order)
p <- ggplot(df, aes(x = variable, y = value, fill = variable)) +
  geom_boxplot(color = "black", size = 0.5, outlier.color = "red", outlier.size = 3) +  
  scale_fill_manual(values = nature_colors) +
  labs(title = "Boxplot Example",
       x = "Group",
       y = "Value") +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "none"  
  )
ggsave("./disease/disease_p_filter_整体筛选.pdf", plot = p, device = "pdf", width = 10, height = 10)



#target
alpha <- 0.05
signif_ratio <- sapply(dataframe[10:18], function(p) mean(p < alpha, na.rm = TRUE))

df <- as.data.frame(signif_ratio)
df$method <- rownames(df)
df$not_signif_ratio <- 1-df$signif_ratio
melted_long <- melt(df, id.vars = "method", measure.vars = c("signif_ratio", "not_signif_ratio"), variable.name = "Significance", value.name = "Ratio")
# melted_long$Significance <- factor(melted_long$Significance, levels = c("signif_ratio","not_signif_ratio"))
melted_long$Significance <- factor(melted_long$Significance, levels = c("not_signif_ratio","signif_ratio"))
desired_order <- c("igsea_twoweight_p",  "gsea_p", "plage_notnorm_p", "zscore_notnorm_p", "ssgsea_notnorm_p", "gsva_notnorm_Gaussian_p", "fgsea_p", "fgseamulti_p", "blitzgsea_p")
melted_long$method <- factor(melted_long$method, levels = desired_order)
p <- ggplot(melted_long, aes(x = method, y = Ratio, fill = Significance)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("not_signif_ratio" = "grey","signif_ratio" = "#F39B7F"), 
                    labels = c("Not Significant" , "Significant")) +
  labs(title = "Proportion of Significant and Non-Significant p-values",
       x = "Algorithm",
       y = "Proportion") +
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
  )
ggsave("./disease/disease_p_percent_filter_整体筛选.pdf", plot = p, device = "pdf", width = 10, height = 10)


####recover-addplot####
# dataframe1 <- data.frame(
#   igsea_twoweight_rank = igsea_twoweight_rank,
#   gsea_rank = gsea_rank,
#   fgsea_rank = fgsea_rank,
#   fgseamulti_rank = fgseamulti_rank,
#   # zscore_norm_rank = zscore_norm_rank,
#   # plage_norm_rank = plage_norm_rank,
#   # ssgsea_norm_rank = ssgsea_norm_rank,
#   # gsva_norm_Gaussian_rank = gsva_norm_Gaussian_rank,
#   zscore_notnorm_rank = zscore_notnorm_rank,
#   plage_notnorm_rank = plage_notnorm_rank,
#   ssgsea_notnorm_rank = ssgsea_notnorm_rank,
#   gsva_notnorm_Gaussian_rank = gsva_notnorm_Gaussian_rank
# )
# dataframe2 <- data.frame(
#   igsea_twoweight_p = igsea_twoweight_p,
#   gsea_p = gsea_p,
#   fgsea_p = fgsea_p,
#   fgseamulti_p = fgseamulti_p,
#   # zscore_norm_p = zscore_norm_p,
#   # plage_norm_p = plage_norm_p,
#   # ssgsea_norm_p = ssgsea_norm_p,
#   # gsva_norm_Gaussian_p = gsva_norm_Gaussian_p,
#   zscore_notnorm_p = zscore_notnorm_p,
#   plage_notnorm_p = plage_notnorm_p,
#   ssgsea_notnorm_p = ssgsea_notnorm_p,
#   gsva_notnorm_Gaussian_p = gsva_notnorm_Gaussian_p
# )
dataframe <- cbind(dataframe1,dataframe2)

dataframe <- dataframe %>%
  filter(if_any(1:9, ~ . < 50))
dataframe <- dataframe %>%
  filter(if_any(10:18, ~ . < 0.05))

df <- dataframe[,10:18]
# sig_data <- apply(df, 2, function(x) {
#   return(sum(as.numeric(x)<=0.05))
# })
# sig_data <- data.frame(
#   category = names(sig_data),
#   count = sig_data
# )
# ggplot(sig_data, aes(x = category, y = count)) +
#   geom_bar(stat = "identity") +  # 使用 stat = "identity" 来直接用 count 数值绘图
#   theme_minimal() +
#   theme(
#     panel.grid = element_blank(),  
#     panel.background = element_blank(),  
#     axis.line = element_line(color = "black"),  
#     axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
#     axis.title = element_text(size = 14, face = "bold"),  
#     plot.title = element_text(size = 16, face = "bold", hjust = 0.5)  
#   )+
#   labs(title = "Bar Plot from Vector", x = "Category", y = "Count")


library(ggplot2)
library(reshape2)  
long_df <- data.table::melt(df)
desired_order <- c("igsea_twoweight_p",  "gsea_p", "plage_notnorm_p", "zscore_notnorm_p", "ssgsea_notnorm_p", "gsva_notnorm_Gaussian_p", "fgsea_p", "fgseamulti_p", "blitzgsea_p")
long_df$variable <- factor(long_df$variable, levels = desired_order)

p <- ggplot(long_df, aes(x = value, fill = variable)) + 
  geom_density(alpha = 0.5) +  
  facet_wrap(~variable, scales = "free") +  
  theme_minimal() +
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)  
  )+
  labs(title = "Probability Density Distribution by Column", x = "Value", y = "Density")
ggsave("./disease/disease_p_density_filter_整体筛选.pdf", plot = p, device = "pdf", width = 10, height = 10)
ggsave("./disease/disease_p_density.pdf", plot = p, device = "pdf", width = 10, height = 10)


#recover
#p整体的均值
gsea_p <- gsea$NOM.p.val

blitzGSEA_p <- blitzgsea$pval

igsea_p <- igsea_twoweight$p.vals

fgsea_p <- fgsea$pval

fgseamulti_p <- fgseamulti$pval

zscore_p <- zscore_notnorm$P.Value

plage_p <- plage_notnorm$P.Value

ssgsea_p <- ssgsea_notnorm$P.Value

gsva_p <- gsva_notnorm_Gaussian$P.Value

df <- data.frame(iGSEA=igsea_p,blitzGSEA = blitzGSEA_p,GSEA=as.numeric(gsea_p),FGSEA=fgsea_p,FGSEAMULTI=fgseamulti_p,zscore=zscore_p,PLAGE=plage_p,ssGSEA=ssgsea_p,GSVA=gsva_p)
long_df <- melt(df)
desired_order <- c("iGSEA", "GSEA", "PLAGE", "zscore", "ssGSEA", "GSVA", "FGSEA", "FGSEAMULTI", "blitzGSEA")
long_df$variable <- factor(long_df$variable, levels = desired_order)
p <- ggplot(long_df, aes(x = value, color = variable)) +
  geom_density() +
  facet_wrap(~variable, scales = "free") +
  labs(title = "Density Plots by Variable", x = "Value", y = "Density") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  scale_color_manual(values = nature_colors)+
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )


####rank-p ####
# dataset1 <- data.frame(name=rep("KS-GSEA",length(igsea_twoweight_rank)) ,rank=igsea_twoweight_rank,p=igsea_twoweight_p)
# dataset2 <- data.frame(name=rep("GSEA",length(igsea_twoweight_rank)) ,rank=gsea_rank,p=gsea_p)
# dataset3 <- data.frame(name=rep("FGSEA",length(igsea_twoweight_rank)) ,rank=fgsea_rank,p=fgsea_p)
# dataset4 <- data.frame(name=rep("FGSEAMULTI",length(igsea_twoweight_rank)) ,rank=fgseamulti_rank,p=fgseamulti_p)
# dataset5 <- data.frame(name=rep("plage",length(igsea_twoweight_rank)) ,rank=plage_notnorm_rank,p=plage_notnorm_p)
# dataset6 <- data.frame(name=rep("zscore",length(igsea_twoweight_rank)) ,rank=zscore_notnorm_rank,p=zscore_notnorm_p)
# dataset7 <- data.frame(name=rep("ssGSEA",length(igsea_twoweight_rank)) ,rank=ssgsea_notnorm_rank,p=ssgsea_notnorm_p)
# dataset8 <- data.frame(name=rep("GSVA",length(igsea_twoweight_rank)) ,rank=gsva_notnorm_Gaussian_rank,p=gsva_notnorm_Gaussian_p)
# df <- rbind(dataset1,dataset2,dataset3,dataset4,dataset5,dataset6,dataset7,dataset8)
# # df <- melt(df)
# # ggplot(df, aes(x = rank, y = p, fill = name)) +
# #   geom_point(shape = 21, color = "black", stroke = 1, alpha = 0.8) +  
# #   theme_minimal() +  
# #   theme(
# #     panel.grid = element_blank(),  
# #     panel.background = element_blank(),  
# #     axis.line = element_line(color = "black"),  
# #     axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
# #     axis.title = element_text(size = 14, face = "bold"),  
# #     plot.title = element_text(size = 16, face = "bold", hjust = 0.5)  
# #   )
# 
# ggplot(df, aes(x = rank, y = p, fill = name)) + 
#   geom_point(shape = 21, color = "black", stroke = 1, alpha = 0.8) +  
#   theme_minimal() +  
#   theme(
#     panel.grid = element_blank(),  
#     panel.background = element_blank(),  
#     axis.line = element_line(color = "black"),  
#     axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
#     axis.title = element_text(size = 14, face = "bold"),  
#     plot.title = element_text(size = 16, face = "bold", hjust = 0.5)  
#   ) +
#   facet_wrap(~ name)  


library(ggplot2)


dataset1 <- data.frame(name=rep("iGSEA",length(igsea_twoweight_rank)), rank=igsea_twoweight_rank, p=igsea_twoweight_p)
dataset2 <- data.frame(name=rep("blitzGSEA",length(igsea_twoweight_rank)), rank=blitzgsea_rank, p=as.numeric(blitzgsea_p))
dataset3 <- data.frame(name=rep("GSEA",length(igsea_twoweight_rank)), rank=gsea_rank, p=as.numeric(gsea_p))
dataset4 <- data.frame(name=rep("FGSEA",length(igsea_twoweight_rank)), rank=fgsea_rank, p=fgsea_p)
dataset5 <- data.frame(name=rep("FGSEAMULTI",length(igsea_twoweight_rank)), rank=fgseamulti_rank, p=fgseamulti_p)
dataset6 <- data.frame(name=rep("PLAGE",length(igsea_twoweight_rank)), rank=plage_notnorm_rank, p=plage_notnorm_p)
dataset7 <- data.frame(name=rep("zscore",length(igsea_twoweight_rank)), rank=zscore_notnorm_rank, p=zscore_notnorm_p)
dataset8 <- data.frame(name=rep("ssGSEA",length(igsea_twoweight_rank)), rank=ssgsea_notnorm_rank, p=ssgsea_notnorm_p)
dataset9 <- data.frame(name=rep("GSVA",length(igsea_twoweight_rank)), rank=gsva_notnorm_Gaussian_rank, p=gsva_notnorm_Gaussian_p)


df <- rbind(dataset1, dataset2, dataset3, dataset4, dataset5, dataset6, dataset7, dataset8, dataset9)

desired_order <- c("iGSEA", "GSEA", "PLAGE", "zscore", "ssGSEA", "GSVA", "FGSEA", "FGSEAMULTI", "blitzGSEA")
df$name <- factor(df$name, levels = desired_order)
p <- ggplot(df, aes(x = rank, y = p, fill = name)) + 
  geom_point(shape = 21, color = "black", stroke = 1, alpha = 0.8) +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)  
  ) + 
  facet_wrap(~ name, nrow = 1, ncol = 9) 

####准确率####
alpha <- 0.05
results_df <- gsea
split_results <- split(results_df, results_df$datasetname)

pathway_p <- c()
accurrary <- c()
sensitivity <- c()
specificity <- c()

target_significant_count <- 0  
other_not_significant_count <- 0  
correct_count <- 0  
total_count <- 0
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$NOM.p.val))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$NOM.p.val))
  target_p <- dataset_results %>%
    filter(GS == targetpathway) %>%
    pull(NOM.p.val) %>%
    as.numeric()
  other_p <- dataset_results %>%
    filter(GS != targetpathway) %>%
    pull(NOM.p.val) %>%
    as.numeric()
  target_p <- target_p[!is.na(target_p)]
  other_p <- other_p[!is.na(other_p)]
  target_significant_count <- sum(target_p <= alpha)
  other_not_significant_count <- sum(other_p > alpha)
  correct_count <- target_significant_count + other_not_significant_count
  total_count <- length(target_p) + length(other_p)
  accurrary[i] <- correct_count/total_count
  sensitivity[i] <- target_significant_count/length(target_p)
  specificity[i] <- other_not_significant_count/(sum(other_p <= alpha) + other_not_significant_count)
}
gsea_p <- pathway_p
gsea_accurrary <- accurrary
gsea_sensitivity <- sensitivity
gsea_specificity <- specificity


results_df <- blitzgsea
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))
  target_p <- dataset_results %>%
    filter(GS == targetpathway) %>%
    pull(pval) %>%
    as.numeric()
  other_p <- dataset_results %>%
    filter(GS != targetpathway) %>%
    pull(pval) %>%
    as.numeric()
  target_p <- target_p[!is.na(target_p)]
  other_p <- other_p[!is.na(other_p)]
  target_significant_count <- sum(target_p <= alpha)
  other_not_significant_count <- sum(other_p > alpha)
  correct_count <- target_significant_count + other_not_significant_count
  total_count <- length(target_p) + length(other_p)
  accurrary[i] <- correct_count/total_count
  sensitivity[i] <- target_significant_count/length(target_p)
  specificity[i] <- other_not_significant_count/(sum(other_p <= alpha) + other_not_significant_count)
}
blitzgsea_p <- pathway_p
blitzgsea_accurrary <- accurrary
blitzgsea_sensitivity <- sensitivity
blitzgsea_specificity <- specificity



results_df <- igsea_twoweight
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$p.vals))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$p.vals))
  target_p <- dataset_results %>%
    filter(GS == targetpathway) %>%
    pull(p.vals) %>%
    as.numeric()
  other_p <- dataset_results %>%
    filter(GS != targetpathway) %>%
    pull(p.vals) %>%
    as.numeric()
  target_p <- target_p[!is.na(target_p)]
  other_p <- other_p[!is.na(other_p)]
  target_significant_count <- sum(target_p <= alpha)
  other_not_significant_count <- sum(other_p > alpha)
  correct_count <- target_significant_count + other_not_significant_count
  total_count <- length(target_p) + length(other_p)
  accurrary[i] <- correct_count/total_count
  sensitivity[i] <- target_significant_count/length(target_p)
  specificity[i] <- other_not_significant_count/(sum(other_p <= alpha) + other_not_significant_count)
}
igsea_twoweight_p <- pathway_p
igsea_twoweight_accurrary <- accurrary
igsea_twoweight_sensitivity <- sensitivity
igsea_twoweight_specificity <- specificity


results_df <- fgsea
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))
  target_p <- dataset_results %>%
    filter(GS == targetpathway) %>%
    pull(pval) %>%
    as.numeric()
  other_p <- dataset_results %>%
    filter(GS != targetpathway) %>%
    pull(pval) %>%
    as.numeric()
  target_p <- target_p[!is.na(target_p)]
  other_p <- other_p[!is.na(other_p)]
  target_significant_count <- sum(target_p <= alpha)
  other_not_significant_count <- sum(other_p > alpha)
  correct_count <- target_significant_count + other_not_significant_count
  total_count <- length(target_p) + length(other_p)
  accurrary[i] <- correct_count/total_count
  sensitivity[i] <- target_significant_count/length(target_p)
  specificity[i] <- other_not_significant_count/(sum(other_p <= alpha) + other_not_significant_count)
}
fgsea_p <- pathway_p
fgsea_accurrary <- accurrary
fgsea_sensitivity <- sensitivity
fgsea_specificity <- specificity

results_df <- fgseamulti
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$pval))
  target_p <- dataset_results %>%
    filter(GS == targetpathway) %>%
    pull(pval) %>%
    as.numeric()
  other_p <- dataset_results %>%
    filter(GS != targetpathway) %>%
    pull(pval) %>%
    as.numeric()
  target_p <- target_p[!is.na(target_p)]
  other_p <- other_p[!is.na(other_p)]
  target_significant_count <- sum(target_p <= alpha)
  other_not_significant_count <- sum(other_p > alpha)
  correct_count <- target_significant_count + other_not_significant_count
  total_count <- length(target_p) + length(other_p)
  accurrary[i] <- correct_count/total_count
  sensitivity[i] <- target_significant_count/length(target_p)
  specificity[i] <- other_not_significant_count/(sum(other_p <= alpha) + other_not_significant_count)
}
fgseamulti_p <- pathway_p
fgseamulti_accurrary <- accurrary
fgseamulti_sensitivity <- sensitivity
fgseamulti_specificity <- specificity

results_df <- zscore_notnorm
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))
  target_p <- dataset_results %>%
    filter(GS == targetpathway) %>%
    pull(P.Value) %>%
    as.numeric()
  other_p <- dataset_results %>%
    filter(GS != targetpathway) %>%
    pull(P.Value) %>%
    as.numeric()
  target_p <- target_p[!is.na(target_p)]
  other_p <- other_p[!is.na(other_p)]
  target_significant_count <- sum(target_p <= alpha)
  other_not_significant_count <- sum(other_p > alpha)
  correct_count <- target_significant_count + other_not_significant_count
  total_count <- length(target_p) + length(other_p)
  accurrary[i] <- correct_count/total_count
  sensitivity[i] <- target_significant_count/length(target_p)
  specificity[i] <- other_not_significant_count/(sum(other_p <= alpha) + other_not_significant_count)
}
zscore_notnorm_p <- pathway_p
zscore_notnorm_accurrary <- accurrary
zscore_notnorm_sensitivity <- sensitivity
zscore_notnorm_specificity <- specificity

results_df <- plage_notnorm
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))
  target_p <- dataset_results %>%
    filter(GS == targetpathway) %>%
    pull(P.Value) %>%
    as.numeric()
  other_p <- dataset_results %>%
    filter(GS != targetpathway) %>%
    pull(P.Value) %>%
    as.numeric()
  target_p <- target_p[!is.na(target_p)]
  other_p <- other_p[!is.na(other_p)]
  target_significant_count <- sum(target_p <= alpha)
  other_not_significant_count <- sum(other_p > alpha)
  correct_count <- target_significant_count + other_not_significant_count
  total_count <- length(target_p) + length(other_p)
  accurrary[i] <- correct_count/total_count
  sensitivity[i] <- target_significant_count/length(target_p)
  specificity[i] <- other_not_significant_count/(sum(other_p <= alpha) + other_not_significant_count)
}
plage_notnorm_p <- pathway_p
plage_notnorm_accurrary <- accurrary
plage_notnorm_sensitivity <- sensitivity
plage_notnorm_specificity <- specificity

results_df <- ssgsea_notnorm
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))
  target_p <- dataset_results %>%
    filter(GS == targetpathway) %>%
    pull(P.Value) %>%
    as.numeric()
  other_p <- dataset_results %>%
    filter(GS != targetpathway) %>%
    pull(P.Value) %>%
    as.numeric()
  target_p <- target_p[!is.na(target_p)]
  other_p <- other_p[!is.na(other_p)]
  target_significant_count <- sum(target_p <= alpha)
  other_not_significant_count <- sum(other_p > alpha)
  correct_count <- target_significant_count + other_not_significant_count
  total_count <- length(target_p) + length(other_p)
  accurrary[i] <- correct_count/total_count
  sensitivity[i] <- target_significant_count/length(target_p)
  specificity[i] <- other_not_significant_count/(sum(other_p <= alpha) + other_not_significant_count)
}
ssgsea_notnorm_p <- pathway_p
ssgsea_notnorm_accurrary <- accurrary
ssgsea_notnorm_sensitivity <- sensitivity
ssgsea_notnorm_specificity <- specificity

results_df <- gsva_notnorm_Gaussian
split_results <- split(results_df, results_df$datasetname)
pathway_p <- c()
for (i in seq(dataname)) {
  dataset_results <- split_results[[dataname[i]]]
  given_geo <- dataset_results$datasetname[1]
  targetpathway <- data %>%
    filter(GEO == given_geo) %>%
    dplyr::select(`Disease/Target pathway`)
  targetpathway <- targetpathway %>% pull(`Disease/Target pathway`)
  pathway_p[i] <- ifelse(length(as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))==0, NA,
                         as.numeric(dataset_results[dataset_results$GS == targetpathway, ]$P.Value))
  target_p <- dataset_results %>%
    filter(GS == targetpathway) %>%
    pull(P.Value) %>%
    as.numeric()
  other_p <- dataset_results %>%
    filter(GS != targetpathway) %>%
    pull(P.Value) %>%
    as.numeric()
  target_p <- target_p[!is.na(target_p)]
  other_p <- other_p[!is.na(other_p)]
  target_significant_count <- sum(target_p <= alpha)
  other_not_significant_count <- sum(other_p > alpha)
  correct_count <- target_significant_count + other_not_significant_count
  total_count <- length(target_p) + length(other_p)
  accurrary[i] <- correct_count/total_count
  sensitivity[i] <- target_significant_count/length(target_p)
  specificity[i] <- other_not_significant_count/(sum(other_p <= alpha) + other_not_significant_count)
}
gsva_notnorm_Gaussian_p <- pathway_p
gsva_notnorm_accurrary <- accurrary
gsva_notnorm_sensitivity <- sensitivity
gsva_notnorm_specificity <- specificity




dataframe_accurrary <- data.frame(
  igsea_twoweight_accurrary = igsea_twoweight_accurrary,
  blitzgsea_accurrary = blitzgsea_accurrary,
  gsea_accurrary = gsea_accurrary,
  fgsea_accurrary = fgsea_accurrary,
  fgseamulti_accurrary = fgseamulti_accurrary,
  zscore_notnorm_accurrary = zscore_notnorm_accurrary,
  plage_notnorm_accurrary = plage_notnorm_accurrary,
  ssgsea_notnorm_accurrary = ssgsea_notnorm_accurrary,
  gsva_notnorm_accurrary = gsva_notnorm_accurrary
)

dataframe_sensitivity <- data.frame(
  igsea_twoweight_sensitivity = igsea_twoweight_sensitivity,
  blitzgsea_sensitivity = blitzgsea_sensitivity,
  gsea_sensitivity = gsea_sensitivity,
  fgsea_sensitivity = fgsea_sensitivity,
  fgseamulti_sensitivity = fgseamulti_sensitivity,
  zscore_notnorm_sensitivity = zscore_notnorm_sensitivity,
  plage_notnorm_sensitivity = plage_notnorm_sensitivity,
  ssgsea_notnorm_sensitivity = ssgsea_notnorm_sensitivity,
  gsva_notnorm_sensitivity = gsva_notnorm_sensitivity
)

dataframe_specificity <- data.frame(
  igsea_twoweight_specificity = igsea_twoweight_specificity,
  blitzgsea_specificity = blitzgsea_specificity,
  gsea_specificity = gsea_specificity,
  fgsea_specificity = fgsea_specificity,
  fgseamulti_specificity = fgseamulti_specificity,
  zscore_notnorm_specificity = zscore_notnorm_specificity,
  plage_notnorm_specificity = plage_notnorm_specificity,
  ssgsea_notnorm_specificity = ssgsea_notnorm_specificity,
  gsva_notnorm_specificity = gsva_notnorm_specificity
)
df <- data.table::melt(dataframe_accurrary)
# df <- data.table::melt(dataframe_specificity)
# df <- data.table::melt(dataframe_sensitivity)
nature_colors <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", 
                   "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85", "#2E2F31","#E69F00","#009E73", 
                   "#56B4E9", "#D55E00", "#CC79A7", "#999999", "#0072B2" ,
                   "#8B0000", "#8A2BE2", "#5F9EA0", "#FF1493", "#00CED1", "#FFD700") #"#56B4E9""#F0E442"
desired_order <- c("igsea_twoweight_accurrary",  "gsea_accurrary", "plage_notnorm_accurrary", "zscore_notnorm_accurrary", "ssgsea_notnorm_accurrary", "gsva_notnorm_accurrary", "fgsea_accurrary", "fgseamulti_accurrary", "blitzgsea_accurrary")
# desired_order <- c("igsea_twoweight_specificity",  "gsea_specificity", "plage_notnorm_specificity", "zscore_notnorm_specificity", "ssgsea_notnorm_specificity", "gsva_notnorm_specificity", "fgsea_specificity", "fgseamulti_specificity", "blitzgsea_specificity")
# desired_order <- c("igsea_twoweight_sensitivity",  "gsea_sensitivity", "plage_notnorm_sensitivity", "zscore_notnorm_sensitivity", "ssgsea_notnorm_sensitivity", "gsva_notnorm_sensitivity", "fgsea_sensitivity", "fgseamulti_sensitivity", "blitzgsea_sensitivity")
df$variable <- factor(df$variable, levels = desired_order)
p <- ggplot(df, aes(x = variable, y = value, fill = variable)) +
  geom_boxplot(color = "black", size = 0.5, outlier.color = "red", outlier.size = 3) +  
  scale_fill_manual(values = nature_colors) +
  labs(title = "Boxplot Example",
       x = "Group",
       y = "Value") +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "none"  
  )
####LUSC LUAD####
rm(list=ls())
library(GEOquery)
source("./sourcedocument_igsea.R")
GEO_accession <- "GSE159857"
datasets_name <- "GSE159857"

GEO <- getGEO(GEO_accession, getGPL = T, destdir = ".")
group <- pData(GEO[[1]])
library(readxl)
library(GEOquery)

exp_data <- read_excel("./lung/GSE159857_REZ.July2017.coding_genes.qn.submission.xls")

head(exp_data[, 1:5])
exp_data <- as.data.frame(exp_data)
exp_data <- exp_data[!duplicated(exp_data$`GeneSymbol`),]
rownames(exp_data) <- exp_data[[1]]
exp_data <- exp_data[, -1]  

table(group$source_name_ch1)

LUAD_samples <- group$title[group$source_name_ch1 == "Tumor.Adenoma"]
LUSC_samples <- group$title[group$source_name_ch1 == "Tumor.Squamus"]

samples_to_use <- c(as.character(LUAD_samples), as.character(LUSC_samples))

intersect(samples_to_use, colnames(exp_data))  
exp_selected <- exp_data[, samples_to_use]


conditions = data.frame(sample=colnames(exp_selected),
                        group=factor(ifelse(colnames(exp_selected) %in% LUSC_samples,"SQ","AD"),
                                     levels = c("AD","SQ"))) %>%
  column_to_rownames("sample") 

datacounts <- exp_selected
group <- conditions

#KEGG
mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
mdb_kegg = mdb_c2 [grep("^KEGG",mdb_c2 $gs_name),]
geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)
geneset_kegg<-lapply(geneset, unique)

geneset <- geneset_kegg

wd = getwd()
datasetname <- "GSE159857"
sigma.correction="GeneCluster"
method = "twoweight"  
datatype="no"

max(datacounts)
min(datacounts)
# datacounts <- dataclean(datacounts,group)
if(datatype=="norm&log"){
  
  head(datacounts)
  datacounts<-norm.rnaseq(datacounts)
  head(datacounts)
}else if(datatype=="log"){
  datacounts<-log2(datacounts+1)
}else if(datatype=="norm"){
  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
}else if(datatype=="no"){
  
}else{
  warning("datatype should be norm&log or log or no")
}

datacounts<-drop_gene(datacounts)


gene.labels <- rownames(datacounts)
datacounts <- as.matrix(datacounts)


class.v<-numeric()
for (i in 1:length(group$group)) {
  if(group$group[i]==group$group[1])
    class.v[i]<-0
  else
    class.v[i]<-1
}

if(levels(group$group)[1]==group$group[1]){
  reverse.sign <- TRUE
}else{
  reverse.sign <- FALSE
}

geneset <- lapply(geneset, unique)
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)


datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)
a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
a_plot <- a[1:30,]

ggplot(a_plot, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "iGSEA") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )
ggsave("./lung/GSE159857-NES2.pdf", device = "pdf", width = 12, height = 12)




GEO_accession <- "GSE198238"
datasets_name <- "GSE198238"
target_pathway <- 'KEGG_NON_SMALL_CELL_LUNG_CANCER'

GEO <- getGEO(GEO_accession, getGPL = T, destdir = ".")
exp0 <- exprs(GEO[[1]])
exp0 <- as.data.frame(exp0)
exp0$ID <- rownames(exp0)
gpl <- fData(GEO[[1]])
gpl$'ensembl_transcript_id' <- sapply(strsplit(as.character(gpl$gene_assignment), " // "), `[`, 1)
gpl$'Gene Symbol' <- sapply(strsplit(as.character(gpl$gene_assignment), " // "), `[`, 2)

# library(biomaRt)
# mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
# transcript_ids <- sapply(strsplit(as.character(gpl$gene_assignment), " // "), `[`, 1)
# result <- getBM(
#   attributes = c("ensembl_transcript_id", "ensembl_gene_id", "external_gene_name"),
#   filters = "ensembl_transcript_id",
#   values = transcript_ids,
#   mart = mart
# )


# gpl <- gpl[,c("ensembl_transcript_id","Gene Symbol")]
# gpl <- gpl[!is.na(gpl$'Gene Symbol'), ]
# gpl_annotated <- merge(gpl, result,
#                        by = "ensembl_transcript_id",
#                        all.x = TRUE) 

# library(biomaRt)
# mart <- useMart("ensembl","hsapiens_gene_ensembl")
# dataset = listDatasets(mart)
# mydataset = useDataset("hsapiens_gene_ensembl",mart = mart)
# hg_symbols <- getBM(attributes=c('ensembl_transcript_id','external_gene_name'), 
#                     filters = 'ensembl_transcript_id', values = gpl$'ensembl_transcript_id', mart = mydataset)
# hg_symbols <- hg_symbols[which(hg_symbols$external_gene_name != ""),]
# hg_symbols <- hg_symbols[!duplicated(hg_symbols$ensembl_transcript_id),] 
# rownames(hg_symbols) <- hg_symbols$ensembl_transcript_id


exp1 <- merge(exp0,gpl,by.x='ID',by.y='ID')
exp2 <- subset(exp1,exp1$`Gene Symbol`!='')
exp3 <- exp2[!duplicated(exp2$`Gene Symbol`),]
rownames(exp3) <- exp3$`Gene Symbol`
exp.matrix <- exp3[,grepl("GSM",colnames(exp3))]
exp.matrix2 <- exp.matrix[!grepl("///",rownames(exp.matrix)),]
expressions <- exp.matrix2 %>% mutate_all(as.numeric)

equal_rows <- apply(expressions, 1, function(row) length(unique(row)) == 1)
expressions <- expressions[!equal_rows, ]
expressions <- expressions %>% mutate_all(as.numeric)

group <- pData(GEO[[1]])
group$"histology:ch1"
AD_name <- group[grepl('^LUAD',group$"histology:ch1"),] %>% rownames()
SQ_name <- group[grepl('^LUSC', group$"histology:ch1"), ] %>% rownames()

AD <- expressions[,AD_name]
AD[is.na(AD)] <- rowMeans(AD, na.rm = TRUE)[row(AD)[is.na(AD)]]
SQ <- expressions[,SQ_name]
SQ[is.na(SQ)] <- rowMeans(SQ, na.rm = TRUE)[row(SQ)[is.na(SQ)]]
dat <-  cbind(SQ,AD)

equal_rows <- apply(dat, 1, function(row) length(unique(row)) == 1)
dat <- dat[!equal_rows, ]
dat <- dat %>% mutate_all(as.numeric)
counts <- dat


conditions = data.frame(sample=colnames(counts),
                        group=factor(ifelse(colnames(counts) %in% SQ_name,"Exp","Con"),
                                     levels = c("Con","Exp"))) %>%
  column_to_rownames("sample") 


datacounts <- expressions
group <- conditions

# igsea_cor_notlog_chip_notnorm <- pluscode.igsea.geneset(datacounts, group, geneset_chip ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="no")

# datasetdata <- merge(igsea_cor_notlog_chip_notnorm$igsea_neg, igsea_cor_notlog_chip_notnorm$igsea_pos, by = c( "GS"))
# index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
# neg_result<-datasetdata[which(index == -1),1:15]
# pos_result<-datasetdata[which(index == 1),c(1,16:29)]
# neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
# pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
# neg_result
# pos_result


datacounts
group

#KEGG
mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
mdb_kegg = mdb_c2 [grep("^KEGG",mdb_c2 $gs_name),]
geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)
geneset_kegg<-lapply(geneset, unique)

geneset <- geneset_kegg

wd = getwd()
datasetname <- "GSE198238"
sigma.correction="GeneCluster"
method = "twoweight"  #"oneweight" "noweight"
datatype="no"

max(datacounts)
min(datacounts)
# datacounts <- dataclean(datacounts,group)
if(datatype=="norm&log"){
  
  head(datacounts)
  datacounts<-norm.rnaseq(datacounts)
  head(datacounts)
}else if(datatype=="log"){
  datacounts<-log2(datacounts+1)
}else if(datatype=="norm"){
  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
}else if(datatype=="no"){
  
}else{
  warning("datatype should be norm&log or log or no")
}

datacounts<-drop_gene(datacounts)


gene.labels <- rownames(datacounts)
datacounts <- as.matrix(datacounts)


class.v<-numeric()
for (i in 1:length(group$group)) {
  if(group$group[i]==group$group[1])
    class.v[i]<-0
  else
    class.v[i]<-1
}

if(levels(group$group)[1]==group$group[1]){
  reverse.sign <- TRUE
}else{
  reverse.sign <- FALSE
}

geneset <- lapply(geneset, unique)
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)


datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)
a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
a_plot <- a[1:30,]


ggplot(a_plot, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "iGSEA") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )
ggsave("./lung/GSE198238-NES2.pdf", device = "pdf", width = 12, height = 12)



####GSE127465_RAW#####
library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)
# library(ProjecTILs)
# library(monocle3)

#patient1 tissue1
GSM3635278_human_p1t1 = read.table("./lung/GSE127465_RAW/GSM3635278_human_p1t1_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p1t1 <- t(GSM3635278_human_p1t1)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p1t1 <- filter(GSE127465_human_cell_metadata, Library=="p1t1") #filtering cells
rownames(GSE127465_human_cell_metadata_p1t1) <- GSE127465_human_cell_metadata_p1t1$Barcode
GSM3635278_human_p1t1_exprs = GSM3635278_human_p1t1[,rownames(GSE127465_human_cell_metadata_p1t1)]

#add metadata
GSM3635278_human_p1t1_seu = CreateSeuratObject(counts =GSM3635278_human_p1t1_exprs)   
GSM3635278_human_p1t1_seu <- AddMetaData(GSM3635278_human_p1t1_seu, GSE127465_human_cell_metadata_p1t1$Total.counts, col.name = "Total.counts")
GSM3635278_human_p1t1_seu <- AddMetaData(GSM3635278_human_p1t1_seu, GSE127465_human_cell_metadata_p1t1$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p1t1_seu <- AddMetaData(GSM3635278_human_p1t1_seu, GSE127465_human_cell_metadata_p1t1$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p1t1_seu <- AddMetaData(GSM3635278_human_p1t1_seu, "S1P1", col.name = "Patient")
GSM3635278_human_p1t1_seu <- AddMetaData(GSM3635278_human_p1t1_seu, "squamous cell carcinoma", col.name = "Subtype")
GSM3635278_human_p1t1_seu <- AddMetaData(GSM3635278_human_p1t1_seu, "II", col.name = "Stage")
GSM3635278_human_p1t1_seu <- AddMetaData(GSM3635278_human_p1t1_seu, "M", col.name = "Gender")
GSM3635278_human_p1t1_seu <- AddMetaData(GSM3635278_human_p1t1_seu, "GSE127465", col.name = "Study")
#continue for the remaining samples
GSM3635278_human_p1t2 = read.table("./lung/GSE127465_RAW/GSM3635279_human_p1t2_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p1t2 <- t(GSM3635278_human_p1t2)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p1t2 <- filter(GSE127465_human_cell_metadata, Library=="p1t2") #filtering cells
rownames(GSE127465_human_cell_metadata_p1t2) <- GSE127465_human_cell_metadata_p1t2$Barcode
GSM3635278_human_p1t2_exprs = GSM3635278_human_p1t2[,rownames(GSE127465_human_cell_metadata_p1t2)]

#add metadata
GSM3635278_human_p1t2_seu = CreateSeuratObject(counts =GSM3635278_human_p1t2_exprs)   
GSM3635278_human_p1t2_seu <- AddMetaData(GSM3635278_human_p1t2_seu, GSE127465_human_cell_metadata_p1t2$Total.counts, col.name = "Total.counts")
GSM3635278_human_p1t2_seu <- AddMetaData(GSM3635278_human_p1t2_seu, GSE127465_human_cell_metadata_p1t2$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p1t2_seu <- AddMetaData(GSM3635278_human_p1t2_seu, GSE127465_human_cell_metadata_p1t2$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p1t2_seu <- AddMetaData(GSM3635278_human_p1t2_seu, "S2P1", col.name = "Patient")
GSM3635278_human_p1t2_seu <- AddMetaData(GSM3635278_human_p1t2_seu, "squamous cell carcinoma", col.name = "Subtype")
GSM3635278_human_p1t2_seu <- AddMetaData(GSM3635278_human_p1t2_seu, "II", col.name = "Stage")
GSM3635278_human_p1t2_seu <- AddMetaData(GSM3635278_human_p1t2_seu, "M", col.name = "Gender")
GSM3635278_human_p1t2_seu <- AddMetaData(GSM3635278_human_p1t2_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p1t3 = read.table("./lung/GSE127465_RAW/GSM3635280_human_p1t3_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p1t3 <- t(GSM3635278_human_p1t3)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p1t3 <- filter(GSE127465_human_cell_metadata, Library=="p1t3") #filtering cells
rownames(GSE127465_human_cell_metadata_p1t3) <- GSE127465_human_cell_metadata_p1t3$Barcode
GSM3635278_human_p1t3_exprs = GSM3635278_human_p1t3[,rownames(GSE127465_human_cell_metadata_p1t3)]

#add metadata
GSM3635278_human_p1t3_seu = CreateSeuratObject(counts =GSM3635278_human_p1t3_exprs)   
GSM3635278_human_p1t3_seu <- AddMetaData(GSM3635278_human_p1t3_seu, GSE127465_human_cell_metadata_p1t3$Total.counts, col.name = "Total.counts")
GSM3635278_human_p1t3_seu <- AddMetaData(GSM3635278_human_p1t3_seu, GSE127465_human_cell_metadata_p1t3$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p1t3_seu <- AddMetaData(GSM3635278_human_p1t3_seu, GSE127465_human_cell_metadata_p1t3$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p1t3_seu <- AddMetaData(GSM3635278_human_p1t3_seu, "S3P1", col.name = "Patient")
GSM3635278_human_p1t3_seu <- AddMetaData(GSM3635278_human_p1t3_seu, "squamous cell carcinoma", col.name = "Subtype")
GSM3635278_human_p1t3_seu <- AddMetaData(GSM3635278_human_p1t3_seu, "II", col.name = "Stage")
GSM3635278_human_p1t3_seu <- AddMetaData(GSM3635278_human_p1t3_seu, "M", col.name = "Gender")
GSM3635278_human_p1t3_seu <- AddMetaData(GSM3635278_human_p1t3_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p1t4 = read.table("./lung/GSE127465_RAW/GSM3635281_human_p1t4_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p1t4 <- t(GSM3635278_human_p1t4)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p1t4 <- filter(GSE127465_human_cell_metadata, Library=="p1t4") #filtering cells
rownames(GSE127465_human_cell_metadata_p1t4) <- GSE127465_human_cell_metadata_p1t4$Barcode
GSM3635278_human_p1t4_exprs = GSM3635278_human_p1t4[,rownames(GSE127465_human_cell_metadata_p1t4)]

#add metadata
GSM3635278_human_p1t4_seu = CreateSeuratObject(counts =GSM3635278_human_p1t4_exprs)   
GSM3635278_human_p1t4_seu <- AddMetaData(GSM3635278_human_p1t4_seu, GSE127465_human_cell_metadata_p1t4$Total.counts, col.name = "Total.counts")
GSM3635278_human_p1t4_seu <- AddMetaData(GSM3635278_human_p1t4_seu, GSE127465_human_cell_metadata_p1t4$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p1t4_seu <- AddMetaData(GSM3635278_human_p1t4_seu, GSE127465_human_cell_metadata_p1t4$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p1t4_seu <- AddMetaData(GSM3635278_human_p1t4_seu, "S4P1", col.name = "Patient")
GSM3635278_human_p1t4_seu <- AddMetaData(GSM3635278_human_p1t4_seu, "squamous cell carcinoma", col.name = "Subtype")
GSM3635278_human_p1t4_seu <- AddMetaData(GSM3635278_human_p1t4_seu, "II", col.name = "Stage")
GSM3635278_human_p1t4_seu <- AddMetaData(GSM3635278_human_p1t4_seu, "M", col.name = "Gender")
GSM3635278_human_p1t4_seu <- AddMetaData(GSM3635278_human_p1t4_seu, "GSE127465", col.name = "Study")
#patient1 tissue1
GSM3635278_human_p2t1 = read.table("./lung/GSE127465_RAW/GSM3635285_human_p2t1_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p2t1 <- t(GSM3635278_human_p2t1)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p2t1 <- filter(GSE127465_human_cell_metadata, Library=="p2t1") #filtering cells
rownames(GSE127465_human_cell_metadata_p2t1) <- GSE127465_human_cell_metadata_p2t1$Barcode
GSM3635278_human_p2t1_exprs = GSM3635278_human_p2t1[,rownames(GSE127465_human_cell_metadata_p2t1)]

#add metadata
GSM3635278_human_p2t1_seu = CreateSeuratObject(counts =GSM3635278_human_p2t1_exprs)   
GSM3635278_human_p2t1_seu <- AddMetaData(GSM3635278_human_p2t1_seu, GSE127465_human_cell_metadata_p2t1$Total.counts, col.name = "Total.counts")
GSM3635278_human_p2t1_seu <- AddMetaData(GSM3635278_human_p2t1_seu, GSE127465_human_cell_metadata_p2t1$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p2t1_seu <- AddMetaData(GSM3635278_human_p2t1_seu, GSE127465_human_cell_metadata_p2t1$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p2t1_seu <- AddMetaData(GSM3635278_human_p2t1_seu, "S1P2", col.name = "Patient")
GSM3635278_human_p2t1_seu <- AddMetaData(GSM3635278_human_p2t1_seu, "squamous cell carcinoma", col.name = "Subtype")
GSM3635278_human_p2t1_seu <- AddMetaData(GSM3635278_human_p2t1_seu, "II", col.name = "Stage")
GSM3635278_human_p2t1_seu <- AddMetaData(GSM3635278_human_p2t1_seu, "M", col.name = "Gender")
GSM3635278_human_p2t1_seu <- AddMetaData(GSM3635278_human_p2t1_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p2t2 = read.table("./lung/GSE127465_RAW/GSM3635286_human_p2t2_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p2t2 <- t(GSM3635278_human_p2t2)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p2t2 <- filter(GSE127465_human_cell_metadata, Library=="p2t2") #filtering cells
rownames(GSE127465_human_cell_metadata_p2t2) <- GSE127465_human_cell_metadata_p2t2$Barcode
GSM3635278_human_p2t2_exprs = GSM3635278_human_p2t2[,rownames(GSE127465_human_cell_metadata_p2t2)]

#add metadata
GSM3635278_human_p2t2_seu = CreateSeuratObject(counts =GSM3635278_human_p2t2_exprs)   
GSM3635278_human_p2t2_seu <- AddMetaData(GSM3635278_human_p2t2_seu, GSE127465_human_cell_metadata_p2t2$Total.counts, col.name = "Total.counts")
GSM3635278_human_p2t2_seu <- AddMetaData(GSM3635278_human_p2t2_seu, GSE127465_human_cell_metadata_p2t2$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p2t2_seu <- AddMetaData(GSM3635278_human_p2t2_seu, GSE127465_human_cell_metadata_p2t2$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p2t2_seu <- AddMetaData(GSM3635278_human_p2t2_seu, "S2P2", col.name = "Patient")
GSM3635278_human_p2t2_seu <- AddMetaData(GSM3635278_human_p2t2_seu, "squamous cell carcinoma", col.name = "Subtype")
GSM3635278_human_p2t2_seu <- AddMetaData(GSM3635278_human_p2t2_seu, "II", col.name = "Stage")
GSM3635278_human_p2t2_seu <- AddMetaData(GSM3635278_human_p2t2_seu, "M", col.name = "Gender")
GSM3635278_human_p2t2_seu <- AddMetaData(GSM3635278_human_p2t2_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p3t1 = read.table("./lung/GSE127465_RAW/GSM3635288_human_p3t1_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p3t1 <- t(GSM3635278_human_p3t1)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p3t1 <- filter(GSE127465_human_cell_metadata, Library=="p3t1") #filtering cells
rownames(GSE127465_human_cell_metadata_p3t1) <- GSE127465_human_cell_metadata_p3t1$Barcode
GSM3635278_human_p3t1_exprs = GSM3635278_human_p3t1[,rownames(GSE127465_human_cell_metadata_p3t1)]

#add metadata
GSM3635278_human_p3t1_seu = CreateSeuratObject(counts =GSM3635278_human_p3t1_exprs)   
GSM3635278_human_p3t1_seu <- AddMetaData(GSM3635278_human_p3t1_seu, GSE127465_human_cell_metadata_p3t1$Total.counts, col.name = "Total.counts")
GSM3635278_human_p3t1_seu <- AddMetaData(GSM3635278_human_p3t1_seu, GSE127465_human_cell_metadata_p3t1$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p3t1_seu <- AddMetaData(GSM3635278_human_p3t1_seu, GSE127465_human_cell_metadata_p3t1$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p3t1_seu <- AddMetaData(GSM3635278_human_p3t1_seu, "S1P3", col.name = "Patient")
GSM3635278_human_p3t1_seu <- AddMetaData(GSM3635278_human_p3t1_seu, "AD", col.name = "Subtype")
GSM3635278_human_p3t1_seu <- AddMetaData(GSM3635278_human_p3t1_seu, "II", col.name = "Stage")
GSM3635278_human_p3t1_seu <- AddMetaData(GSM3635278_human_p3t1_seu, "M", col.name = "Gender")
GSM3635278_human_p3t1_seu <- AddMetaData(GSM3635278_human_p3t1_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p3t2 = read.table("./lung/GSE127465_RAW/GSM3635289_human_p3t2_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p3t2 <- t(GSM3635278_human_p3t2)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p3t2 <- filter(GSE127465_human_cell_metadata, Library=="p3t2") #filtering cells
rownames(GSE127465_human_cell_metadata_p3t2) <- GSE127465_human_cell_metadata_p3t2$Barcode
GSM3635278_human_p3t2_exprs = GSM3635278_human_p3t2[,rownames(GSE127465_human_cell_metadata_p3t2)]

#add metadata
GSM3635278_human_p3t2_seu = CreateSeuratObject(counts =GSM3635278_human_p3t2_exprs)   
GSM3635278_human_p3t2_seu <- AddMetaData(GSM3635278_human_p3t2_seu, GSE127465_human_cell_metadata_p3t2$Total.counts, col.name = "Total.counts")
GSM3635278_human_p3t2_seu <- AddMetaData(GSM3635278_human_p3t2_seu, GSE127465_human_cell_metadata_p3t2$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p3t2_seu <- AddMetaData(GSM3635278_human_p3t2_seu, GSE127465_human_cell_metadata_p3t2$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p3t2_seu <- AddMetaData(GSM3635278_human_p3t2_seu, "S2P3", col.name = "Patient")
GSM3635278_human_p3t2_seu <- AddMetaData(GSM3635278_human_p3t2_seu, "AD", col.name = "Subtype")
GSM3635278_human_p3t2_seu <- AddMetaData(GSM3635278_human_p3t2_seu, "II", col.name = "Stage")
GSM3635278_human_p3t2_seu <- AddMetaData(GSM3635278_human_p3t2_seu, "M", col.name = "Gender")
GSM3635278_human_p3t2_seu <- AddMetaData(GSM3635278_human_p3t2_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p3t3 = read.table("./lung/GSE127465_RAW/GSM3635290_human_p3t3_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p3t3 <- t(GSM3635278_human_p3t3)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p3t3 <- filter(GSE127465_human_cell_metadata, Library=="p3t3") #filtering cells
rownames(GSE127465_human_cell_metadata_p3t3) <- GSE127465_human_cell_metadata_p3t3$Barcode
GSM3635278_human_p3t3_exprs = GSM3635278_human_p3t3[,rownames(GSE127465_human_cell_metadata_p3t3)]

#add metadata
GSM3635278_human_p3t3_seu = CreateSeuratObject(counts =GSM3635278_human_p3t3_exprs)   
GSM3635278_human_p3t3_seu <- AddMetaData(GSM3635278_human_p3t3_seu, GSE127465_human_cell_metadata_p3t3$Total.counts, col.name = "Total.counts")
GSM3635278_human_p3t3_seu <- AddMetaData(GSM3635278_human_p3t3_seu, GSE127465_human_cell_metadata_p3t3$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p3t3_seu <- AddMetaData(GSM3635278_human_p3t3_seu, GSE127465_human_cell_metadata_p3t3$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p3t3_seu <- AddMetaData(GSM3635278_human_p3t3_seu, "S3P3", col.name = "Patient")
GSM3635278_human_p3t3_seu <- AddMetaData(GSM3635278_human_p3t3_seu, "AD", col.name = "Subtype")
GSM3635278_human_p3t3_seu <- AddMetaData(GSM3635278_human_p3t3_seu, "II", col.name = "Stage")
GSM3635278_human_p3t3_seu <- AddMetaData(GSM3635278_human_p3t3_seu, "M", col.name = "Gender")
GSM3635278_human_p3t3_seu <- AddMetaData(GSM3635278_human_p3t3_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p4t1 = read.table("./lung/GSE127465_RAW/GSM3635292_human_p4t1_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p4t1 <- t(GSM3635278_human_p4t1)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p4t1 <- filter(GSE127465_human_cell_metadata, Library=="p4t1") #filtering cells
rownames(GSE127465_human_cell_metadata_p4t1) <- GSE127465_human_cell_metadata_p4t1$Barcode
GSM3635278_human_p4t1_exprs = GSM3635278_human_p4t1[,rownames(GSE127465_human_cell_metadata_p4t1)]

#add metadata
GSM3635278_human_p4t1_seu = CreateSeuratObject(counts =GSM3635278_human_p4t1_exprs)   
GSM3635278_human_p4t1_seu <- AddMetaData(GSM3635278_human_p4t1_seu, GSE127465_human_cell_metadata_p4t1$Total.counts, col.name = "Total.counts")
GSM3635278_human_p4t1_seu <- AddMetaData(GSM3635278_human_p4t1_seu, GSE127465_human_cell_metadata_p4t1$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p4t1_seu <- AddMetaData(GSM3635278_human_p4t1_seu, GSE127465_human_cell_metadata_p4t1$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p4t1_seu <- AddMetaData(GSM3635278_human_p4t1_seu, "S1P4", col.name = "Patient")
GSM3635278_human_p4t1_seu <- AddMetaData(GSM3635278_human_p4t1_seu, "AD", col.name = "Subtype")
GSM3635278_human_p4t1_seu <- AddMetaData(GSM3635278_human_p4t1_seu, "II", col.name = "Stage")
GSM3635278_human_p4t1_seu <- AddMetaData(GSM3635278_human_p4t1_seu, "M", col.name = "Gender")
GSM3635278_human_p4t1_seu <- AddMetaData(GSM3635278_human_p4t1_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p4t2 = read.table("./lung/GSE127465_RAW/GSM3635293_human_p4t2_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p4t2 <- t(GSM3635278_human_p4t2)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p4t2 <- filter(GSE127465_human_cell_metadata, Library=="p4t2") #filtering cells
rownames(GSE127465_human_cell_metadata_p4t2) <- GSE127465_human_cell_metadata_p4t2$Barcode
GSM3635278_human_p4t2_exprs = GSM3635278_human_p4t2[,rownames(GSE127465_human_cell_metadata_p4t2)]

#add metadata
GSM3635278_human_p4t2_seu = CreateSeuratObject(counts =GSM3635278_human_p4t2_exprs)   
GSM3635278_human_p4t2_seu <- AddMetaData(GSM3635278_human_p4t2_seu, GSE127465_human_cell_metadata_p4t2$Total.counts, col.name = "Total.counts")
GSM3635278_human_p4t2_seu <- AddMetaData(GSM3635278_human_p4t2_seu, GSE127465_human_cell_metadata_p4t2$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p4t2_seu <- AddMetaData(GSM3635278_human_p4t2_seu, GSE127465_human_cell_metadata_p4t2$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p4t2_seu <- AddMetaData(GSM3635278_human_p4t2_seu, "S2P4", col.name = "Patient")
GSM3635278_human_p4t2_seu <- AddMetaData(GSM3635278_human_p4t2_seu, "AD", col.name = "Subtype")
GSM3635278_human_p4t2_seu <- AddMetaData(GSM3635278_human_p4t2_seu, "II", col.name = "Stage")
GSM3635278_human_p4t2_seu <- AddMetaData(GSM3635278_human_p4t2_seu, "M", col.name = "Gender")
GSM3635278_human_p4t2_seu <- AddMetaData(GSM3635278_human_p4t2_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p4t3 = read.table("./lung/GSE127465_RAW/GSM3635294_human_p4t3_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p4t3 <- t(GSM3635278_human_p4t3)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p4t3 <- filter(GSE127465_human_cell_metadata, Library=="p4t3") #filtering cells
rownames(GSE127465_human_cell_metadata_p4t3) <- GSE127465_human_cell_metadata_p4t3$Barcode
GSM3635278_human_p4t3_exprs = GSM3635278_human_p4t3[,rownames(GSE127465_human_cell_metadata_p4t3)]

#add metadata
GSM3635278_human_p4t3_seu = CreateSeuratObject(counts =GSM3635278_human_p4t3_exprs)   
GSM3635278_human_p4t3_seu <- AddMetaData(GSM3635278_human_p4t3_seu, GSE127465_human_cell_metadata_p4t3$Total.counts, col.name = "Total.counts")
GSM3635278_human_p4t3_seu <- AddMetaData(GSM3635278_human_p4t3_seu, GSE127465_human_cell_metadata_p4t3$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p4t3_seu <- AddMetaData(GSM3635278_human_p4t3_seu, GSE127465_human_cell_metadata_p4t3$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p4t3_seu <- AddMetaData(GSM3635278_human_p4t3_seu, "S3P4", col.name = "Patient")
GSM3635278_human_p4t3_seu <- AddMetaData(GSM3635278_human_p4t3_seu, "AD", col.name = "Subtype")
GSM3635278_human_p4t3_seu <- AddMetaData(GSM3635278_human_p4t3_seu, "II", col.name = "Stage")
GSM3635278_human_p4t3_seu <- AddMetaData(GSM3635278_human_p4t3_seu, "M", col.name = "Gender")
GSM3635278_human_p4t3_seu <- AddMetaData(GSM3635278_human_p4t3_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p5t1 = read.table("./lung/GSE127465_RAW/GSM3635296_human_p5t1_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p5t1 <- t(GSM3635278_human_p5t1)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p5t1 <- filter(GSE127465_human_cell_metadata, Library=="p5t1") #filtering cells
rownames(GSE127465_human_cell_metadata_p5t1) <- GSE127465_human_cell_metadata_p5t1$Barcode
GSM3635278_human_p5t1_exprs = GSM3635278_human_p5t1[,rownames(GSE127465_human_cell_metadata_p5t1)]

#add metadata
GSM3635278_human_p5t1_seu = CreateSeuratObject(counts =GSM3635278_human_p5t1_exprs)   
GSM3635278_human_p5t1_seu <- AddMetaData(GSM3635278_human_p5t1_seu, GSE127465_human_cell_metadata_p5t1$Total.counts, col.name = "Total.counts")
GSM3635278_human_p5t1_seu <- AddMetaData(GSM3635278_human_p5t1_seu, GSE127465_human_cell_metadata_p5t1$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p5t1_seu <- AddMetaData(GSM3635278_human_p5t1_seu, GSE127465_human_cell_metadata_p5t1$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p5t1_seu <- AddMetaData(GSM3635278_human_p5t1_seu, "S1P5", col.name = "Patient")
GSM3635278_human_p5t1_seu <- AddMetaData(GSM3635278_human_p5t1_seu, "AD", col.name = "Subtype")
GSM3635278_human_p5t1_seu <- AddMetaData(GSM3635278_human_p5t1_seu, "II", col.name = "Stage")
GSM3635278_human_p5t1_seu <- AddMetaData(GSM3635278_human_p5t1_seu, "M", col.name = "Gender")
GSM3635278_human_p5t1_seu <- AddMetaData(GSM3635278_human_p5t1_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p5t2 = read.table("./lung/GSE127465_RAW/GSM3635297_human_p5t2_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p5t2 <- t(GSM3635278_human_p5t2)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p5t2 <- filter(GSE127465_human_cell_metadata, Library=="p5t2") #filtering cells
rownames(GSE127465_human_cell_metadata_p5t2) <- GSE127465_human_cell_metadata_p5t2$Barcode
GSM3635278_human_p5t2_exprs = GSM3635278_human_p5t2[,rownames(GSE127465_human_cell_metadata_p5t2)]

#add metadata
GSM3635278_human_p5t2_seu = CreateSeuratObject(counts =GSM3635278_human_p5t2_exprs)   
GSM3635278_human_p5t2_seu <- AddMetaData(GSM3635278_human_p5t2_seu, GSE127465_human_cell_metadata_p5t2$Total.counts, col.name = "Total.counts")
GSM3635278_human_p5t2_seu <- AddMetaData(GSM3635278_human_p5t2_seu, GSE127465_human_cell_metadata_p5t2$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p5t2_seu <- AddMetaData(GSM3635278_human_p5t2_seu, GSE127465_human_cell_metadata_p5t2$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p5t2_seu <- AddMetaData(GSM3635278_human_p5t2_seu, "S2P5", col.name = "Patient")
GSM3635278_human_p5t2_seu <- AddMetaData(GSM3635278_human_p5t2_seu, "AD", col.name = "Subtype")
GSM3635278_human_p5t2_seu <- AddMetaData(GSM3635278_human_p5t2_seu, "II", col.name = "Stage")
GSM3635278_human_p5t2_seu <- AddMetaData(GSM3635278_human_p5t2_seu, "M", col.name = "Gender")
GSM3635278_human_p5t2_seu <- AddMetaData(GSM3635278_human_p5t2_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p6t1 = read.table("./lung/GSE127465_RAW/GSM3635298_human_p6t1_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p6t1 <- t(GSM3635278_human_p6t1)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p6t1 <- filter(GSE127465_human_cell_metadata, Library=="p6t1") #filtering cells
rownames(GSE127465_human_cell_metadata_p6t1) <- GSE127465_human_cell_metadata_p6t1$Barcode
GSM3635278_human_p6t1_exprs = GSM3635278_human_p6t1[,rownames(GSE127465_human_cell_metadata_p6t1)]

#add metadata
GSM3635278_human_p6t1_seu = CreateSeuratObject(counts =GSM3635278_human_p6t1_exprs)   
GSM3635278_human_p6t1_seu <- AddMetaData(GSM3635278_human_p6t1_seu, GSE127465_human_cell_metadata_p6t1$Total.counts, col.name = "Total.counts")
GSM3635278_human_p6t1_seu <- AddMetaData(GSM3635278_human_p6t1_seu, GSE127465_human_cell_metadata_p6t1$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p6t1_seu <- AddMetaData(GSM3635278_human_p6t1_seu, GSE127465_human_cell_metadata_p6t1$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p6t1_seu <- AddMetaData(GSM3635278_human_p6t1_seu, "S1P6", col.name = "Patient")
GSM3635278_human_p6t1_seu <- AddMetaData(GSM3635278_human_p6t1_seu, "AD", col.name = "Subtype")
GSM3635278_human_p6t1_seu <- AddMetaData(GSM3635278_human_p6t1_seu, "II", col.name = "Stage")
GSM3635278_human_p6t1_seu <- AddMetaData(GSM3635278_human_p6t1_seu, "M", col.name = "Gender")
GSM3635278_human_p6t1_seu <- AddMetaData(GSM3635278_human_p6t1_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p6t2 = read.table("./lung/GSE127465_RAW/GSM3635299_human_p6t2_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p6t2 <- t(GSM3635278_human_p6t2)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p6t2 <- filter(GSE127465_human_cell_metadata, Library=="p6t2") #filtering cells
rownames(GSE127465_human_cell_metadata_p6t2) <- GSE127465_human_cell_metadata_p6t2$Barcode
GSM3635278_human_p6t2_exprs = GSM3635278_human_p6t2[,rownames(GSE127465_human_cell_metadata_p6t2)]

#add metadata
GSM3635278_human_p6t2_seu = CreateSeuratObject(counts =GSM3635278_human_p6t2_exprs)   
GSM3635278_human_p6t2_seu <- AddMetaData(GSM3635278_human_p6t2_seu, GSE127465_human_cell_metadata_p6t2$Total.counts, col.name = "Total.counts")
GSM3635278_human_p6t2_seu <- AddMetaData(GSM3635278_human_p6t2_seu, GSE127465_human_cell_metadata_p6t2$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p6t2_seu <- AddMetaData(GSM3635278_human_p6t2_seu, GSE127465_human_cell_metadata_p6t2$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p6t2_seu <- AddMetaData(GSM3635278_human_p6t2_seu, "S2P6", col.name = "Patient")
GSM3635278_human_p6t2_seu <- AddMetaData(GSM3635278_human_p6t2_seu, "AD", col.name = "Subtype")
GSM3635278_human_p6t2_seu <- AddMetaData(GSM3635278_human_p6t2_seu, "II", col.name = "Stage")
GSM3635278_human_p6t2_seu <- AddMetaData(GSM3635278_human_p6t2_seu, "M", col.name = "Gender")
GSM3635278_human_p6t2_seu <- AddMetaData(GSM3635278_human_p6t2_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p7t1 = read.table("./lung/GSE127465_RAW/GSM3635301_human_p7t1_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p7t1 <- t(GSM3635278_human_p7t1)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p7t1 <- filter(GSE127465_human_cell_metadata, Library=="p7t1") #filtering cells
rownames(GSE127465_human_cell_metadata_p7t1) <- GSE127465_human_cell_metadata_p7t1$Barcode
GSM3635278_human_p7t1_exprs = GSM3635278_human_p7t1[,rownames(GSE127465_human_cell_metadata_p7t1)]

#add metadata
GSM3635278_human_p7t1_seu = CreateSeuratObject(counts =GSM3635278_human_p7t1_exprs)   
GSM3635278_human_p7t1_seu <- AddMetaData(GSM3635278_human_p7t1_seu, GSE127465_human_cell_metadata_p7t1$Total.counts, col.name = "Total.counts")
GSM3635278_human_p7t1_seu <- AddMetaData(GSM3635278_human_p7t1_seu, GSE127465_human_cell_metadata_p7t1$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p7t1_seu <- AddMetaData(GSM3635278_human_p7t1_seu, GSE127465_human_cell_metadata_p7t1$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p7t1_seu <- AddMetaData(GSM3635278_human_p7t1_seu, "S1P7", col.name = "Patient")
GSM3635278_human_p7t1_seu <- AddMetaData(GSM3635278_human_p7t1_seu, "AD", col.name = "Subtype")
GSM3635278_human_p7t1_seu <- AddMetaData(GSM3635278_human_p7t1_seu, "II", col.name = "Stage")
GSM3635278_human_p7t1_seu <- AddMetaData(GSM3635278_human_p7t1_seu, "M", col.name = "Gender")
GSM3635278_human_p7t1_seu <- AddMetaData(GSM3635278_human_p7t1_seu, "GSE127465", col.name = "Study")

#patient1 tissue1
GSM3635278_human_p7t2 = read.table("./lung/GSE127465_RAW/GSM3635302_human_p7t2_raw_counts.tsv.gz", header=TRUE, row.names = 1, fill=TRUE, check.names=FALSE)  
GSM3635278_human_p7t2 <- t(GSM3635278_human_p7t2)
GSE127465_human_cell_metadata = read.csv("./lung/GSE127465_human_cell_metadata_54773x25.tsv", head= TRUE, sep="\t")
GSE127465_human_cell_metadata_p7t2 <- filter(GSE127465_human_cell_metadata, Library=="p7t2") #filtering cells
rownames(GSE127465_human_cell_metadata_p7t2) <- GSE127465_human_cell_metadata_p7t2$Barcode
GSM3635278_human_p7t2_exprs = GSM3635278_human_p7t2[,rownames(GSE127465_human_cell_metadata_p7t2)]

#add metadata
GSM3635278_human_p7t2_seu = CreateSeuratObject(counts =GSM3635278_human_p7t2_exprs)   
GSM3635278_human_p7t2_seu <- AddMetaData(GSM3635278_human_p7t2_seu, GSE127465_human_cell_metadata_p7t2$Total.counts, col.name = "Total.counts")
GSM3635278_human_p7t2_seu <- AddMetaData(GSM3635278_human_p7t2_seu, GSE127465_human_cell_metadata_p7t2$Major.cell.type, col.name = "Major.cell.type")
GSM3635278_human_p7t2_seu <- AddMetaData(GSM3635278_human_p7t2_seu, GSE127465_human_cell_metadata_p7t2$Minor.subset, col.name = "Minor.subset")
GSM3635278_human_p7t2_seu <- AddMetaData(GSM3635278_human_p7t2_seu, "S2P7", col.name = "Patient")
GSM3635278_human_p7t2_seu <- AddMetaData(GSM3635278_human_p7t2_seu, "AD", col.name = "Subtype")
GSM3635278_human_p7t2_seu <- AddMetaData(GSM3635278_human_p7t2_seu, "II", col.name = "Stage")
GSM3635278_human_p7t2_seu <- AddMetaData(GSM3635278_human_p7t2_seu, "M", col.name = "Gender")
GSM3635278_human_p7t2_seu <- AddMetaData(GSM3635278_human_p7t2_seu, "GSE127465", col.name = "Study")





##Merge seurat objects
GSE127465_seu_org <- merge(GSM3635278_human_p1t1_seu, y = c(GSM3635278_human_p1t2_seu, 
                                                            GSM3635278_human_p1t3_seu, 
                                                            GSM3635278_human_p1t4_seu, 
                                                            GSM3635278_human_p2t1_seu, 
                                                            GSM3635278_human_p2t2_seu, 
                                                            GSM3635278_human_p3t1_seu, 
                                                            GSM3635278_human_p3t2_seu, 
                                                            GSM3635278_human_p3t3_seu, 
                                                            GSM3635278_human_p4t1_seu, 
                                                            GSM3635278_human_p4t2_seu, 
                                                            GSM3635278_human_p4t3_seu, 
                                                            GSM3635278_human_p5t1_seu, 
                                                            GSM3635278_human_p5t2_seu, 
                                                            GSM3635278_human_p6t1_seu, 
                                                            GSM3635278_human_p6t2_seu, 
                                                            GSM3635278_human_p7t1_seu, 
                                                            GSM3635278_human_p7t2_seu), 
                           add.cell.ids = c("p1t1","p1t2","p1t3","p1t4","p2t1","p2t2","p3t1","p3t2","p3t3","p4t1","p4t2","p4t3","p5t1","p5t2","p6t1","p6t2","p7t1","p7t2"), 
                           project = "GSE127465")
saveRDS(GSE127465_seu_org, file = "./lung/GSE127465_seu_org.rds")
GSE127465_seu_org <- readRDS("./lung/GSE127465_seu_org.rds")

GSE127465_seu_org[["Percent_mt"]] <- PercentageFeatureSet(GSE127465_seu_org, pattern = "^MT-")

VlnPlot(GSE127465_seu_org, features = c("nFeature_RNA", "nCount_RNA", "Percent_mt"), ncol = 3, pt.size = 0)
ggsave("./lung/GSE127465_VlnPlot_qc.PDF", width = 6, height = 5)

GSE127465_seu <- subset(GSE127465_seu_org, subset = nFeature_RNA > 200 & nFeature_RNA < 3000 & Percent_mt < 20)

GSE127465_seu <- NormalizeData(GSE127465_seu, normalization.method = "LogNormalize", scale.factor = 10000)

GSE127465_seu <- FindVariableFeatures(GSE127465_seu, selection.method = "vst", nfeatures = 3000)

all.genes <- rownames(GSE127465_seu)
GSE127465_seu <- ScaleData(GSE127465_seu, features = all.genes)

GSE127465_seu <- RunPCA(GSE127465_seu, features = VariableFeatures(GSE127465_seu))

DimPlot(GSE127465_seu, reduction = "pca") + 
  ggtitle("PCA Plot") + 
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    legend.position = "bottom"
  )
ggsave("./lung/GSE127465_PCA_org.pdf", device = "pdf", width = 6, height = 6)

top10 <- head(VariableFeatures(GSE127465_seu), 10)

plot1 <- VariableFeaturePlot(GSE127465_seu)

plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)

plot2 + 
  ggtitle("Highly Variable Genes") + 
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    legend.position = "bottom"
  )
ggsave("./lung/GSE127465_Highly_Variable_Genes.pdf", device = "pdf", width = 6, height = 6)



ElbowPlot(GSE127465_seu, ndims = 50) + 
  ggtitle("Elbow Plot") + 
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    legend.position = "bottom"
  )
ggsave("./lung/GSE127465_Elbow.pdf", device = "pdf", width = 6, height = 6)



GSE127465_seu <- FindNeighbors(GSE127465_seu, dims = 1:20)
GSE127465_seu <- FindClusters(GSE127465_seu, resolution = 0.5)

GSE127465_seu <- RunUMAP(GSE127465_seu, dims = 1:20)

de_result_subtype_test <- FindAllMarkers(GSE127465_seu)

Idents(GSE127465_seu) <- GSE127465_seu$Major.cell.type
T_cells_seu <- subset(GSE127465_seu, subset = Major.cell.type == "tT cells")

DimPlot(GSE127465_seu, reduction = "umap", label = TRUE, pt.size = 0.5)   +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    legend.position = "bottom"
  )
ggsave("./lung/GSE127465_PCA.pdf", device = "pdf", width = 18, height = 18)

celltype_counts <- table(GSE127465_seu$Major.cell.type)
celltype_counts_df <- as.data.frame(celltype_counts)
colnames(celltype_counts_df) <- c("CellType", "Count")

ggplot(celltype_counts_df, aes(x = reorder(CellType, -Count), y = Count, fill = CellType)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  labs(title = "Cell counts per cell type", x = "Cell Type", y = "Cell Count") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    legend.position = "bottom"
  )
ggsave("./lung/GSE127465_Percell.pdf", device = "pdf", width = 12, height = 12)
#####all together
Idents(GSE127465_seu) <- GSE127465_seu$Subtype
GSE127465_seu <- JoinLayers(GSE127465_seu)


de_result_subtype <- FindMarkers(GSE127465_seu, ident.1 = "squamous cell carcinoma", ident.2 = "AD",
                                 logfc.threshold = 0, min.pct = 0.1)

write.csv(de_result_subtype, "./lung/GSE127465_lung_gsescrnaseq_fromRaw.csv")

head(de_result_subtype)

# T_cells_seu <- subset(GSE127465_seu, subset = Major.cell.type == "T cell")
Idents(T_cells_seu) <- T_cells_seu$Subtype
T_cells_seu <- JoinLayers(T_cells_seu)
de_result_T_cells <- FindMarkers(T_cells_seu, ident.1 = "squamous cell carcinoma", ident.2 = "AD",
                                 logfc.threshold = 0, min.pct = 0.1)
write.csv(de_result_T_cells, "./lung/GSE127465_lung_gsescrnaseq_fromRaw-Tcell.csv")


iGSEA.input <- function(ranks , geneset,
                        exact = NULL, Param = 1, method = "twoweight",
                        gs.size.threshold.min = 5, 
                        gs.size.threshold.max = 1000,
                        cor.size.threshold = 2, sigma.correction = "GeneCluster",reverse.sign = F, databasefdr = F, droptie = F, datacounts = datacounts, group = group) {
  
  
  cor <- ranks
  gene.labels <- names(cor)
  
  
  max.Ng <- length(geneset) 
  gs<-geneset
  
  drop.gs.index<-vector( mode = "numeric")
  gs.size.org <- vector(length = max.Ng, mode = "numeric")
  gs.size <- vector(length = max.Ng, mode = "numeric")
  for (i in 1:max.Ng) {
    gs.tags<-unlist(strsplit(gs[[i]], "\\t"))
    gs.tags<-unique(gs.tags)
    gs.size.org[i] <- length(gs.tags)
    existing.set <- is.element(gs.tags, gene.labels)
    gs.size[i] <- length(existing.set[existing.set == T])
    gs[[i]] <-c(gs.tags[existing.set]) 
    if ((gs.size[i] < gs.size.threshold.min) || (gs.size[i] > gs.size.threshold.max)){
      drop.gs.index <- c(drop.gs.index,i)
    }
    # if(gs.size.org[i]!=gs.size[i])
    #   print(paste(gs.size.org[i],gs.size[i]))
  }
  
  if (length(drop.gs.index) == 0) {
    gs.size.final<-gs.size
  } else {
    gs <- gs[-drop.gs.index]
    gs.size.final <- gs.size[-drop.gs.index]
  }
  
  
  ##check gs num
  if(length(gs)!= (max.Ng-length(drop.gs.index)))
    warning("dropping geneset has problem")
  
  gs.names <- names(gs)
  Ng <- length(gs)
  max.size <- max(gs.size.final)
  min.size <- min(gs.size.final)
  
  
  pos.cor <- cor[cor > 0]
  neg.cor <- cor[cor < 0]
  
  label.pos.index <- which(cor > 0)
  label.pos <- gene.labels[label.pos.index]
  
  label.neg.index <- which(cor < 0)
  label.neg <- gene.labels[label.neg.index]
  
  RES <- matrix(nrow = Ng, ncol = length(cor))
  ES <- vector(length = Ng, mode = "numeric")
  
  pos.ES <- vector(length = Ng, mode = "numeric")
  pos.p <- vector(length = Ng, mode = "numeric")
  pos.statistic <- vector(length = Ng, mode = "numeric")
  pos.RES <- matrix(nrow = Ng, ncol = length(pos.cor))
  neg.ES <- vector(length = Ng, mode = "numeric")
  neg.p <- vector(length = Ng, mode = "numeric")
  neg.statistic <- vector(length = Ng, mode = "numeric")
  neg.RES <- matrix(nrow = Ng, ncol = length(neg.cor))
  
  pos.ES.noteffective <- vector(length = Ng, mode = "numeric")
  pos.p.noteffective <- vector(length = Ng, mode = "numeric")
  pos.statistic.noteffective <- vector(length = Ng, mode = "numeric")
  pos.RES.noteffective <- matrix(nrow = Ng, ncol = length(pos.cor))
  neg.ES.noteffective <- vector(length = Ng, mode = "numeric")
  neg.p.noteffective <- vector(length = Ng, mode = "numeric")
  neg.statistic.noteffective <- vector(length = Ng, mode = "numeric")
  neg.RES.noteffective <- matrix(nrow = Ng, ncol = length(neg.cor))
  #NES add
  ES.norm.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm.n.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm.p.noteffective <- vector(length = Ng, mode = "numeric")  
  ES.norm <- vector(length = Ng, mode = "numeric")
  ES.norm.n <- vector(length = Ng, mode = "numeric")
  ES.norm.p <- vector(length = Ng, mode = "numeric")
  
  pos.size <- vector(length = Ng, mode = "numeric")
  neg.size <- vector(length = Ng, mode = "numeric")
  
  for (i in 1:Ng) {
    print(paste("Computing ks test:", i, sep = ""))
    gene.set <- gs[[i]]
    gene.set.index <- match(gene.set, gene.labels)
    gene.set.index <- unique(na.omit(gene.set.index))
    ##double check num
    # if(length(gene.set.index)!=(gs.size.final[i]-cordrop))
    #   warning(paste("gene number in geneset",i, "cor has problem"))
    gene.set.cor <- cor[gene.set.index]  #cor按照gene.label的顺序筛选出基因集对应的cor
    
    # tag.indicator <- sign(match(gene.list, gene.set.index, nomatch = 0))  # notice that the sign is 0 (no tag) or 1 (tag)
    # no.tag.indicator <- 1 - tag.indicator
    # N <- length(gene.list)
    # Nh <- length(gene.set.index)
    # Nm <- N - Nh
    # if (method == "noweight") {
    #   correl.vector1 <- rep(1, N)
    #   correl.vector2 <- rep(1, N)
    # }else if(method == "oneweight"){
    #   correl.vector1 <- cor.dec
    #   correl.vector2 <- rep(1, N)
    # }else if(method == "twoweight"){
    #   correl.vector1 <- cor.dec
    #   correl.vector2 <- cor.dec
    # }
    
    
    # alpha <- Param
    # correl.vector1 <- abs(correl.vector1^alpha)
    # sum.correl.tag1 <- sum(correl.vector1[tag.indicator == 1])
    # norm.tag <- 1/sum.correl.tag1
    # correl.vector2 <- abs(correl.vector2^alpha)
    # sum.correl.tag2 <- sum(correl.vector2[tag.indicator == 0])
    # norm.no.tag <- 1/sum.correl.tag2 
    # RES <- cumsum(tag.indicator * correl.vector1 * norm.tag - no.tag.indicator * correl.vector2 * norm.no.tag)
    # max.ES <- max(RES)
    # min.ES <- min(RES)
    # if (max.ES > -min.ES) {
    #   # ES <- max.ES
    #   ES <- signif(max.ES, digits = 5)
    #   arg.ES <- which.max(RES)
    # } else {
    #   # ES <- min.ES
    #   ES <- signif(min.ES, digits = 5)
    #   arg.ES <- which.min(RES)
    # }
    
    if(sum(gene.set.cor != 0) < gs.size.threshold.min){
      ES[i] <- NA
      RES[i,] <- NA
    }else{
      result <- ks.test.weight.effective(gene.set.cor,cor[-gene.set.index], method = method, Param = Param, alternative = "greater", returncontrol = T, droptie = droptie)
      
      #NES add
      ES.norm.noteffective[i] <- KS.mean.twosides(length(gene.set.cor)*length(cor[-gene.set.index])/(length(gene.set.cor)+length(cor[-gene.set.index])))
      ES.norm[i] <- result$ES.norm
      
      ES[i] <- result$ES
      RES[i,] <- result$RES
    }
    #for print report
    pos.corsub <- gene.set.cor[gene.set.cor > 0]
    pos.size[i] <- length(pos.corsub)
    if(length(pos.corsub) < cor.size.threshold){
      pos.statistic[i] <- NA
      pos.p[i] <- NA 
      pos.RES[i,] <- NA 
      pos.ES[i] <- NA 
    }else{
      label.subindex <- which(cor[gene.set.index]>0)
      sublabel <- (gene.labels[gene.set.index])[label.subindex]
      index <- match(sublabel, label.pos)
      
      pos.result.noteffective<-ks.test.weight(pos.corsub,pos.cor[-index], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.statistic.noteffective[i] <- pos.result.noteffective$statistic
      pos.p.noteffective[i] <- pos.result.noteffective$p.value
      pos.RES.noteffective[i,] <- pos.result.noteffective$RES
      pos.ES.noteffective[i] <- pos.result.noteffective$ES
      #NES add
      ES.norm.p.noteffective[i] <- pos.result.noteffective$ES.norm
      
      
      pos.result<-ks.test.weight.effective(pos.corsub,pos.cor[-index], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.statistic[i] <- pos.result$statistic
      pos.p[i] <- pos.result$p.value
      pos.RES[i,] <- pos.result$RES
      pos.ES[i] <- pos.result$ES
      #NES add
      ES.norm.p[i] <- pos.result$ES.norm
      
    }
    neg.corsub <- gene.set.cor[gene.set.cor < 0]
    neg.size[i] <- length(neg.corsub)
    if(length(neg.corsub) < cor.size.threshold){
      neg.statistic[i] <- NA
      neg.p[i] <- NA 
      neg.RES[i,] <- NA 
      neg.ES[i] <- NA 
    }else{
      label.subindex <- which(cor[gene.set.index]<0)
      sublabel <- (gene.labels[gene.set.index])[label.subindex]
      index <- match(sublabel, label.neg)
      
      neg.result.noteffective<-ks.test.weight(neg.corsub,neg.cor[setdiff(1:length(neg.cor),index)], method = method, Param = Param, alternative = "less", droptie = droptie)
      neg.statistic.noteffective[i] <- neg.result.noteffective$statistic
      neg.p.noteffective[i] <- neg.result.noteffective$p.value
      neg.RES.noteffective[i,] <- neg.result.noteffective$RES
      neg.ES.noteffective[i] <- neg.result.noteffective$ES
      #NES add
      ES.norm.n.noteffective[i] <- neg.result.noteffective$ES.norm
      
      neg.result<-ks.test.weight.effective(neg.corsub,neg.cor[setdiff(1:length(neg.cor),index)], method = method, Param = Param, alternative = "less", droptie = droptie)
      neg.statistic[i] <- neg.result$statistic
      neg.p[i] <- neg.result$p.value
      neg.RES[i,] <- neg.result$RES
      neg.ES[i] <- neg.result$ES
      #NES add
      ES.norm.n[i] <- neg.result$ES.norm
      
    }
  }
  
  
  pos.FDR<-p.adjust(pos.p, method = "fdr")
  report.pos <- data.frame(gs.names, gs.size.final, pos.size ,pos.ES, pos.statistic, pos.p, pos.FDR, ES.norm.p, pos.ES.noteffective, pos.statistic.noteffective, pos.p.noteffective, ES.norm.p.noteffective, ES, ES.norm , ES.norm.noteffective)
  names(report.pos) <- c("GS", "SIZE", "pos.size" , "pos.ES", "pos.statistic" , "p.vals", "FDR", "pos.ES.norm", "pos.ES.noteffective", "pos.statistic.noteffective" , "p.vals.noteffective","pos.ES.norm.noteffective","ES", "ES.norm" , "ES.norm.noteffective")
  
  neg.FDR<-p.adjust(neg.p, method = "fdr")
  report.neg <- data.frame(gs.names, gs.size.final, neg.size ,neg.ES, neg.statistic, neg.p, neg.FDR, ES.norm.n, neg.ES.noteffective, neg.statistic.noteffective, neg.p.noteffective, ES.norm.n.noteffective, ES, ES.norm , ES.norm.noteffective)
  names(report.neg) <- c("GS", "SIZE", "neg.size" ,"neg.ES", "neg.statistic" , "p.vals","FDR", "neg.ES.norm", "neg.ES.noteffective", "neg.statistic.noteffective" , "p.vals.noteffective", "neg.ES.norm.noteffective","ES", "ES.norm" , "ES.norm.noteffective")
  
  
  
  sign.p <- ifelse(is.na(pos.p) & is.na(neg.p), NA, ifelse(is.na(pos.p), -1, ifelse(is.na(neg.p), 1, ifelse(pos.p<neg.p, 1, -1))))
  
  report1 <- report.pos[which(sign.p==1),]
  report2 <- report.neg[which(sign.p==-1),]
  
  
  
  report1.rank <- report1[c(order(as.numeric(report1$p.vals), decreasing = F)),]
  report2.rank <- report2[c(order(as.numeric(report2$p.vals), decreasing = F)),]
  
  report.pos <- report.pos[c(order(as.numeric(report.pos$p.vals), decreasing = F)),]
  report.neg <- report.neg[c(order(as.numeric(report.neg$p.vals), decreasing = F)),]
  
  # return(list(report1 = report1.rank, report2 = report2.rank, ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg, report.pos.rankaggreg= report.pos.rankaggreg,report.neg.rankaggreg = report.neg.rankaggreg ))
  return(list(report1 = report1.rank, report2 = report2.rank, ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg,cor = cor))
}
library(clusterProfiler)
library(msigdbr)
mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
mdb_kegg = mdb_c2 [grep("^KEGG",mdb_c2 $gs_name),]
geneset<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)
geneset_kegg<-lapply(geneset, unique)

geneset <- geneset_kegg
datasetname <- "GSE127465"
i=1
de_result <- read.csv("./lung/GSE127465_lung_gsescrnaseq_fromRaw.csv", header = TRUE, stringsAsFactors = FALSE)
ranks <- de_result$avg_log2FC
names(ranks) <- de_result$X
igsea_result<- iGSEA.input(ranks = ranks, geneset = geneset,
                           method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)


datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)
a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
a_plot <- a[1:30,]

ggplot(a_plot, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "iGSEA") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )
ggsave("./lung/GSE127465-SCseq-NES.pdf", device = "pdf", width = 12, height = 12)

####E-MTAB-13526####
library(Seurat)
library(dplyr)

samples <- c("P15_T1", "P16_T1", "P21_T1", "P22_T1", "P24_T1",  # LUAD
             "P4_T1", "P8_T1", "P18_T1", "P19_T1", "P20_T1") # LUSC
labels <- c(rep("LUAD", 5), rep("LUSC", 5))

seurat_list <- list()


for (i in seq_along(samples)) {
  data_dir <- paste0("./lung/E-MTAB-13526/", samples[i])  
  seurat_list[[samples[i]]] <- Read10X(data.dir = data_dir) %>%
    CreateSeuratObject(project = samples[i], min.cells = 3, min.features = 200)
  seurat_list[[samples[i]]]$cancer_type <- labels[i]
}

combined <- merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = samples)

combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined)
combined <- ScaleData(combined)
combined <- RunPCA(combined)
ElbowPlot(combined, ndims = 50)
combined2 <- RunUMAP(combined, dims = 1:20)
combined2 <- FindNeighbors(combined2, dims = 1:20)


combined2 <- FindClusters(combined2, resolution = 0.2)


DimPlot(combined2, reduction = "umap", group.by = "cancer_type")
DimPlot(combined2, reduction = "umap", label = TRUE)
DefaultAssay(combined2) <- "RNA"  
combined2 <- JoinLayers(combined2)
Idents(combined2) <- "cancer_type"
table(Idents(combined2))

markers <- FindMarkers(combined2, ident.1 = "LUSC", ident.2 = "LUAD", group.by = "cancer_type")
write.csv(markers, "./lung/E-MTAB-13526_DEGs_fromRaw.csv")


FeaturePlot(sce, features = c("CD3D", "CD3E", "CD3G","SOX2","KRT14", "KRT5", "TP63","EPCAM","MKI67","PCNA","MCM2","NAPSA","NKX2-1"))
# row_names <- rownames(sce)


VlnPlot(
  sce_s,
  features = c("KRT14", "KRT5", "TP63", "EPCAM"),
  group.by = "seurat_clusters",  
  pt.size = 0.1,
  stack = FALSE,
  flip = FALSE
)


library(ggplot2)
ggsave("./lung/E-MTAB-13526_umap_1.pdf",width = 6,height = 6)

####ST####
library(SingleCellExperiment)
library(SpatialExperiment)
library(Seurat)
library(ggplot2)
library(pheatmap)
library(SpatialExperiment)
library(HDF5Array)
library(SeuratData) 
library(tidyverse)
library(sloop)
library(patchwork)
library(dplyr)

str <- "P19"

image <- Read10X_Image(image.dir = paste0("./lung/E-MTAB-13530/",str,"_T1/spatial"),
                       image.name = "tissue_lowres_image.png")
sce_s <- Load10X_Spatial(data.dir = paste0("./lung/E-MTAB-13530/",str,"_T1"), image = image,
                         filename = paste0(str,"_T1-filtered_feature_bc_matrix.h5"))

# head(sce_s[["slice1"]]@coordinates)
#                    tissue row col imagerow imagecol
# AAACAAGTATCTCCCA-1      1  50 102     1363     3426
# AAACACCAATAACTGC-1      1  59  19     4005     3980
# AAACAGAGCGACTCCT-1      1  14  94     1658     1430
# AAACATTTCCCGGATT-1      1  61  97     1510     4041
# AAACCGGGTAGGTACC-1      1  42  28     3736     3029
# AAACCGTTCGTCCAGG-1      1  52  42     3278     3576

dim(sce_s[["slice1"]]@image)

image_dim <- dim(sce_s[["slice1"]]@image)  # [1] 2000 1956 3
image_height <- image_dim[1]  # 2000
image_width <- image_dim[2]  # 1956

coordinates <- GetTissueCoordinates(sce_s[["slice1"]])

max_x <- max(coordinates$x)
max_y <- max(coordinates$y)

scale_factor_x <- image_width / max_x
scale_factor_y <- image_height / max_y

coordinates$x <- coordinates$x / scale_factor_x
coordinates$y <- coordinates$y / scale_factor_y

plot2 <- SpatialFeaturePlot(
  sce_s, features = "nCount_Spatial", pt.size.factor = 2) + 
  theme(legend.position = "right")

# plot2 <- plot2 + geom_point(data = coordinates, aes(x = x, y = y), color = "red", size = 0.5)

plot1 <- VlnPlot(sce_s, features = "nCount_Spatial", pt.size = 0.2) + 
  NoLegend()

wrap_plots(plot1, plot2)
ggsave(paste0("./lung/E-MTAB-13530/",str,"ST-combined_plot.pdf"), width = 8, height = 5)

sce_s <- SCTransform(sce_s, assay = "Spatial", 
                     return.only.var.genes = FALSE, verbose = FALSE)


sce_s <- RunPCA(sce_s, assay = "SCT", verbose = FALSE)
sce_s <- FindNeighbors(sce_s, reduction = "pca", dims = 1:30)
sce_s <- FindClusters(sce_s, verbose = FALSE)
sce_s <- RunUMAP(sce_s, reduction = "pca", dims = 1:30)

p1 <- DimPlot(sce_s, reduction = "umap", label = TRUE)
p2 <- SpatialDimPlot(sce_s, label = TRUE, label.size = 3)
#pt.size.factor = 2)
p1 + p2
ggsave(paste0("./lung/E-MTAB-13530/",str,"ST-combined_plot2.pdf"), width = 8, height = 5)

# SpatialDimPlot(sce_s, 
#                cells.highlight = CellsByIdentities(object = sce_s,
#                                                    idents = c(2,4,6)), 
#                facet.highlight = TRUE, ncol = 3)
markers <- FindAllMarkers(sce_s)
saveRDS(markers, file = paste0("./lung/E-MTAB-13530/",str,"_T1_markers.rds"))
saveRDS(sce_s, file = paste0("./lung/E-MTAB-13530/",str,"_T1_sce.rds"))




####tcell
str <- "P25"
sce <- readRDS(paste0("./lung/E-MTAB-13530/",str,"_T1_sce.rds"))
markers <- readRDS(paste0("./lung/E-MTAB-13530/",str,"_T1_markers.rds"))

# genes_of_interest <- c("CD4", "CD3D", "CD3E","CD2","IL7R")
# FeaturePlot(sce, features = genes_of_interest)
# 
# genes_of_interest <- c("CD8A", "CD8B", "CD3D","CD3E","CD2")
# FeaturePlot(sce, features = genes_of_interest)
# genes_of_interest <- c("CD4", "CD3D", "CD3E","CD2","IL7R","CD8A", "CD8B", "CD3D","CD3E","CD2")
# FeaturePlot(sce, features = genes_of_interest)


FeaturePlot(sce, features = c("CD3D", "CD3E", "CD3G"))

sce_p19 <- readRDS(paste0("./lung/E-MTAB-13530/", "p19", "_T1_sce.rds"))
sce_p11 <- readRDS(paste0("./lung/E-MTAB-13530/", "p11", "_T1_sce.rds"))
sce_p10 <- readRDS(paste0("./lung/E-MTAB-13530/", "p10", "_T1_sce.rds"))
sce_p25 <- readRDS(paste0("./lung/E-MTAB-13530/", "p25", "_T1_sce.rds"))

sce_p19 <- subset(sce_p19, seurat_clusters == 7)
sce_p11 <- subset(sce_p11, seurat_clusters == 5)
sce_p10 <- subset(sce_p10, seurat_clusters == 3)
sce_p25 <- subset(sce_p25, seurat_clusters == 1)

sce_p19$condition <- "LUSC"
sce_p11$condition <- "LUSC"
sce_p10$condition <- "LUAD"
sce_p25$condition <- "LUAD"

sce_combined <- merge(sce_p19, y = c(sce_p11, sce_p10, sce_p25))

sce_combined <- NormalizeData(sce_combined)
sce_combined <- FindVariableFeatures(sce_combined)
sce_combined <- ScaleData(sce_combined)
sce_combined <- RunPCA(sce_combined)
sce_combined <- RunUMAP(sce_combined, dims = 1:20)
sce_combined <- FindNeighbors(sce_combined, dims = 1:20)
sce_combined <- FindClusters(sce_combined, resolution = 0.5)

Idents(sce_combined) <- "condition"
sce_combined <- PrepSCTFindMarkers(sce_combined)

markers <- FindMarkers(sce_combined, ident.1 = "LUSC", ident.2 = "LUAD")

head(markers)
write.csv(markers, file = "./lung/E-MTAB-13530/E_lung_ST-Tcell.csv", row.names = TRUE)

########
mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)
geneset<-lapply(geneset, unique)

sce_s <- readRDS( file = paste0("./lung/E-MTAB-13530/","p11","_T1_sce.rds"))
clusters <- unique(sce_s$seurat_clusters)  
clusters <- sort(clusters)
marker_list <- list()

for (i in 1:(length(clusters)-1)) {
  for (j in (i+1):length(clusters)) {
    cluster1 <- clusters[i]
    cluster2 <- clusters[j]
    markers_comparison <- FindMarkers(sce_s, ident.1 = cluster1, ident.2 = cluster2,logfc.threshold = 0)
    markers_comparison$cluster1 <- cluster1
    markers_comparison$cluster2 <- cluster2
    marker_list[[paste(cluster1, cluster2, sep = "_vs_")]] <- markers_comparison
  }
}
datasetname <- "igsea"
sigma.correction="GeneCluster"
method = "twoweight"  #"oneweight" "noweight"
datatype="no"
final_result <- data.frame()

for (comparison_name in names(marker_list)) {
  markers_comparison <- marker_list[[comparison_name]]
  write.csv(markers_comparison, file = paste0("./lung/E-MTAB-13530/", comparison_name, "p10_markers.csv"))
  
  de_result <- markers_comparison
  ranks <- de_result$avg_log2FC
  names(ranks) <- rownames(de_result)
  igsea_result<- iGSEA.input(ranks = ranks, geneset = geneset,
                             method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)
  
  
  datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))
  
  index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
  neg_result<-datasetdata[which(index == -1),1:15]
  pos_result<-datasetdata[which(index == 1),c(1,16:29)]
  neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
  pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
  neg_result<-neg_result[order(neg_result$NES),]
  pos_result<-pos_result[order(pos_result$NES),]
  neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                         side=rep("neg",nrow(neg_result)),neg_result)
  pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                         side=rep("pos",nrow(pos_result)),pos_result)
  colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                            "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                            "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                            "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
  colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                            "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                            "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                            "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
  a <- rbind(pos_result,neg_result)
  library(dplyr)
  a <- a %>%
    arrange(desc(NES))
  a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
  a <- a[,c("GS","NES")]
  colnames(a)[colnames(a) == "NES"] <- comparison_name
  if (nrow(final_result) == 0) {
    final_result <- a  
  } else {
    final_result <- merge(final_result, a, by = "GS", all = TRUE) 
  }
}

head(final_result)


write.csv(final_result, "./lung/E-MTAB-13530/ST-p10-nes.csv", row.names = FALSE)

library(pheatmap)
library(RColorBrewer)
final_result <- read.csv("./lung/E-MTAB-13530/ST-p10-nes.csv", header = TRUE)

heatmap_data <- final_result[, -1] 

rownames(heatmap_data) <- final_result$GS


heatmap_data_scaled <- t(scale(t(heatmap_data)))  
col_order <- order(colnames(heatmap_data_scaled), decreasing = F) 
heatmap_data_sorted <- heatmap_data_scaled[, col_order]

heatmap_data_sorted <- heatmap_data_sorted[rownames(heatmap_data_top15),]

colnames(heatmap_data_sorted) <- gsub("^X", "", colnames(heatmap_data_sorted))
pheatmap(heatmap_data_sorted,
         cluster_rows = F,        
         cluster_cols = F,       
         show_rownames = TRUE,     
         show_colnames = TRUE,    
         color = colorRampPalette(colors = c("blue","white","red"))(1000),  
         scale = "none",             
         main = "NES Heatmap")      



library(ggplot2)
library(reshape2)
library(RColorBrewer)


NES_mean <- apply(heatmap_data, 1, var, na.rm = TRUE)

top_15_GS <- names(sort(abs(NES_mean), decreasing = TRUE))[1:15]

heatmap_data_top15 <- heatmap_data[top_15_GS, ]
heatmap_data_top15$GS <- rownames(heatmap_data_top15)

heatmap_data_melted <- melt(heatmap_data_top15, id.vars = "GS")


colnames(heatmap_data_melted) <- c("GS", "Comparison", "NES")

heatmap_data_melted$NES <- scale(heatmap_data_melted$NES)

ggplot(heatmap_data_melted, aes(x = Comparison, y = GS, fill = NES)) +
  geom_tile() +  
  scale_fill_gradientn(colors = rev(brewer.pal(9, "RdBu")), 
                       limits = c(min(heatmap_data_melted$NES), max(heatmap_data_melted$NES))) + 
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),  
        axis.title = element_blank(),  
        panel.grid = element_blank(),  
        axis.text = element_text(size = 12)) +  
  labs(title = "Top 15 GS NES Heatmap")  


####ST p19####
library(Seurat) 
library(SeuratData) 
library(tidyverse)
library(sloop)
library(ggplot2)
library(patchwork)
library(dplyr)

# 高像素
image <- Read10X_Image(image.dir = "./lung/E-MTAB-13530/P19_T1/spatial",
                       image.name = "tissue_lowres_image.png")
sce_s <- Load10X_Spatial(data.dir = "./lung/E-MTAB-13530/P19_T1", image = image,
                         filename = "P19_T1-filtered_feature_bc_matrix.h5")
# sce_s <- subset(sce_s, subset = nFeature_Spatial > 200 & nFeature_Spatial < 3000 )
head(sce_s[["slice1"]]@coordinates)
#                    tissue row col imagerow imagecol
# AAACAAGTATCTCCCA-1      1  50 102     1363     3426
# AAACACCAATAACTGC-1      1  59  19     4005     3980
# AAACAGAGCGACTCCT-1      1  14  94     1658     1430
# AAACATTTCCCGGATT-1      1  61  97     1510     4041
# AAACCGGGTAGGTACC-1      1  42  28     3736     3029
# AAACCGTTCGTCCAGG-1      1  52  42     3278     3576

dim(sce_s[["slice1"]]@image)


image_dim <- dim(sce_s[["slice1"]]@image)  # [1] 2000 1956 3
image_height <- image_dim[1]  
image_width <- image_dim[2]  

coordinates <- GetTissueCoordinates(sce_s[["slice1"]])

max_x <- max(coordinates$x)
max_y <- max(coordinates$y)

scale_factor_x <- image_width / max_x
scale_factor_y <- image_height / max_y

coordinates$x <- coordinates$x / scale_factor_x
coordinates$y <- coordinates$y / scale_factor_y

plot2 <- SpatialFeaturePlot(
  sce_s, features = "nCount_Spatial", pt.size.factor = 2) + 
  theme(legend.position = "right")

# plot2 <- plot2 + geom_point(data = coordinates, aes(x = x, y = y), color = "red", size = 0.5)

plot1 <- VlnPlot(sce_s, features = "nCount_Spatial", pt.size = 0.2) + 
  NoLegend()

wrap_plots(plot1, plot2)

sce_s <- SCTransform(sce_s, assay = "Spatial", 
                     return.only.var.genes = FALSE, verbose = FALSE)


SpatialDimPlot(sce_s,alpha = 0)

sce_s <- RunPCA(sce_s, assay = "SCT", verbose = FALSE)
sce_s <- FindNeighbors(sce_s, reduction = "pca", dims = 1:30)
sce_s <- FindClusters(sce_s, verbose = FALSE)
sce_s <- RunUMAP(sce_s, reduction = "pca", dims = 1:30)

p1 <- DimPlot(sce_s, reduction = "umap", label = TRUE)
p2 <- SpatialDimPlot(sce_s, label = TRUE, label.size = 3)
#pt.size.factor = 2)
p1 + p2

markers <- FindAllMarkers(sce_s)



str <- "P19"
# str <- "P11"
# str <- "P10"
# str <- "P25"
sce <- readRDS(paste0("./lung/E-MTAB-13530/",str,"_T1_sce.rds"))
markers <- readRDS(paste0("./lung/E-MTAB-13530/",str,"_T1_markers.rds"))

# 绘制多个基因的空间分布图
# genes_of_interest <- c("CD4", "CD3D", "CD3E","CD2","IL7R")
# FeaturePlot(sce, features = genes_of_interest)
# 
# genes_of_interest <- c("CD8A", "CD8B", "CD3D","CD3E","CD2")
# FeaturePlot(sce, features = genes_of_interest)
# genes_of_interest <- c("CD4", "CD3D", "CD3E","CD2","IL7R","CD8A", "CD8B", "CD3D","CD3E","CD2")
# FeaturePlot(sce, features = genes_of_interest)


# FeaturePlot(sce, features = c("CD3D", "CD3E", "CD3G"))

FeaturePlot(sce, features = c("CD3D", "CD3E", "CD3G","SOX2","KRT14", "KRT5", "TP63","EPCAM","MKI67","PCNA","MCM2","NAPSA"))
FeaturePlot(sce, features = c("CD3D", "CD3E", "CD3G","SOX2","KRT14", "KRT5", "TP63","EPCAM","MKI67","PCNA","MCM2","NAPSA","NKX2-1"))
# row_names <- rownames(sce)


VlnPlot(
  sce_s,
  features = c("KRT14", "KRT5", "TP63", "EPCAM"),
  group.by = "seurat_clusters",  
  pt.size = 0.1,
  stack = FALSE,
  flip = FALSE
)

sce_subset <- subset(sce_s, idents = c("1", "4"))

sce_subset$condition <- ifelse(sce_subset$seurat_clusters == "1", "High", "Low")
sce_combined <- sce_subset
sce_combined <- NormalizeData(sce_combined)
sce_combined <- FindVariableFeatures(sce_combined)
sce_combined <- ScaleData(sce_combined)
sce_combined <- RunPCA(sce_combined)
sce_combined <- RunUMAP(sce_combined, dims = 1:20)
sce_combined <- FindNeighbors(sce_combined, dims = 1:20)
sce_combined <- FindClusters(sce_combined, resolution = 0.5)

Idents(sce_combined) <- "condition"
sce_combined <- PrepSCTFindMarkers(sce_combined)

markers <- FindMarkers(sce_combined, ident.1 = "High", ident.2 = "Low")
write.csv(markers, file = "./lung/E-MTAB-13530/E_lung_ST-p19.csv", row.names = TRUE)

#hallmark
mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)
geneset_hallmark<-lapply(geneset, unique)

mdb_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
mdb_kegg = mdb_c2 [grep("^KEGG",mdb_c2 $gs_name),]
geneset_kegg<- mdb_kegg %>% split(x = .$gene_symbol, f = .$gs_name)
geneset_kegg<-lapply(geneset_kegg, unique)

species <- "Homo sapiens"
go_bp <- msigdbr(species = species, category = "C5", subcategory = "GO:BP")

head(go_bp)
gene_sets2 <- split(go_bp$gene_symbol, go_bp$gs_name)


datasetname <- "E13526"
i=1
sigma.correction="GeneCluster"
method = "twoweight"  
datatype="no"
de_result <- read.csv("./lung/E-MTAB-13530/E_lung_ST-p19.csv", header = TRUE, stringsAsFactors = FALSE)
ranks <- de_result$avg_log2FC
names(ranks) <- de_result$X
geneset <- gene_sets2
igsea_result<- iGSEA.input(ranks = ranks, geneset = geneset,
                           method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)


datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)
a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
a_plot <- a[1:50,]

ggplot(a_plot, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "iGSEA") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )

sig_genes <- de_result$X[abs(de_result$avg_log2FC) > 1]

entrez_genes <- bitr(sig_genes, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")

go_types <- c("BP")
go_list <- list()

for (go in go_types) {
  ego <- enrichGO(
    gene          = entrez_genes$ENTREZID,
    OrgDb         = org.Hs.eg.db,
    ont           = go,
    pAdjustMethod = "BH",
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
  

  ego_df <- ego@result %>%
    dplyr::filter(p.adjust < 0.05) %>%
    arrange(p.adjust) %>%
    slice_head(n = 15) %>%
    mutate(
      ONTOLOGY = go,
      GeneRatio_num = sapply(strsplit(GeneRatio, "/"), function(x) {
        as.numeric(x[1]) / as.numeric(x[2])
      })
    )
  
  go_list[[go]] <- ego_df
}


combined_go <- bind_rows(go_list)

combined_go$Description <- toupper(combined_go$Description)
combined_go$Description <- stringr::str_wrap(combined_go$Description, width = 40)

combined_go <- combined_go %>%
  arrange(desc(GeneRatio_num))

combined_go$Description <- factor(combined_go$Description, levels = rev(unique(combined_go$Description)))

ggplot(combined_go, aes(x = GeneRatio_num, y = Description)) +
  geom_point(aes(size = Count, color = p.adjust)) +
  scale_color_gradient(low = "#BC3C29", high = "#0072B5") +
  facet_wrap(~ONTOLOGY, scales = "free_y", ncol = 1, strip.position = "right") +
  labs(title = "GO Enrichment Analysis",
       x = "Gene Ratio", y = "GO Term",
       color = "p.adjust", size = "Count") +
  theme_bw(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(face = "bold"),
    panel.spacing = unit(1, "lines")
  )
####DPT####
####Colorectal Cancer Cells Enter a Diapause-like DTP State to Survive Chemotherapy####
setwd("./DTP/GSE145356_RAW")
files <- list.files(pattern = ".txt.gz$")
count_list <- lapply(files, function(file) {
  read.table(file, header = FALSE, row.names = 1)
})
setwd("..")
setwd("..")
names(count_list) <- gsub(".txt.gz", "", files)
count_list <- lapply(1:length(count_list), function(i) {
  colnames(count_list[[i]]) <- names(count_list)[i]
  return(count_list[[i]])
})

counts <- do.call(cbind, count_list)
counts <- counts[str_length(rownames(counts))<20,]
rownames(counts) <- substr(rownames(counts),1,15)

library(biomaRt)
library(stringr)
mart <- useMart("ensembl","hsapiens_gene_ensembl")
dataset = listDatasets(mart)
mydataset = useDataset("hsapiens_gene_ensembl",mart = mart)
hg_symbols <- getBM(attributes=c('ensembl_gene_id','external_gene_name'), 
                    filters = 'ensembl_gene_id', values = rownames(counts), mart = mydataset)
hg_symbols <- hg_symbols[which(hg_symbols$external_gene_name != ""),]
hg_symbols <- hg_symbols[!duplicated(hg_symbols$ensembl_gene_id),] 
rownames(hg_symbols) <- hg_symbols$ensembl_gene_id

comgene <- intersect(rownames(counts),rownames(hg_symbols))
counts <- counts[comgene,]

hg_symbols <- hg_symbols[comgene,]
identical(rownames(counts),rownames(hg_symbols)) 

counts$gene <- as.character(hg_symbols$external_gene_name)
counts <- counts[!duplicated(counts$gene),] 
rownames(counts) <- counts$gene
counts <- counts[,-ncol(counts)] 



library(GEOquery)
gse <- getGEO("GSE145356", GSEMatrix = TRUE)
pheno_data <- pData(gse[[1]])
head(pheno_data)
sample_titles <- pheno_data$`origin:ch1`
sample_name <- rownames(pheno_data)
sample_titles <- gsub("^xenograft - ", "", sample_titles)
sample_titles[1:15] <- paste0("BRCD_", sample_titles[1:15])


library(edgeR)
library(limma)
# groups_to_keep <- c("DMSO", "CPT-11", "CPT-11 Resistant", "BRCD_DMSO", "BRCD_CPT-11 Regrowth")
# group <- sample_titles
# datacounts <- counts[,group %in% groups_to_keep]
# group <- group[group %in% groups_to_keep]
# group[group == "BRCD_DMSO"] <- "DMSO"
# group <- factor(group)  
# dge <- DGEList(counts = datacounts, group = group)
groups_to_keep <- c("DMSO", "CPT-11", "CPT-11 Resistant", "BRCD_DMSO", "BRCD_CPT-11 Regrowth")
# groups_to_keep <- c("DMSO", "CPT-11", "CPT-11 Resistant", "BRCD_CPT-11 Regrowth")
group <- sample_titles
datacounts <- counts
colnames(datacounts) <- paste0(sub("^([^_]+_).*", "\\1", colnames(datacounts)),group)
datacounts <- datacounts[,group %in% groups_to_keep]
group <- group[group %in% groups_to_keep]


# datatype="norm"
# 
# max(datacounts)
# min(datacounts)
# # datacounts <- dataclean(datacounts,group)
# if(datatype=="norm&log"){
#   
#   head(datacounts)
#   datacounts<-norm.rnaseq(datacounts)
#   head(datacounts)
# }else if(datatype=="log"){
#   datacounts<-log2(datacounts+1)
# }else if(datatype=="norm"){
#   datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
# }else if(datatype=="no"){
# 
# }else{
#   warning("datatype should be norm&log or log or no")
# }
# 
# datacounts<-drop_gene(datacounts)


dge <- DGEList(counts = datacounts, group = group)


keep <- filterByExpr(dge)
dge <- dge[keep, , keep.lib.sizes=FALSE]

dge <- calcNormFactors(dge)

v <- voom(dge, plot = TRUE)

# design <- model.matrix(~group)
# fit <- lmFit(v, design)
# fit <- eBayes(fit)
# topTable(fit)  

# z-score normalization by row (gene)
z_scores <- t(scale(t(v$E)))  # v$E - logCPM 

# 检查是否有 NA
z_scores[is.na(z_scores)] <- 0

pca_result <- prcomp(t(z_scores), scale. = FALSE)  
pca_df <- as.data.frame(pca_result$x)
pca_df$Group <- group
ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 4, alpha = 0.8) +
  theme_minimal(base_size = 14) +
  labs(
    title = "PCA",
    x = paste0("PC1 (", round(100 * summary(pca_result)$importance[2,1], 1), "%)"),
    y = paste0("PC2 (", round(100 * summary(pca_result)$importance[2,2], 1), "%)")
  ) +
  scale_color_manual(values = c("black", "red", "gray", "blue","green"))+  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )
ggsave("./DTP/GSE145356-PCA.pdf", device = "pdf", width = 6, height = 6)

genes <- data[[1]]
weights <- data[[2]]
names(weights) <- genes

common_genes <- intersect(genes, rownames(z_scores))
weights <- weights[common_genes]
# setdiff(names(weights),df$gene)
# setdiff(df$gene,names(weights))

z_sub <- z_scores[common_genes, , drop = FALSE]

signature_scores <- colSums(z_sub * weights)

signature_scores/nrow(z_sub)

set.seed(10) 
genesub <- sample(rownames(z_scores), nrow(z_sub), replace = FALSE)
z_sub_2 <- z_scores[genesub, , drop = FALSE]

signature_scores_2 <- colSums(z_sub_2 * weights)

df <- data.frame(
  sample = names(signature_scores),
  group = gsub("^BRCD_", "", group),
  Signature1 = signature_scores / nrow(z_sub),
  Signature2 = signature_scores_2 / nrow(z_sub)
)

library(tidyr)
df_long <- pivot_longer(df,
                        cols = c("Signature1", "Signature2"),
                        names_to = "Signature",
                        values_to = "Score")
df_long$group <- factor(df_long$group)
df_long$Signature <- factor(df_long$Signature,
                            levels = c("Signature1", "Signature2"),
                            labels = c("Embryonic Pausing Signature", "Random Signature"))
saveRDS(df_long, file = "./DTP/GSE145356-EmbryonicPausingSignature_zscore.rds")
# "Embryonic Pausing Signatures", "Random Signatures"
ggplot(df_long, aes(x = Signature, y = Score, color = group)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.6), size = 2, alpha = 0.7) +
  stat_summary(fun = mean,
               fun.min = function(x) mean(x) - sd(x),
               fun.max = function(x) mean(x) + sd(x),
               geom = "errorbar",
               width = 0.2,
               position = position_dodge(width = 0.6)) +
  stat_summary(fun = mean,
               geom = "point",
               shape = 95,
               size = 5,
               position = position_dodge(width = 0.6)) +
  theme_minimal() +
  labs(title = "Embryonic Pausing Signature",
       x = NULL, y = "Signature Score") +
  scale_color_brewer(palette = "Dark2") +
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text( hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )
ggsave("./DTP/GSE145356-EmbryonicPausingSignature_zscore.pdf", device = "pdf", width = 6, height = 6)


rownames(z_sub_2) <- rownames(z_sub)
sig_up_1 <- z_sub[weights == 1,]
sig_up_2 <- z_sub_2[weights == 1,]
sig_down_1 <- z_sub[weights == -1,]
sig_down_2 <- z_sub_2[weights == -1,]

library(tidyverse)


mat_to_long <- function(mat, sig_type, reg_type) {
  mat %>%
    as.data.frame() %>%
    rownames_to_column(var = "Gene") %>%
    pivot_longer(-Gene, names_to = "Sample", values_to = "Zscore") %>%
    mutate(SignatureType = sig_type,        # "Signature" or "Random"
           RegulationType = reg_type)       # "Upregulated" or "Downregulated"
}


df_up_sig <- mat_to_long(sig_up_1, "Embryonic Pausing Signatures", "Upregulated")
df_up_rand <- mat_to_long(sig_up_2, "Random Signatures", "Upregulated")
df_down_sig <- mat_to_long(sig_down_1, "Embryonic Pausing Signatures", "Downregulated")
df_down_rand <- mat_to_long(sig_down_2, "Random Signatures", "Downregulated")


df_all <- bind_rows(df_up_sig, df_up_rand, df_down_sig, df_down_rand)

sample_group_df <- data.frame(Sample = colnames(z_sub), Group = gsub("^BRCD_", "", group))

df_all <- left_join(df_all, sample_group_df, by = "Sample")
ggplot(df_all, aes(x = interaction(RegulationType, SignatureType), 
                   y = Zscore, fill = Group)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.75),width = 0.5) +
  geom_jitter(aes(color = Group), 
              size = 1.5, alpha = 0.2,
              position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75)) +
  facet_wrap(~ RegulationType, scales = "free_x") + 
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )
ggsave("./DTP/GSE145356-EmbryonicPausingSignature_zscore2.pdf", device = "pdf", width = 6, height = 6)







library(edgeR)
library(limma)
groups_to_keep <- c("DMSO", "CPT-11", "CPT-11 Resistant", "BRCD_DMSO", "BRCD_CPT-11 Regrowth")
# groups_to_keep <- c("DMSO", "CPT-11", "CPT-11 Resistant", "BRCD_DMSO")
group <- sample_titles
datacounts <- counts
colnames(datacounts) <- paste0(sub("^([^_]+_).*", "\\1", colnames(datacounts)),group)
datacounts <- datacounts[,group %in% groups_to_keep]
group <- group[group %in% groups_to_keep]


top_genes <- order(gene_variance, decreasing = TRUE)[1:500]  


top_genes_data <- z_scores[top_genes, ]


dist_matrix <- dist(t(top_genes_data)) 
hc <- hclust(dist_matrix, method = "ward.D")  


pdf("./DTP/GSE145356-clu.pdf", width = 10, height = 10)
plot(hc, main = "Hierarchical Clustering of Samples Based on Top 500 Genes", xlab = "", sub = "")
dev.off()


setwd("./DTP/GSE145356_RAW")
files <- list.files(pattern = ".txt.gz$")
count_list <- lapply(files, function(file) {
  read.table(file, header = FALSE, row.names = 1)
})
setwd("..")
setwd("..")
names(count_list) <- gsub(".txt.gz", "", files)
count_list <- lapply(1:length(count_list), function(i) {
  colnames(count_list[[i]]) <- names(count_list)[i]
  return(count_list[[i]])
})

counts <- do.call(cbind, count_list)
counts <- counts[str_length(rownames(counts))<20,]
rownames(counts) <- substr(rownames(counts),1,15)

library(biomaRt)
mart <- useMart("ensembl","hsapiens_gene_ensembl")
dataset = listDatasets(mart)
mydataset = useDataset("hsapiens_gene_ensembl",mart = mart)
hg_symbols <- getBM(attributes=c('ensembl_gene_id','external_gene_name'), 
                    filters = 'ensembl_gene_id', values = rownames(counts), mart = mydataset)
hg_symbols <- hg_symbols[which(hg_symbols$external_gene_name != ""),]
hg_symbols <- hg_symbols[!duplicated(hg_symbols$ensembl_gene_id),] 
rownames(hg_symbols) <- hg_symbols$ensembl_gene_id

comgene <- intersect(rownames(counts),rownames(hg_symbols))
counts <- counts[comgene,]

hg_symbols <- hg_symbols[comgene,]
identical(rownames(counts),rownames(hg_symbols)) 

counts$gene <- as.character(hg_symbols$external_gene_name)
counts <- counts[!duplicated(counts$gene),] 
rownames(counts) <- counts$gene
counts <- counts[,-ncol(counts)] 



library(GEOquery)
gse <- getGEO("GSE145356", GSEMatrix = TRUE)
pheno_data <- pData(gse[[1]])
head(pheno_data)
sample_titles <- pheno_data$`origin:ch1`
sample_name <- rownames(pheno_data)
sample_titles <- gsub("^xenograft - ", "", sample_titles)
sample_titles[1:15] <- paste0("BRCD_", sample_titles[1:15])



groups_to_keep <- c("DMSO", "CPT-11", "CPT-11 Resistant", "BRCD_DMSO", "BRCD_CPT-11 Regrowth")
group <- sample_titles
counts <- counts
colnames(counts) <- paste0(sub("^([^_]+_).*", "\\1", colnames(counts)),group)
counts <- counts[,group %in% groups_to_keep]
group <- group[group %in% groups_to_keep]

picksample <- c(10,11,12,13,14,15,16,1,2,3) #"CPT11"

# picksample <- c(7,8,9,13,14,15,16,1,2,3) #"Resistant"

# picksample <- c(4,5,6,13,14,15,16,1,2,3) #"Regrowth"

group <- gsub("^BRCD_", "", group)
group <- group[picksample]
counts <- counts[,picksample]

conditions = data.frame(sample=colnames(counts),
                        group=factor(ifelse(group %in% c("DMSO"),"control","exp"),
                                     levels = c("control","exp"))) %>%
  column_to_rownames("sample")


#hallmark
mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)
geneset<-lapply(geneset, unique)

datacounts <- counts
group <- conditions
rownames_original <- rownames(datacounts)
colnames_original <- colnames(datacounts)
datacounts <- as.data.frame(lapply(datacounts, as.numeric))
rownames(datacounts) <- rownames_original
colnames(datacounts) <- colnames_original
# igsea_cor_notlog_chip_notnorm <- pluscode.igsea.geneset(datacounts, group, geneset ,wd = getwd() , datasetname, sigma.correction="GeneCluster", method = "twoweight",datatype="norm")
# 
# datasetdata <- merge(igsea_cor_notlog_chip_notnorm$igsea_neg, igsea_cor_notlog_chip_notnorm$igsea_pos, by = c( "GS"))
# index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
# neg_result<-datasetdata[which(index == -1),1:15]
# pos_result<-datasetdata[which(index == 1),c(1,16:29)]
# neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
# pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
# neg_result
# pos_result
igsea_logfc <- pluscode.deseq.igsea.geneset(datacounts, group, geneset, wd = getwd(), datasetname, sigma.correction="GeneCluster", method = "twoweight", datatype="no")
datasetdata <- merge(igsea_logfc$igsea_neg, igsea_logfc$igsea_pos, by = c( "GS"))
index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
datasetname <- "GSE145356"
neg_result<-data.frame(datasetname=rep(datasetname,nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname,nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)
write_xlsx(a, path = "./DTP/GSE145356-deseqlog2fc-ctrl.xlsx")

a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
a_plot <- a
ggplot(a_plot, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "Gene Set Enrichment Analysis") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text( hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )


datacounts
group
datasetname <- "igsea"
sigma.correction="GeneCluster"
method = "twoweight"  #"oneweight" "noweight"
datatype="norm"

max(datacounts)
min(datacounts)
# datacounts <- dataclean(datacounts,group)
if(datatype=="norm&log"){
  
  head(datacounts)
  datacounts<-norm.rnaseq(datacounts)
  head(datacounts)
}else if(datatype=="log"){
  datacounts<-log2(datacounts+1)
}else if(datatype=="norm"){
  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
}else if(datatype=="no"){
  
}else{
  warning("datatype should be norm&log or log or no")
}

datacounts<-drop_gene(datacounts)


gene.labels <- rownames(datacounts)
datacounts <- as.matrix(datacounts)


class.v<-numeric()
for (i in 1:length(group$group)) {
  if(group$group[i]==group$group[1])
    class.v[i]<-0
  else
    class.v[i]<-1
}

if(levels(group$group)[1]==group$group[1]){
  reverse.sign <- TRUE
}else{
  reverse.sign <- FALSE
}

geneset <- lapply(geneset, unique)
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)


datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname,nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname,nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")


# gseaplot(igsea_result,1) 
# gseaplot(igsea_result,"KEGG_BASE_EXCISION_REPAIR")

a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)


a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
a_plot <- a

ggplot(a_plot, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "Gene Set Enrichment Analysis") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text( hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )

#cor
# corSNR_CPT <- igsea_result$cor
# corSNR_Resistant <- igsea_result$cor
# corSNR_Regrowth <- igsea_result$cor
# cor_list <- list(
#   corSNR_CPT = corSNR_CPT,
#   corSNR_Resistant = corSNR_Resistant,
#   corSNR_Regrowth = corSNR_Regrowth
# )
# 
# saveRDS(cor_list, "./DTP/GSE145356_corSNR_all_conditions.rds")


# ggplot(pcaData, aes(PC1, PC2, color=group)) +
#   geom_point(size=3) +
#   stat_ellipse(type = "norm", linetype = "dashed", size = 1) +
#   xlab(paste0("PC1: ", percentVar[1], "% variance")) +
#   ylab(paste0("PC2: ", percentVar[2], "% variance")) +
#   theme_bw()+
#   theme(legend.title = element_blank())
# ....group <- group[group %in% groups_to_keep]
library(DESeq2)
library(tidyverse)

datacounts <- counts
group <- group
group <- gsub("^BRCD_", "", group)
conditions = data.frame(sample=colnames(datacounts),
                        group=factor(group)) %>%
  column_to_rownames("sample")

rownames_original <- rownames(datacounts)
colnames_original <- colnames(datacounts)
datacounts <- as.data.frame(lapply(datacounts, as.numeric))
rownames(datacounts) <- rownames_original
colnames(datacounts) <- colnames_original
dds <- DESeqDataSetFromMatrix(countData = datacounts,
                              colData = conditions,
                              design = ~ group)


dds <- dds[rowSums(counts(dds)) > 10, ]  
dds <- DESeq(dds)

# 1. DTP vs CTRL
res_dtp <- results(dds, contrast = c("group", "CPT-11", "DMSO")) %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  mutate(baseMean = baseMean)

# 2. Regrowth vs CTRL
res_regrowth <- results(dds, contrast = c("group", "CPT-11 Regrowth", "DMSO")) %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  mutate(baseMean = baseMean)

res_resistant <- results(dds, contrast = c("group", "CPT-11 Resistant", "DMSO")) %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  mutate(baseMean = baseMean)

plot_diff_exp <- function(result_df, title) {
  result_df <- result_df %>%
    # drop_na() %>%  # This will remove any rows with NA values
    mutate(
      sig = ifelse(pvalue < 0.05 & padj < 0.05 & (abs(log2FoldChange) > 1 | abs(log2FoldChange) < -1), "Significant", "Not Sig."),
      # sig = ifelse(pvalue < 0.05 & padj < 0.05 & (abs(log2FoldChange) > 0.585 | abs(log2FoldChange) < -0.585), "Significant", "Not Sig."),
      # sig = ifelse(pvalue < 0.05 & padj < 0.05 & abs(log2FoldChange) > 2, "Significant", "Not Sig."),
      sig = factor(sig, levels = c("Significant", "Not Sig."))
    )
  
  ggplot(result_df, aes(x = log2(baseMean + 1), y = log2FoldChange)) +
    geom_point(aes(color = sig), size = 0.6, alpha = 0.8) +
    # scale_color_manual(values = c("Significant" = "#1f77b4", "Not Sig." = "grey")) +
    scale_color_manual(values = c("Significant" = "#1f77b4")) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    theme_minimal() +
    labs(
      title = title,
      x = "log2(Average Expression + 1)",
      y = "log2FoldChange"
    ) +
    theme_minimal() +  
    theme(
      panel.grid = element_blank(),  
      panel.background = element_blank(),  
      axis.line = element_line(color = "black"),  
      axis.text.x = element_text( hjust = 1, size = 12, face = "bold"),  
      axis.text.y = element_text(size = 12, face = "bold"),  
      axis.title = element_text(size = 12, face = "bold"),  
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),  
      legend.position = "bottom"  
    )
}

p1 <- plot_diff_exp(res_dtp, "CPT-11 DTP vs CTRL")
p2 <- plot_diff_exp(res_regrowth, "CPT-11 Regrowth vs CTRL")
p3 <- plot_diff_exp(res_resistant, "CPT-11 Resistant vs CTRL")
library(patchwork)

p1 + p2 +p3 + plot_layout(ncol = 3) + plot_annotation(title = "Differential expression")
ggsave("./DTP/GSE145356-DEG-deseq2log2fc.pdf", device = "pdf", width = 10, height = 4)


cor_list <- readRDS("./DTP/GSE145356_corSNR_all_conditions.rds")
cor_list$corSNR_Resistant
cor_list$corSNR_CPT
cor_list$corSNR_Regrowth

snr <- data.frame(
  gene = names(cor_list$corSNR_Resistant),
  SNR = cor_list$corSNR_Resistant
)
res_dtp <- merge(res_dtp, snr, by = "gene")

snr <- data.frame(
  gene = names(cor_list$corSNR_CPT),
  SNR = cor_list$corSNR_CPT
)
res_regrowth <- merge(res_regrowth, snr, by = "gene")

snr <- data.frame(
  gene = names(cor_list$corSNR_CPT),
  SNR = cor_list$corSNR_CPT
)
res_resistant <- merge(res_resistant, snr, by = "gene")

plot_diff_exp1 <- function(result_df, title) {
  result_df <- result_df %>%
    # drop_na() %>%  # This will remove any rows with NA values
    mutate(
      sig = ifelse(pvalue < 0.05 & padj < 0.05 & (abs(log2FoldChange) > 1 | abs(log2FoldChange) < -1), "Significant", "Not Sig."),
      # sig = ifelse(pvalue < 0.05 & padj < 0.05 & (abs(log2FoldChange) > 0.585 | abs(log2FoldChange) < -0.585), "Significant", "Not Sig."),
      # sig = ifelse(pvalue < 0.05 & padj < 0.05 & abs(log2FoldChange) > 2, "Significant", "Not Sig."),
      sig = factor(sig, levels = c("Significant", "Not Sig."))
    )
  
  ggplot(result_df, aes(x = log2(baseMean + 1), y = SNR)) +
    geom_point(aes(color = sig), size = 0.6, alpha = 0.8) +
    # scale_color_manual(values = c("Significant" = "#1f77b4", "Not Sig." = "grey")) +
    scale_color_manual(values = c("Significant" = "#1f77b4")) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    theme_minimal() +
    labs(
      title = title,
      x = "log2(Average Expression + 1)",
      y = "log2FoldChange"
    ) +
    theme_minimal() +  
    theme(
      panel.grid = element_blank(),  
      panel.background = element_blank(),  
      axis.line = element_line(color = "black"),  
      axis.text.x = element_text( hjust = 1, size = 12, face = "bold"),  
      axis.text.y = element_text(size = 12, face = "bold"),  
      axis.title = element_text(size = 12, face = "bold"),  
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),  
      legend.position = "bottom"  
    )
}

p1 <- plot_diff_exp1(res_dtp, "CPT-11 DTP vs CTRL")
p2 <- plot_diff_exp1(res_regrowth, "CPT-11 Regrowth vs CTRL")
p3 <- plot_diff_exp1(res_resistant, "CPT-11 Resistant vs CTRL")
library(patchwork)

p1 + p2 +p3 + plot_layout(ncol = 3) + plot_annotation(title = "Differential expression")
ggsave("./DTP/GSE145356-DEG-SNR.pdf", device = "pdf", width = 10, height = 4)






datacounts <- counts
group <- group
group <- gsub("^BRCD_", "", group)
picksample <- c(10,11,12,13,14,15,16,1,2,3)

# picksample <- c(7,8,9,13,14,15,16,1,2,3)

# picksample <- c(4,5,6,13,14,15,16,1,2,3)

group <- group[picksample]
datacounts <- datacounts[,picksample]

conditions = data.frame(sample=colnames(datacounts),
                        group=factor(ifelse(group %in% c("DMSO"),"control","exp"),
                                     levels = c("control","exp"))) %>%
  column_to_rownames("sample")

rownames_original <- rownames(datacounts)
colnames_original <- colnames(datacounts)
datacounts <- as.data.frame(lapply(datacounts, as.numeric))
rownames(datacounts) <- rownames_original
colnames(datacounts) <- colnames_original
dds <- DESeqDataSetFromMatrix(countData = datacounts,
                              colData = conditions,
                              design = ~ group)


dds <- DESeq(dds)
resultsNames(dds)
res <- results(dds)

res_deseq2 <- as.data.frame(res)
res_deseq2 <- res_deseq2[res_deseq2$baseMean>0,]
res_deseq2$genes = rownames(res_deseq2)
cluster.genes<- res_deseq2 %>% arrange(desc(log2FoldChange)) %>% dplyr::select(genes,log2FoldChange)
ranks<- deframe(cluster.genes)

corSNR_CPT


common_genes <- intersect(names(corSNR_CPT), names(ranks))


x <- corSNR_CPT[common_genes]
y <- ranks[common_genes]
cor.test(x, y, method = "spearman")
cor.test(x, y, method = "pearson")


# > cor.test(x, y, method = "spearman")
# 
# Spearman's rank correlation rho
# 
# data:  x and y
# S = 4.4399e+11, p-value < 2.2e-16
# alternative hypothesis: true rho is not equal to 0
# sample estimates:
#       rho 
# 0.8604989 
# 
# Warning message:
# In cor.test.default(x, y, method = "spearman") :
#   Cannot compute exact p-value with ties
# > cor.test(x, y, method = "pearson")
# 
# 	Pearson's product-moment correlation
# 
# data:  x and y
# t = 155.17, df = 26727, p-value < 2.2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#   0.6820650 0.6946794
# sample estimates:
#   cor 
# 0.6884243 

# top_n <- 100
# 
# top_genes_1 <- names(sort(corSNR_CPT, decreasing = TRUE))[1:top_n]
# 
# top_genes_2 <- names(sort(ranks, decreasing = FALSE))[1:top_n]
# 
# intersection <- intersect(top_genes_1, top_genes_2)
# union <- union(top_genes_1, top_genes_2)
# jaccard <- length(intersection) / length(union)
# 
# cat("Top", top_n, "Jaccard similarity:", jaccard, "\n")
# plot(x, y, main = "Scatter plot of corSNR_CPT vs ranks",
#      xlab = "corSNR_CPT", ylab = "ranks", pch = 16, col = rgb(0,0,1,0.5))
# df <- data.frame(corSNR_CPT = x, ranks = y)
# cor(df, method = "spearman")


library(readxl)
data <- read_excel("./DTP/mmc6.xlsx", 
                   skip = 2,  
                   col_names = FALSE)  

first_col <- data[[1]]
head(first_col)
# setdiff(first_col, rownames(counts))
# first_col <- intersect(rownames(counts), first_col)



gene_map <- data.frame(
  external_gene_name = c("ATP5J2", "GATSL3", "PHB", "SSSCA1", "SEPW1", "ATP5G1"),
  ensembl_gene_id = c("ENSG00000241468", "ENSG00000239282", "ENSG00000167085",
                      "ENSG00000173465", "ENSG00000178980", "ENSG00000159199")
)

gene_map$updated_name <- hg_symbols[gene_map$ensembl_gene_id, "external_gene_name"]

print(gene_map)

replacement_vec <- setNames(gene_map$updated_name, gene_map$external_gene_name)

first_col_updated <- ifelse(first_col %in% names(replacement_vec), replacement_vec[first_col], first_col)
data[[1]] <- first_col_updated

selected_genes <- data[[1]]
cor_sub <- corSNR_CPT[selected_genes]  
# cor_sub <- cor_list$corSNR_Regrowth[selected_genes]
# 构建数据框用于可视化
df <- data.frame(
  gene = selected_genes,
  cor_value = as.numeric(cor_sub),
  log2FC = ranks[selected_genes] ,
  direction = factor(data[[2]], levels = c(-1, 1), labels = c("Downregulated", "Upregulated"))
)
# library(ggplot2)
# 
# ggplot(df, aes(x = direction, y = cor_value, fill = direction)) +
#   geom_violin(trim = FALSE, alpha = 0.4) +
#   geom_boxplot(width = 0.2, outlier.shape = NA) +
#   theme_minimal() +
#   labs(title = "Gene Statistics by Direction",
#        x = "Direction", y = "Statistic Value") +
#   scale_fill_manual(values = c("Downregulated" = "#4DBBD5", "Upregulated" = "#E64B35")) +
#   theme(legend.position = "none")
# 
# df <- df[order(df$cor_value), ]
# df$gene <- factor(df$gene, levels = df$gene)  
# df <- na.omit(df)
# 
# ggplot(df, aes(x = gene, y = cor_value, color = direction)) +
#   geom_point(size = 2) +
#   coord_flip() +
#   theme_minimal() +
#   labs(title = "Gene Statistics (Sorted)", x = "Gene", y = "Statistic") +
#   scale_color_manual(values = c("Downregulated" = "#4DBBD5", "Upregulated" = "#E64B35"))
# ggplot(df, aes(x = cor_value, fill = direction)) +
#   geom_density(alpha = 0.5) +
#   theme_minimal() +
#   labs(title = "Distribution of Gene Statistics",
#        x = "Statistic Value", y = "Density") +
#   scale_fill_manual(values = c("Downregulated" = "#4DBBD5", "Upregulated" = "#E64B35"))
library(ggplot2)
library(tidyr)
library(dplyr)

df_long <- df %>%
  pivot_longer(cols = c(cor_value, log2FC), 
               names_to = "metric", 
               values_to = "value")

ggplot(df_long, aes(x = direction, y = value, fill = direction)) + 
  geom_violin(trim = FALSE, alpha = 0.4) + 
  geom_boxplot(width = 0.2, outlier.shape = NA) + 
  facet_wrap(~metric, scales = "free_y") +
  theme_minimal() + 
  labs(title = "Gene Statistics by Direction", x = "Direction", y = "Value") +
  scale_fill_manual(values = c("Downregulated" = "#4DBBD5", "Upregulated" = "#E64B35")) + 
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )
ggsave("./DTP/GSE145356-signal-cor-Regrowth.pdf", device = "pdf", width = 6, height = 6)

library(ggplot2)
library(dplyr)
library(tidyr)

df <- df[order(df$cor_value), ]
df$gene <- factor(df$gene, levels = df$gene)  
df <- na.omit(df)

df_long <- df %>%
  pivot_longer(cols = c(cor_value, log2FC), 
               names_to = "metric", 
               values_to = "value")


ggplot(df_long, aes(x = gene, y = value, color = direction)) + 
  geom_point(size = 2) + 
  # coord_flip() + 
  theme_minimal() + 
  facet_wrap(~metric, scales = "free_y") + 
  labs(title = "Gene Statistics (Correlation and Log2 Fold Change)", x = "Gene", y = "Value") +
  scale_color_manual(values = c("Downregulated" = "#4DBBD5", "Upregulated" = "#E64B35"))+
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text( hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )
ggsave("./DTP/GSE145356-signal-cor-dot2.pdf", device = "pdf", width = 18, height = 18)

library(ggplot2)
library(ggrepel)  

library(ggplot2)
library(ggrepel)

df$gene <- as.character(df$gene)
df$label <- ifelse(abs(df$log2FC) > 1, df$gene, NA)

ggplot(df, aes(x = cor_value, y = log2FC, color = direction)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_text_repel(aes(label = label), size = 4, max.overlaps = 20) +
  scale_color_manual(values = c("Downregulated" = "#4DBBD5", "Upregulated" = "#E64B35")) +
  labs(
    title = "Embryonic Pausing Signature",
    x = "SNR",
    y = "log2FoldChange",
    color = "Group"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    legend.position = "bottom"
  )
ggsave("./DTP/GSE145356-signal-cor-dot3.pdf", device = "pdf", width = 6, height = 6)


####DPT lung####
# GSE262597
# GSE264144
# GSE243565
# GSE213102
# GSE193258
rm(list=ls())
library(readxl)
library(GEOquery)
source("./sourcedocument_igsea.R")
GEO_accession <- "GSE243565"
datasets_name <- "GSE243565"

GEO <- getGEO(GEO_accession, getGPL = T, destdir = ".")
group <- pData(GEO[[1]])
library(openxlsx)
exp_data <- read.xlsx("./DTP/GSE243565_normalized.counts.xls")
head(exp_data[, 1:5])
exp_data <- as.data.frame(exp_data[,c(4:31)])
exp_data <- exp_data[!duplicated(exp_data$`GeneName`),]
rownames(exp_data) <- exp_data[[1]]
exp_data <- exp_data[, -1]  


LUAD_samples <- group$description[grepl('^HCC827ASCL1_V',group$description)]
LUSC_samples <- group$description[grepl('^HCC827ASCL1_P',group$description)]

samples_to_use <- c(as.character(LUAD_samples), as.character(LUSC_samples))

intersect(samples_to_use, colnames(exp_data))  
exp_selected <- exp_data[, samples_to_use]


conditions = data.frame(sample=colnames(exp_selected),
                        group=factor(ifelse(colnames(exp_selected) %in% LUSC_samples,"SQ","AD"),
                                     levels = c("AD","SQ"))) %>%
  column_to_rownames("sample") 

datacounts <- exp_selected
group <- conditions

mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)
geneset<-lapply(geneset, unique)

wd = getwd()
datasetname <- "GSE264144"
sigma.correction="GeneCluster"
method = "twoweight"  
datatype="no"

max(datacounts)
min(datacounts)
# datacounts <- dataclean(datacounts,group)
if(datatype=="norm&log"){
  
  head(datacounts)
  datacounts<-norm.rnaseq(datacounts)
  head(datacounts)
}else if(datatype=="log"){
  datacounts<-log2(datacounts+1)
}else if(datatype=="norm"){
  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
}else if(datatype=="no"){
  
}else{
  warning("datatype should be norm&log or log or no")
}

datacounts<-drop_gene(datacounts)


gene.labels <- rownames(datacounts)
datacounts <- as.matrix(datacounts)


class.v<-numeric()
for (i in 1:length(group$group)) {
  if(group$group[i]==group$group[1])
    class.v[i]<-0
  else
    class.v[i]<-1
}

if(levels(group$group)[1]==group$group[1]){
  reverse.sign <- TRUE
}else{
  reverse.sign <- FALSE
}

geneset <- lapply(geneset, unique)
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)


datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)
a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
# a_plot <- a[1:15,]

ggplot(a, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "iGSEA") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )
ggsave("./DTP/GSE243565-NES.pdf", device = "pdf", width = 12, height = 12)



rm(list=ls())
source("./sourcedocument_igsea.R")
GEO_accession <- "GSE193258"
datasets_name <- "GSE193258"
target_pathway <- 'KEGG_NON_SMALL_CELL_LUNG_CANCER'

GEO <- getGEO(GEO_accession, getGPL = T, destdir = ".")
group <- pData(GEO[[1]])

exp_data <- read.table("./DTP/GSE193258_RNAseq_estimated_counts.tsv.gz", header=T, sep="\t")
head(exp_data[, 1:5])
exp_data <- as.data.frame(exp_data)
exp_data <- exp_data[!duplicated(exp_data$`gene`),]
rownames(exp_data) <- exp_data[[1]]
exp_data <- exp_data[, -1]  

LUAD_samples <- group$title[grepl('^PC9_D',group$title)]
LUAD_samples <- gsub(" \\[RNA-seq\\]", "", LUAD_samples)
LUSC_samples <- group$title[grepl('^PC9_osi_DTP',group$title)]
LUSC_samples <- gsub(" \\[RNA-seq\\]", "", LUSC_samples)
samples_to_use <- c(as.character(LUAD_samples), as.character(LUSC_samples))

intersect(samples_to_use, colnames(exp_data))  
exp_selected <- exp_data[, samples_to_use]


conditions = data.frame(sample=colnames(exp_selected),
                        group=factor(ifelse(colnames(exp_selected) %in% LUSC_samples,"SQ","AD"),
                                     levels = c("AD","SQ"))) %>%
  column_to_rownames("sample") 

datacounts <- exp_selected
group <- conditions

mdb_H <- msigdbr(species = "Homo sapiens", category = "H")
geneset<- mdb_H %>% split(x = .$gene_symbol, f = .$gs_name)
geneset<-lapply(geneset, unique)

wd = getwd()
datasetname <- "GSE193258"
sigma.correction="GeneCluster"
method = "twoweight"  
datatype="no"

max(datacounts)
min(datacounts)
# datacounts <- dataclean(datacounts,group)
if(datatype=="norm&log"){
  
  head(datacounts)
  datacounts<-norm.rnaseq(datacounts)
  head(datacounts)
}else if(datatype=="log"){
  datacounts<-log2(datacounts+1)
}else if(datatype=="norm"){
  datacounts<- t(t(datacounts) / colSums(datacounts) * 1e6)
}else if(datatype=="no"){
  
}else{
  warning("datatype should be norm&log or log or no")
}

datacounts<-drop_gene(datacounts)


gene.labels <- rownames(datacounts)
datacounts <- as.matrix(datacounts)


class.v<-numeric()
for (i in 1:length(group$group)) {
  if(group$group[i]==group$group[1])
    class.v[i]<-0
  else
    class.v[i]<-1
}

if(levels(group$group)[1]==group$group[1]){
  reverse.sign <- TRUE
}else{
  reverse.sign <- FALSE
}

geneset <- lapply(geneset, unique)
igsea_result<- iGSEA(geneMatrix = datacounts, gene.labels = gene.labels, class.labels = class.v, geneset = geneset,
                     method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)


datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)
a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
# a_plot <- a[1:15,]

ggplot(a, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "iGSEA") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )
ggsave("./DTP/GSE193258-NES.pdf", device = "pdf", width = 12, height = 12)

####GSE189639####
library(Seurat)
library(tidyverse)
library(patchwork)
library(SingleCellExperiment)
library(scater)
library(scran)

files <- list(
  PT   = "./DTP/GSE189638_RAW/GSM5705299_2214004_JCC287_PC9_MOCK2_GEX.filtered_feature_bc_matrix.h5",
  PS1D = "./DTP/GSE189638_RAW/GSM5705300_2214005_JCC287_PC9_1d_rel_GEX.filtered_feature_bc_matrix.h5",
  PS3D = "./DTP/GSE189638_RAW/GSM5705301_2214006_JCC287_PC9_3d_rel_GEX.filtered_feature_bc_matrix.h5",
  PS7D = "./DTP/GSE189638_RAW/GSM5705302_2214007_JCC287_PC9_1w_rel_GEX.filtered_feature_bc_matrix.h5"
)

seurat_list <- lapply(names(files), function(name) {
  data <- Read10X_h5(files[[name]])
  seurat <- CreateSeuratObject(counts = data, project = name)
  seurat$sample <- name  
  return(seurat)
})
names(seurat_list) <- names(files) 
sapply(seurat_list, function(obj) {
  c(Cells = ncol(obj), Genes = nrow(obj))
})

qc_params <- list(
  PT = list(min_genes = 3500, max_genes = 10000, max_mito = 25, min_ribo = 10),
  PS1D = list(min_genes = 1000, max_genes = 10000, max_mito = 10, min_ribo = 0),
  PS3D = list(min_genes = 1000, max_genes = 10000, max_mito = 20, min_ribo = 0),
  PS7D = list(min_genes = 1500, max_genes = 9500,  max_mito = 20, min_ribo = 0)
)

# exclude_genes <- c()
exclude_genes <- c("MALAT1", "FTL", "FTH1", "^MT-", "^RPS", "^RPL")
filter_seurat_object <- function(seurat_obj, sample_name, params) {
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")
  seurat_obj[["percent.ribo"]] <- PercentageFeatureSet(seurat_obj, pattern = "^RPS|^RPL")
  
  min_cells <- 0.0015 * ncol(seurat_obj)
  counts <- GetAssayData(seurat_obj, slot = "counts")
  keep_genes <- rowSums(counts > 0) > min_cells
  seurat_obj <- subset(seurat_obj, features = names(keep_genes[keep_genes]))
  
  
  # seurat_obj <- seurat_obj[!(rownames(seurat_obj) %in% exclude_genes), ]
  
  seurat_obj <- subset(seurat_obj, 
                       subset = nFeature_RNA > params$min_genes & 
                         nFeature_RNA < params$max_genes &
                         percent.mt < params$max_mito &
                         percent.ribo > params$min_ribo)
  
  return(seurat_obj)
}
seurat_filtered_list <- lapply(names(seurat_list), function(name) {
  obj <- seurat_list[[name]]
  params <- qc_params[[name]]
  filtered_obj <- filter_seurat_object(obj, name, params)
  return(filtered_obj)
})


names(seurat_filtered_list) <- names(seurat_list)

sapply(seurat_filtered_list, function(obj) {
  c(Cells = ncol(obj), Genes = nrow(obj))
})

seurat_filtered_list <- lapply(seurat_filtered_list, function(obj) {
  SCTransform(obj, vars.to.regress = "percent.mt", verbose = FALSE)
})

features <- SelectIntegrationFeatures(object.list = seurat_filtered_list, nfeatures = 3000)

seurat_filtered_list <- PrepSCTIntegration(object.list = seurat_filtered_list, anchor.features = features)

anchors <- FindIntegrationAnchors(object.list = seurat_filtered_list, normalization.method = "SCT", anchor.features = features)
saveRDS(anchors, file = "./DTP/GSE189638_RAW/anchors_SCT.rds")

seurat_integrated <- IntegrateData(anchorset = anchors, normalization.method = "SCT")

# PCA
seurat_integrated <- RunPCA(seurat_integrated, verbose = FALSE)
DimPlot(seurat_integrated, reduction = "pca") + 
  ggtitle("PCA Plot") + 
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    legend.position = "bottom"
  )

# top10 <- head(VariableFeatures(seurat_integrated), 10)
# 
# plot1 <- VariableFeaturePlot(seurat_integrated)
# 
# plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
# 
# plot2 + 
#   ggtitle("Highly Variable Genes") + 
#   theme(
#     panel.grid = element_blank(),
#     panel.background = element_blank(),
#     axis.line = element_line(color = "black"),
#     axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),
#     axis.text.y = element_text(size = 12, face = "bold"),
#     axis.title = element_text(size = 12, face = "bold"),
#     plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
#     legend.position = "bottom"
#   )


ElbowPlot(seurat_integrated, ndims = 50) + 
  ggtitle("Elbow Plot") + 
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    legend.position = "bottom"
  )

p <- ElbowPlot(seurat_integrated, ndims = 40)
print(p)
saveRDS(seurat_integrated, file = "./DTP/GSE189638_RAW/seurat_integrated.rds")

seurat_integrated2 <- RunUMAP(seurat_integrated, dims = 1:28)

seurat_integrated2 <- FindNeighbors(seurat_integrated2, dims = 1:28)
seurat_integrated2 <- FindClusters(seurat_integrated2, resolution = 0.6)

DimPlot(seurat_integrated2, reduction = "umap", group.by = "sample", label = TRUE) + NoLegend()
DimPlot(seurat_integrated2, reduction = "umap", label = TRUE, repel = TRUE)

library(Seurat)
library(ggplot2)
seurat_split <- SplitObject(seurat_integrated2, split.by = "sample")

umap_plots <- lapply(names(seurat_split), function(samp) {
  p <- DimPlot(seurat_split[[samp]], reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
    ggtitle(paste("UMAP of", samp))
  print(p)
  return(p)
})

for (i in seq_along(umap_plots)) {
  ggsave(filename = paste0("./DTP/GSE189638_RAW/",names(seurat_split)[i], "_umap28_6.pdf"), plot = umap_plots[[i]], width = 6, height = 5)
}

meta <- seurat_integrated2@meta.data

cluster_counts <- as.data.frame(table(meta$sample, meta$seurat_clusters))
colnames(cluster_counts) <- c("Sample", "Cluster", "CellCount")

print(cluster_counts)
library(ggplot2)

ggplot(cluster_counts, aes(x = Sample, y = CellCount, fill = Cluster)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "Cell count per cluster in each sample", y = "Number of cells") +
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"), 
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5), 
    legend.position = "bottom" 
  )
ggsave("./DTP/GSE189638_RAW/DTP_28_6_sample.pdf", device = "pdf", width = 12, height = 12)
ggplot(cluster_counts, aes(x = Cluster, y = CellCount, fill = Sample)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "Cell count per sample in each cluster", y = "Number of cells") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    legend.position = "bottom"
  )
ggsave("./DTP/GSE189638_RAW/DTP_28_6.pdf", device = "pdf", width = 12, height = 12)
library(dplyr)

ps1d_percent <- cluster_counts %>%
  group_by(Cluster) %>%
  mutate(TotalCells = sum(CellCount)) %>%
  filter(Sample == "PS1D") %>%
  mutate(PS1D_Percent = CellCount / TotalCells * 100) %>%
  ungroup()


print(ps1d_percent)

markers <- FindAllMarkers(seurat_integrated2, only.pos = TRUE)
cluster2_markers <- markers %>% filter(cluster == 2)

cluster2_cells <- WhichCells(seurat_integrated2, idents = "2")

meta <- seurat_integrated2@meta.data[cluster2_cells, ]

meta$cell_id <- gsub("_\\d+$", "", rownames(meta))

meta$sample_code <- gsub(".*_(\\d+)$", "\\1", rownames(meta))

pt_cells   <- meta$cell_id[meta$sample_code == "1"]
ps1d_cells <- meta$cell_id[meta$sample_code == "2"]

DefaultAssay(seurat_list$PT) <- "RNA"
DefaultAssay(seurat_list$PS1D) <- "RNA"

library(Seurat)
pt_cluster2   <- subset(seurat_list$PT, cells = pt_cells)
ps1d_cluster2 <- subset(seurat_list$PS1D, cells = ps1d_cells)

combined <- merge(pt_cluster2, y = ps1d_cluster2, add.cell.ids = c("PT", "PS1D"))

combined <- JoinLayers(combined)

DefaultAssay(combined) <- "RNA"

combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined)

combined$group <- combined$sample
Idents(combined) <- "group"

de_result <- FindMarkers(combined, ident.1 = "PS1D", ident.2 = "PT", logfc.threshold = 0, min.pct = 0.1)

write.csv(de_result, "./DTP/GSE189638_RAW/Cluster2_PS1D_vs_PT_DEGs_fromRaw.csv")


library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

up_genes <- rownames(de_result)[de_result$p_val_adj < 0.05 & de_result$avg_log2FC > 0.25]

gene_entrez <- bitr(up_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

gene_entrez <- unique(gene_entrez$ENTREZID)
go_result <- enrichGO(gene         = gene_entrez,
                      OrgDb        = org.Hs.eg.db,
                      keyType      = "ENTREZID",
                      ont          = "BP",
                      pAdjustMethod = "BH",
                      pvalueCutoff  = 0.05,
                      qvalueCutoff  = 0.2)

head(go_result)

barplot(go_result, showCategory = 15, title = "GO BP Enrichment - Cluster 2 PS1D vs PT")
kegg_result <- enrichKEGG(gene         = gene_entrez,
                          organism     = 'hsa',
                          pvalueCutoff = 0.05)

head(kegg_result)

barplot(kegg_result, showCategory = 15, title = "KEGG Enrichment - Cluster 2 PS1D vs PT")

####GSE189638 one pathway#####
library(readxl)
library(biomaRt)
mart <- useMart("ensembl","hsapiens_gene_ensembl")
dataset = listDatasets(mart)
mydataset = useDataset("hsapiens_gene_ensembl",mart = mart)
hg_symbols <- getBM(attributes=c('ensembl_gene_id','external_gene_name'), 
                    filters = 'ensembl_gene_id', values = counts, mart = mydataset)
hg_symbols <- hg_symbols[which(hg_symbols$external_gene_name != ""),]
hg_symbols <- hg_symbols[!duplicated(hg_symbols$ensembl_gene_id),] 
rownames(hg_symbols) <- hg_symbols$ensembl_gene_id




hg_symbols <- hg_symbols[comgene,]
data <- read_excel("/Users/ziyan/Desktop/jzy毕业/modification/newdata/mmc6.xlsx", 
                   skip = 2,  
                   col_names = FALSE)  

first_col <- data[[1]]
# head(first_col)
# # setdiff(first_col, rownames(counts))
# # first_col <- intersect(rownames(counts), first_col)
# 
# 
# gene_map <- data.frame(
#   external_gene_name = c("ATP5J2", "GATSL3", "PHB", "SSSCA1", "SEPW1", "ATP5G1"),
#   ensembl_gene_id = c("ENSG00000241468", "ENSG00000239282", "ENSG00000167085",
#                       "ENSG00000173465", "ENSG00000178980", "ENSG00000159199")
# )
# 
# gene_map$updated_name <- hg_symbols[gene_map$ensembl_gene_id, "external_gene_name"]
# 
# print(gene_map)
# 
# replacement_vec <- setNames(gene_map$updated_name, gene_map$external_gene_name)
# 
# first_col_updated <- ifelse(first_col %in% names(replacement_vec), replacement_vec[first_col], first_col)
# data[[1]] <- first_col_updated

selected_genes <- data[[1]]

de_result <- read.csv("./DTP/GSE189638_RAW/Cluster2_PS1D_vs_PT_DEGs_fromRaw.csv", header = TRUE, stringsAsFactors = FALSE)
counts <- de_result$X

intersect(first_col,counts)
geneset <- list(
  Embryonic_Pausing = intersect(first_col,counts)
)
Embryonic_Pausing = intersect(first_col,counts)
de_result[]
ranks <- de_result$avg_log2FC
names(ranks) <- de_result$X


datasetname <- "igsea"
sigma.correction="GeneCluster"
method = "twoweight"  #"oneweight" "noweight"
datatype="no"
i=1
igsea_result<- iGSEA.input.plot(ranks = ranks, geneset = geneset,
                                method = method , sigma.correction = sigma.correction , reverse.sign = reverse.sign)

gseaplot(igsea_result,1)


datasetdata <- merge(igsea_result$report.all.neg, igsea_result$report.all.pos, by = c( "GS"))

index <-  ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm) & is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), NA, ifelse(is.na(datasetdata$neg.statistic/datasetdata$neg.ES.norm), 1, ifelse(is.na(datasetdata$pos.statistic/datasetdata$pos.ES.norm), -1, ifelse(datasetdata$neg.statistic/datasetdata$neg.ES.norm > datasetdata$pos.statistic/datasetdata$pos.ES.norm, -1, 1))))
neg_result<-datasetdata[which(index == -1),1:15]
pos_result<-datasetdata[which(index == 1),c(1,16:29)]
neg_result$NES <- neg_result$neg.statistic/neg_result$neg.ES.norm
pos_result$NES <- pos_result$pos.statistic/pos_result$pos.ES.norm
neg_result<-neg_result[order(neg_result$NES),]
pos_result<-pos_result[order(pos_result$NES),]
neg_result<-data.frame(datasetname=rep(datasetname[i],nrow(neg_result)),
                       side=rep("neg",nrow(neg_result)),neg_result)
pos_result<-data.frame(datasetname=rep(datasetname[i],nrow(pos_result)),
                       side=rep("pos",nrow(pos_result)),pos_result)
colnames(pos_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" , "ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
colnames(neg_result) <- c("datasetname","side","GS","SIZE", "side.size",
                          "ES","statistic" , "p.vals" , "FDR" , "ES.norm" ,"ES.noteffective" ,
                          "statistic.noteffective" ,"p.vals.noteffective" , "ES.norm.noteffective" ,
                          "ES.all","ES.all.norm","ES.all.norm.noteffective","NES")
a <- rbind(pos_result,neg_result)
library(dplyr)
a <- a %>%
  arrange(desc(NES))
print(a)
a$Color <- ifelse(a$p.vals<=0.05,ifelse(a$side == "pos", "red",  "blue"),"gray")
a$NES <- ifelse(a$side == "pos", a$NES,  -a$NES)
# a_plot <- a[1:15,]
# a_plot <- a[1:15,]

ggplot(a, aes(x = reorder(GS, NES), y = NES, fill = Color)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray")) +
  labs(x = "Gene Sets", y = "NES", title = "iGSEA") +
  coord_flip() +  
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 0, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )

iGSEA.input.plot <- function(ranks , geneset,
                             exact = NULL, Param = 1, method = "twoweight",
                             gs.size.threshold.min = 5, 
                             gs.size.threshold.max = 1000,
                             cor.size.threshold = 2, sigma.correction = "GeneCluster",reverse.sign = F, databasefdr = F, droptie = F, datacounts = datacounts, group = group) {
  
  
  cor <- ranks
  gene.labels <- names(cor)
  N <- length(cor)
  
  max.Ng <- length(geneset) 
  gs<-geneset
  
  drop.gs.index<-vector( mode = "numeric")
  gs.size.org <- vector(length = max.Ng, mode = "numeric")
  gs.size <- vector(length = max.Ng, mode = "numeric")
  for (i in 1:max.Ng) {
    gs.tags<-unlist(strsplit(gs[[i]], "\\t"))
    gs.tags<-unique(gs.tags)
    gs.size.org[i] <- length(gs.tags)
    existing.set <- is.element(gs.tags, gene.labels)
    gs.size[i] <- length(existing.set[existing.set == T])
    gs[[i]] <-c(gs.tags[existing.set]) 
    if ((gs.size[i] < gs.size.threshold.min) || (gs.size[i] > gs.size.threshold.max)){
      drop.gs.index <- c(drop.gs.index,i)
    }
    # if(gs.size.org[i]!=gs.size[i])
    #   print(paste(gs.size.org[i],gs.size[i]))
  }
  
  if (length(drop.gs.index) == 0) {
    gs.size.final<-gs.size
  } else {
    gs <- gs[-drop.gs.index]
    gs.size.final <- gs.size[-drop.gs.index]
  }
  
  
  ##check gs num
  if(length(gs)!= (max.Ng-length(drop.gs.index)))
    warning("dropping geneset has problem")
  
  gs.names <- names(gs)
  Ng <- length(gs)
  max.size <- max(gs.size.final)
  min.size <- min(gs.size.final)
  
  
  pos.cor <- cor[cor > 0]
  neg.cor <- cor[cor < 0]
  
  label.pos.index <- which(cor > 0)
  label.pos <- gene.labels[label.pos.index]
  
  label.neg.index <- which(cor < 0)
  label.neg <- gene.labels[label.neg.index]
  
  RES <- matrix(nrow = Ng, ncol = length(cor))
  ES <- vector(length = Ng, mode = "numeric")
  
  pos.ES <- vector(length = Ng, mode = "numeric")
  pos.p <- vector(length = Ng, mode = "numeric")
  pos.statistic <- vector(length = Ng, mode = "numeric")
  pos.RES <- matrix(nrow = Ng, ncol = length(pos.cor))
  neg.ES <- vector(length = Ng, mode = "numeric")
  neg.p <- vector(length = Ng, mode = "numeric")
  neg.statistic <- vector(length = Ng, mode = "numeric")
  neg.RES <- matrix(nrow = Ng, ncol = length(neg.cor))
  
  pos.ES.noteffective <- vector(length = Ng, mode = "numeric")
  pos.p.noteffective <- vector(length = Ng, mode = "numeric")
  pos.statistic.noteffective <- vector(length = Ng, mode = "numeric")
  pos.RES.noteffective <- matrix(nrow = Ng, ncol = length(pos.cor))
  neg.ES.noteffective <- vector(length = Ng, mode = "numeric")
  neg.p.noteffective <- vector(length = Ng, mode = "numeric")
  neg.statistic.noteffective <- vector(length = Ng, mode = "numeric")
  neg.RES.noteffective <- matrix(nrow = Ng, ncol = length(neg.cor))
  #plot add
  Obs.indicator <- list()
  Obs.indicator.pos <- list()
  Obs.indicator.neg <- list()
  #NES add
  ES.norm.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm.n.noteffective <- vector(length = Ng, mode = "numeric")
  ES.norm.p.noteffective <- vector(length = Ng, mode = "numeric")  
  ES.norm <- vector(length = Ng, mode = "numeric")
  ES.norm.n <- vector(length = Ng, mode = "numeric")
  ES.norm.p <- vector(length = Ng, mode = "numeric")
  
  pos.size <- vector(length = Ng, mode = "numeric")
  neg.size <- vector(length = Ng, mode = "numeric")
  
  for (i in 1:Ng) {
    print(paste("Computing ks test:", i, sep = ""))
    gene.set <- gs[[i]]
    gene.set.index <- match(gene.set, gene.labels)
    gene.set.index <- unique(na.omit(gene.set.index))
    #plot add
    Obs.indicator[[i]] <- gene.set.index
    ##double check num
    # if(length(gene.set.index)!=(gs.size.final[i]-cordrop))
    #   warning(paste("gene number in geneset",i, "cor has problem"))
    gene.set.cor <- cor[gene.set.index]  
    
    # tag.indicator <- sign(match(gene.list, gene.set.index, nomatch = 0))  # notice that the sign is 0 (no tag) or 1 (tag)
    # no.tag.indicator <- 1 - tag.indicator
    # N <- length(gene.list)
    # Nh <- length(gene.set.index)
    # Nm <- N - Nh
    # if (method == "noweight") {
    #   correl.vector1 <- rep(1, N)
    #   correl.vector2 <- rep(1, N)
    # }else if(method == "oneweight"){
    #   correl.vector1 <- cor.dec
    #   correl.vector2 <- rep(1, N)
    # }else if(method == "twoweight"){
    #   correl.vector1 <- cor.dec
    #   correl.vector2 <- cor.dec
    # }
    
    
    # alpha <- Param
    # correl.vector1 <- abs(correl.vector1^alpha)
    # sum.correl.tag1 <- sum(correl.vector1[tag.indicator == 1])
    # norm.tag <- 1/sum.correl.tag1
    # correl.vector2 <- abs(correl.vector2^alpha)
    # sum.correl.tag2 <- sum(correl.vector2[tag.indicator == 0])
    # norm.no.tag <- 1/sum.correl.tag2 
    # RES <- cumsum(tag.indicator * correl.vector1 * norm.tag - no.tag.indicator * correl.vector2 * norm.no.tag)
    # max.ES <- max(RES)
    # min.ES <- min(RES)
    # if (max.ES > -min.ES) {
    #   # ES <- max.ES
    #   ES <- signif(max.ES, digits = 5)
    #   arg.ES <- which.max(RES)
    # } else {
    #   # ES <- min.ES
    #   ES <- signif(min.ES, digits = 5)
    #   arg.ES <- which.min(RES)
    # }
    
    if(sum(gene.set.cor != 0) < gs.size.threshold.min){
      ES[i] <- NA
      RES[i,] <- NA
    }else{
      result <- ks.test.weight.effective(gene.set.cor,cor[-gene.set.index], method = method, Param = Param, alternative = "greater", returncontrol = T, droptie = droptie)
      
      #NES add
      ES.norm.noteffective[i] <- KS.mean.twosides(length(gene.set.cor)*length(cor[-gene.set.index])/(length(gene.set.cor)+length(cor[-gene.set.index])))
      ES.norm[i] <- result$ES.norm
      
      ES[i] <- result$ES
      RES[i,] <- result$RES
    }
    #for print report
    pos.corsub <- gene.set.cor[gene.set.cor > 0]
    pos.size[i] <- length(pos.corsub)
    if(length(pos.corsub) < cor.size.threshold){
      pos.statistic[i] <- NA
      pos.p[i] <- NA 
      pos.RES[i,] <- NA 
      pos.ES[i] <- NA 
    }else{
      label.subindex <- which(cor[gene.set.index]>0)
      sublabel <- (gene.labels[gene.set.index])[label.subindex]
      index <- match(sublabel, label.pos)
      #plot add
      Obs.indicator.pos[[i]] <- match(sublabel,gene.labels)
      
      pos.result.noteffective<-ks.test.weight(pos.corsub,pos.cor[-index], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.statistic.noteffective[i] <- pos.result.noteffective$statistic
      pos.p.noteffective[i] <- pos.result.noteffective$p.value
      pos.RES.noteffective[i,] <- pos.result.noteffective$RES
      pos.ES.noteffective[i] <- pos.result.noteffective$ES
      pos.result.noteffective<-ks.test.weight(pos.corsub,pos.cor[-index], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.statistic.noteffective[i] <- pos.result.noteffective$statistic
      pos.p.noteffective[i] <- pos.result.noteffective$p.value
      pos.RES.noteffective[i,] <- pos.result.noteffective$RES
      pos.ES.noteffective[i] <- pos.result.noteffective$ES
      #NES add
      ES.norm.p.noteffective[i] <- pos.result.noteffective$ES.norm
      
      
      pos.result<-ks.test.weight.effective(pos.corsub,pos.cor[-index], method = method, Param = Param, alternative = "greater", droptie = droptie)
      pos.statistic[i] <- pos.result$statistic
      pos.p[i] <- pos.result$p.value
      pos.RES[i,] <- pos.result$RES
      pos.ES[i] <- pos.result$ES
      #NES add
      ES.norm.p[i] <- pos.result$ES.norm
      
    }
    neg.corsub <- gene.set.cor[gene.set.cor < 0]
    neg.size[i] <- length(neg.corsub)
    if(length(neg.corsub) < cor.size.threshold){
      neg.statistic[i] <- NA
      neg.p[i] <- NA 
      neg.RES[i,] <- NA 
      neg.ES[i] <- NA 
    }else{
      label.subindex <- which(cor[gene.set.index]<0)
      sublabel <- (gene.labels[gene.set.index])[label.subindex]
      index <- match(sublabel, label.neg)
      
      neg.result.noteffective<-ks.test.weight(neg.corsub,neg.cor[setdiff(1:length(neg.cor),index)], method = method, Param = Param, alternative = "less", droptie = droptie)
      neg.statistic.noteffective[i] <- neg.result.noteffective$statistic
      neg.p.noteffective[i] <- neg.result.noteffective$p.value
      neg.RES.noteffective[i,] <- neg.result.noteffective$RES
      neg.ES.noteffective[i] <- neg.result.noteffective$ES
      #NES add
      ES.norm.n.noteffective[i] <- neg.result.noteffective$ES.norm
      
      neg.result<-ks.test.weight.effective(neg.corsub,neg.cor[setdiff(1:length(neg.cor),index)], method = method, Param = Param, alternative = "less", droptie = droptie)
      neg.statistic[i] <- neg.result$statistic
      neg.p[i] <- neg.result$p.value
      neg.RES[i,] <- neg.result$RES
      neg.ES[i] <- neg.result$ES
      #NES add
      ES.norm.n[i] <- neg.result$ES.norm
      
    }
  }
  
  
  pos.FDR<-p.adjust(pos.p, method = "fdr")
  report.pos <- data.frame(gs.names, gs.size.final, pos.size ,pos.ES, pos.statistic, pos.p, pos.FDR, ES.norm.p, pos.ES.noteffective, pos.statistic.noteffective, pos.p.noteffective, ES.norm.p.noteffective, ES, ES.norm , ES.norm.noteffective)
  names(report.pos) <- c("GS", "SIZE", "pos.size" , "pos.ES", "pos.statistic" , "p.vals", "FDR", "pos.ES.norm", "pos.ES.noteffective", "pos.statistic.noteffective" , "p.vals.noteffective","pos.ES.norm.noteffective","ES", "ES.norm" , "ES.norm.noteffective")
  
  neg.FDR<-p.adjust(neg.p, method = "fdr")
  report.neg <- data.frame(gs.names, gs.size.final, neg.size ,neg.ES, neg.statistic, neg.p, neg.FDR, ES.norm.n, neg.ES.noteffective, neg.statistic.noteffective, neg.p.noteffective, ES.norm.n.noteffective, ES, ES.norm , ES.norm.noteffective)
  names(report.neg) <- c("GS", "SIZE", "neg.size" ,"neg.ES", "neg.statistic" , "p.vals","FDR", "neg.ES.norm", "neg.ES.noteffective", "neg.statistic.noteffective" , "p.vals.noteffective", "neg.ES.norm.noteffective","ES", "ES.norm" , "ES.norm.noteffective")
  
  
  
  sign.p <- ifelse(is.na(pos.p) & is.na(neg.p), NA, ifelse(is.na(pos.p), -1, ifelse(is.na(neg.p), 1, ifelse(pos.p<neg.p, 1, -1))))
  
  report1 <- report.pos[which(sign.p==1),]
  report2 <- report.neg[which(sign.p==-1),]
  
  
  
  report1.rank <- report1[c(order(as.numeric(report1$p.vals), decreasing = F)),]
  report2.rank <- report2[c(order(as.numeric(report2$p.vals), decreasing = F)),]
  
  report.pos <- report.pos[c(order(as.numeric(report.pos$p.vals), decreasing = F)),]
  report.neg <- report.neg[c(order(as.numeric(report.neg$p.vals), decreasing = F)),]
  
  # return(list(report1 = report1.rank, report2 = report2.rank, ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg, report.pos.rankaggreg= report.pos.rankaggreg,report.neg.rankaggreg = report.neg.rankaggreg ))
  # return(list(report1 = report1.rank, report2 = report2.rank, ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg,cor = cor))
  #plot add
  return(list(report1 = report1.rank, report2 = report2.rank, ES = ES, RES = RES, report.all.pos = report.pos, report.all.neg = report.neg, cor = cor, N = N, Obs.indicator = Obs.indicator,Obs.indicator.neg = Obs.indicator.neg,Obs.indicator.pos = Obs.indicator.pos , pos.RES = pos.RES, neg.RES = neg.RES, gs.names = gs.names, gs.size.final = gs.size.final))
  
}


gene_stats <- de_result[de_result$X %in% Embryonic_Pausing, c("X", "avg_log2FC")]

# Determine direction based on avg_log2FC values
merged_data <- merge(data, gene_stats, by.x = "...1", by.y = "X", all.x = TRUE)
colnames(merged_data) <- c("Gene", "Direction", "avg_log2FC")
# Create a dataframe in long format
df_long <- merged_data[, c("Gene", "avg_log2FC", "Direction")]
df_long <- na.omit(df_long)
df_long$Direction <- factor(df_long$Direction, levels = c(-1, 1), labels = c("Downregulated", "Upregulated"))

library(ggplot2)

ggplot(df_long, aes(x = Direction, y = avg_log2FC, fill = Direction)) + 
  geom_violin(trim = FALSE, alpha = 0.4) + 
  geom_boxplot(width = 0.2, outlier.shape = NA) + 
  # facet_wrap(~metric, scales = "free_y") +
  theme_minimal() + 
  labs(title = "Gene Statistics by Direction", x = "Direction", y = "Value") +
  scale_fill_manual(values = c("Downregulated" = "#4DBBD5", "Upregulated" = "#E64B35")) + 
  theme_minimal() +  
  theme(
    panel.grid = element_blank(),  
    panel.background = element_blank(),  
    axis.line = element_line(color = "black"),  
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),  
    axis.text.y = element_text(size = 12, face = "bold"),  
    axis.title = element_text(size = 14, face = "bold"),  
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  
    legend.position = "bottom"  
  )