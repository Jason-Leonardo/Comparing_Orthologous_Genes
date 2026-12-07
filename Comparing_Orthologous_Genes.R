#This code will show how to compare gene sequences of 4 mammals to human for 2 unique genes. It will also show how to plot a simple cladogram based on these results
#Gene sequences were downloaded from Ensembl
library(Biostrings)
library(pwalign)
library(ggplot2)
library(ggtree)
#Importing fasta files with gene sequences for tp53 gene
htp53<-readDNAStringSet("hsapiens_tp53_ENSG00000141510.21.fasta") #Human tp53
btp53<-readDNAStringSet("ppaniscus_tp53_ENSPPAG00000028702.1.fasta") #Bonobo tp53
stp53<-readDNAStringSet("oaries_tp53_ENSOARG00285018305.1.fasta") #Sheep tp53
dtp53<-readDNAStringSet("cfamiliaris_tp53_ENSCAFG00845024647.1.fasta") #Dog tp53
mtrp53<-readDNAStringSet("mmusculus_trp53_ENSMUSG00000059552.15.fasta") #Mouse trp53 (ortholog of tp53 in mice)
#Using global-local alignment on tp53 genes (or orthologs)
#Global-local alignment aligns subsequences in the "pattern" (the nonhuman gene) against similar sequences in the "subject" (the human gene that is used as the reference)
bs1<-pairwiseAlignment(btp53,htp53,type="global-local",scoreOnly=TRUE) #Aligns bonobo tp53 to human tp53
ss1<-pairwiseAlignment(stp53,htp53,type="global-local",scoreOnly=TRUE) #Aligns sheep tp53 to human tp53
ds1<-pairwiseAlignment(dtp53,htp53,type="global-local",scoreOnly=TRUE) #Aligns dog tp53 to human tp53
ms1<-pairwiseAlignment(mtrp53,htp53,type="global-local",scoreOnly=TRUE) #Aligns mouse trp53 to human tp53
#Creating a table with alignment scores for tp53
result.tp53<-data.frame("Animal"=c("Bonobo","Sheep","Dog","Mouse"),"tp53 Alignment Score"=c(bs1,ss1,ds1,ms1),check.names = FALSE)
result.tp53
#Creating a cladogram based off these values
tree1<-read.tree(text = "(Sheep,(Dog,(Mouse,(Bonobo,Human))));") #makes cladogram with nested branches based on scores from results.tp53. The order of names will change for zp3
g1<-ggtree(tree1, branch.length = "none", layout="slanted") +
geom_tiplab() +
xlim(0,6) +
labs(title = "tp53 Gene Similarity") +
theme(plot.title = element_text(hjust = 0.5))
g1
#plots cladogram
#
#Doing the same process as above for the zp3 gene
#
#Importing sequences
hzp3<-readDNAStringSet("hsapiens_zp3_ENSG00000188372.16.fasta")
bzp3<-readDNAStringSet("ppaniscus_zp3_ENSPPAG00000041144.1.fasta")
szp3<-readDNAStringSet("oaries_zp3_ENSOARG00285038992.1.fasta")
dzp3<-readDNAStringSet("cfamiliaris_zp3_ENSCAFG00845004559.1.fasta")
mzp3<-readDNAStringSet("mmusculus_zp3_ENSMUSG00000004948.14.fasta")
#Aligning zp3 genes
bs2<-pairwiseAlignment(bzp3,hzp3,type="global-local",scoreOnly=TRUE)
ss2<-pairwiseAlignment(szp3,hzp3,type="global-local",scoreOnly=TRUE)
ds2<-pairwiseAlignment(dzp3,hzp3,type="global-local",scoreOnly=TRUE)
ms2<-pairwiseAlignment(mzp3,hzp3,type="global-local",scoreOnly=TRUE)
#Creating a table of zp3 scores
result.zp3<-data.frame("Animal"=c("Bonobo","Sheep","Dog","Mouse"),"zp3 Alignment Score"=c(bs2,ss2,ds2,ms2),check.names = FALSE)
result.zp3
#Creating the cladogram
tree2<-read.tree(text = "(Mouse,(Dog,(Sheep,(Bonobo,Human))));")
g2<-ggtree(tree2, branch.length = "none", layout="slanted") +
geom_tiplab() +
xlim(0,6) +
labs(title = "zp3 Gene Similarity") +
theme(plot.title = element_text(hjust = 0.5))
g2
#
#Putting both cladograms next to each other
gridExtra::grid.arrange(g1,g2,ncol = 2)