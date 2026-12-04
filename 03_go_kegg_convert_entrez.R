library(org.Hs.eg.db)
library(AnnotationDbi)

ids <- c(
142678,842,998,4688,572,3845,1649,5908,7184,2353,
801,5170,4775,5606,6774,2081,148022,7409,5296,
5452,808,805,3553,10010,841,598,4773,5594,
468,3592,817,929,3326,8797,4067,3717
)

gene.table <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys=as.character(ids),
    keytype="ENTREZID",
    columns=c("SYMBOL","GENENAME")
)

write.csv(
    gene.table,
    file="Lipid_Atherosclerosis_Genes.csv",
    row.names=FALSE
)

print(gene.table)

