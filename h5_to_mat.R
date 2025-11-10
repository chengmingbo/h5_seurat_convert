library(Seurat)
library(Matrix)
library(R.utils)
library(glue)

data <- Read10X_h5(filename = glue("{your_dir}/outs/filtered_feature_bc_matrix.h5"))



data[["Peaks"]] <- data[["Peaks"]][, barcodes]
data[["Gene Expression"]] <- data[["Gene Expression"]][, barcodes]



### Gene expresssion 10X matrix
dir.create("GEX")
writeMM(data[["Gene Expression"]], file = "./GEX/matrix.mtx")
barcodes <- as.data.frame(colnames(data[["Gene Expression"]]))
genes <- as.data.frame(rownames(data[["Gene Expression"]], rownames(data[["Gene Expression"]]))

write.table(barcodes, file = "./GEX/barcodes.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(genes, file = "./GEX/features.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)


gzip(file.path("GEX", "matrix.mtx"), destname=file.path("GEX", "matrix.mtx.gz"))
gzip(file.path("GEX", "barcodes.tsv"), destname=file.path("GEX", "barcodes.tsv.gz"))
gzip(file.path("GEX", "features.tsv"), destname=file.path("GEX", "features.tsv.gz"))




### Peak 10X matrix
dir.create("ATAC")
writeMM(data[["Peaks"]], file = "./ATAC/matrix.mtx")
barcodes <- as.data.frame(colnames(data[["Peaks"]]))
peaks <- as.data.frame(stringr::str_split_fixed(rownames(data[["Peaks"]]), ":|-|_", 3))

write.table(barcodes, file = "./ATAC/barcodes.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(peaks, file = "./ATAC/peaks.bed",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)


gzip(file.path("ATAC", "matrix.mtx"), destname=file.path("ATAC", "matrix.mtx.gz"))
gzip(file.path("ATAC", "barcodes.tsv"), destname=file.path("ATAC", "barcodes.tsv.gz"))
gzip(file.path("ATAC", "peaks.bed"), destname=file.path("ATAC", "peaks.bed.gz"))


