library(Seurat)
library(archive)
library(DropletUtils)

load_object <- function(file_name){
  con <- archive::file_read(file = file_name)
  res <- readRDS(file = con)
  close(con)
  return(res)
}

scrna <- load_object('scrna_phase_comparing.Rds')

harmony_<- Embeddings(scrna[["harmony"]])
write.csv(harmony_, "h5/harmony.csv", quote=F)

harmony_umap <- Embeddings(scrna[["harmony_UMAP"]])
write.csv(harmony_umap, "h5/harmony_umap.csv", quote=F)

meta = scrna@meta.data
write.csv(meta, "h5/meta.csv", quote=F)



DropletUtils::write10xCounts(path="h5/rna_counts.h5", x=GetAssayData(scrna, slot='counts', assay='RNA'), type="HDF5")
