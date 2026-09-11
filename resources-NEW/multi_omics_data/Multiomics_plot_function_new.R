# load the required packages
library(Seurat)
library(ggplot2)
library(patchwork)
library(Signac)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
library(dplyr)
library(jsonlite)
library(httpuv)

# Create persistent cache directory (avoids /tmp cleanup issues)
CACHE_DIR <- "/tmp/r_cache_multiomics"
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

#### example genes to list in the search panel
#### TBX5, NPPA, MYL2, SYN3

# load the data
fetal_heart <- readRDS("fetal_heart_multiomics_annotated.rds")
levels(fetal_heart) <- c('ACM','Endothelial','Epicardial','Epithelial','Fibroblast','Lymphoid','Myeloid','Neuronal_1','Neuronal_2','RBC','SAN','SMC','VCM')

# Set fragment paths for ATAC once at load (avoids "Cells already present in a fragment object"
# when re-assigning or sharing fragments across assays on every request).
DefaultAssay(fetal_heart) <- 'ATAC'
frags <- Fragments(fetal_heart[['ATAC']])
Fragments(fetal_heart[['ATAC']]) <- NULL
newpath1 <- "3655/atac_fragments.tsv.gz"
newpath2 <- "3675/atac_fragments.tsv.gz"
newpath3 <- "7668/atac_fragments.tsv.gz"
newpath4 <- "3688/atac_fragments.tsv.gz"
frags[[1]] <- UpdatePath(frags[[1]], new.path = newpath1)
frags[[2]] <- UpdatePath(frags[[2]], new.path = newpath2)
frags[[3]] <- UpdatePath(frags[[3]], new.path = newpath3)
frags[[4]] <- UpdatePath(frags[[4]], new.path = newpath4)
Fragments(fetal_heart[['ATAC']]) <- frags

# Function to generate MultiOmics plots for a gene
multiOmics <- function(gene, png_path) {
  tryCatch({
    # UMAP plot showing the expression of indicated gene
    # first plot to show when search for specific gene
    DefaultAssay(fetal_heart) <-'RNA'
    p3 <- FeaturePlot(fetal_heart,features = c(gene)) + labs(x = 'UMAP_1',y = 'UMAP_2') +
      theme(plot.title = element_text(size = 20,hjust = 0.5),
            legend.text = element_text(size = 16),
            axis.text.x = element_text(size = 20),
            axis.text.y = element_text(size = 20),
            axis.title.x = element_text(size = 20),
            axis.title.y = element_text(size = 20))

    # Violin plot showing the expression of indicated gene
    # second plot to show when search for specific gene
    DefaultAssay(fetal_heart) <-'RNA'
    p4 <- VlnPlot(fetal_heart,features = c(gene),pt.size = 0) + labs(x = '') +
      theme(plot.title = element_text(size = 20,hjust = 0.5),
            legend.text = element_text(size = 16),
            axis.text.x = element_text(size = 20),
            axis.text.y = element_text(size = 20),
            axis.title.x = element_text(size = 20),
            axis.title.y = element_text(size = 20))

    # IGV coverage plot: use ATAC assay (fragment paths set at load; do not assign
    # fragments to peaks to avoid "Cells already present in a fragment object").
    DefaultAssay(fetal_heart) <- 'ATAC'
    p5 <- CoveragePlot(fetal_heart, region = gene, features = gene, annotation = TRUE, peaks = FALSE)

    combined_plot <- p3 + p4 + p5 + plot_layout(ncol=2)
    ggsave(png_path, plot = combined_plot, width = 15, height = 10, device = "png")
    cat("Saved MultiOmics image to", png_path, "\n")
  }, error = function(e) {
    cat("Error generating MultiOmics plot:", e$message, "\n")
  })
}

# Define HTTP app
app <- list(
  call = function(req) {
    url <- req$PATH_INFO

    if (url == "/genes") {
      gene_list <- rownames(fetal_heart[["RNA"]])
      response_body <- toJSON(gene_list, auto_unbox = TRUE)
      return(list(
        status = 200L,
        headers = list(
          'Access-Control-Allow-Origin' = '*',
          'Content-Type' = 'application/json',
          'Content-Length' = as.character(nchar(response_body))
        ),
        body = response_body
      ))
    }

    if (grepl("^/genes/", url)) {
      gene_name <- sub("^/genes/", "", url)

      if (!(gene_name %in% rownames(fetal_heart[["RNA"]]))) {
        return(list(
          status = 404L,
          headers = list(
            'Access-Control-Allow-Origin' = '*',
            'Content-Type' = 'text/plain'
          ),
          body = paste("Gene not found:", gene_name)
        ))
      }

      # Use cache directory (persistent, avoids temp cleanup issues)
      dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)
      png_file <- file.path(CACHE_DIR, paste0(gene_name, ".png"))
      
      # Generate if not cached
      if (!file.exists(png_file)) {
        multiOmics(gene_name, png_file)
      }
      png_data <- readBin(png_file, what = "raw", n = file.info(png_file)$size)

      return(list(
        status = 200L,
        headers = list(
          'Access-Control-Allow-Origin' = '*',
          'Content-Type' = 'image/png',
          'Content-Length' = as.character(length(png_data))
        ),
        body = png_data
      ))
    }

    return(list(
      status = 400L,
      headers = list(
        'Access-Control-Allow-Origin' = '*',
        'Content-Type' = 'text/plain'
      ),
      body = "Invalid request"
    ))
  }
)

# Start server on port 9026
server <- startServer("0.0.0.0", 9026, app)
cat("MultiOmics Server started on http://localhost:9026\n")

while (TRUE) {
  service()
  Sys.sleep(0.001)
}
