FROM rocker/rstudio:4.4

### Dependancies

RUN apt-get update && apt-get install -f && apt-get install -y python3 python3-setuptools python3-dev python3-pip
RUN apt-get install -y libcurl4-openssl-dev 
RUN apt-get install -y libcairo2-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev libxt-dev libharfbuzz-dev libfribidi-dev
RUN apt-get install -y libssl-dev libgit2-dev libxml2-dev
RUN apt-get install -y cmake

### R packages

RUN R -e 'install.packages("rmarkdown")'
RUN R -e 'install.packages("rmdformats")'
RUN R -e 'install.packages("UpSetR")'
RUN R -e 'install.packages("factoextra")'
RUN R -e 'install.packages("factoMineR")'
RUN R -e 'install.packages("UpSetR")'
RUN R -e 'install.packages("plotly")'
RUN R -e 'install.packages("VennDiagram")'
RUN R -e 'install.packages("ggrepel")'
RUN R -e 'install.packages("gprofiler2")'
RUN R -e 'install.packages("devtools")'
RUN R -e 'devtools::install_github("MoTrPAC/MotrpacRatTraining6moData")'
RUN R -e 'install.packages("ggcorrplot")'
RUN R -e 'install.packages("car")'
RUN R -e 'install.packages("ggplotify")'
RUN R -e 'install.packages("caret")'
RUN R -e 'install.packages("kableExtra")'
RUN R -e 'install.packages("testit")'
RUN R -e 'install.packages("RMariaDB")'
RUN R -e 'install.packages("metap")'
RUN R -e 'install.packages("tidyverse")'

### Bioconductor

RUN R -e 'install.packages("BiocManager", repos = "http://cran.rstudio.com/")'
RUN R -e 'BiocManager::install("DESeq2")'
RUN R -e 'BiocManager::install("MOFA2")'
RUN R -e 'BiocManager::install("biomaRt")'
RUN R -e 'BiocManager::install("rrvgo")'
RUN R -e 'BiocManager::install("org.Hs.eg.db")'
RUN R -e 'BiocManager::install("MOFAdata")'
RUN R -e 'BiocManager::install("clusterProfiler")'
RUN R -e 'BiocManager::install("pathview")'
RUN R -e 'BiocManager::install("limma")'
RUN R -e 'BiocManager::install("edgeR")'
RUN R -e 'BiocManager::install("qvalue")'
RUN R -e 'BiocManager::install("reactome.db")'
RUN R -e 'BiocManager::install("fgsea")'
RUN R -e 'BiocManager::install("org.Rn.eg.db")'
RUN R -e 'BiocManager::install("AnnotationDbi")'
RUN R -e 'BiocManager::install("NOISeq")'
RUN R -e 'BiocManager::install("impute")'
RUN R -e 'BiocManager::install("ChIPseeker")'
RUN R -e 'BiocManager::install("GenomicFeatures")'
RUN R -e 'BiocManager::install("apeglm")'
RUN R -e 'BiocManager::install("preprocessCore")'


RUN apt-get install -y cmake