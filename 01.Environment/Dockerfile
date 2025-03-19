# Start from Rocker RStudio image with R 4.4.1
FROM rocker/rstudio:4.4.1

# Install system dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 \
    python3-setuptools \
    python3-dev \
    python3-pip \
    libcurl4-openssl-dev \
    libcairo2-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    libxt-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libglpk40 \
    libglpk-dev \
    git \
    && rm -rf /var/lib/apt/lists/*

# Ensure pip is upgraded
RUN pip install --upgrade pip setuptools wheel

# 🔹 Fix Snakemake dependency issue by explicitly installing PuLP version 2.7.0
RUN pip install --force-reinstall pulp==2.7.0

# Install Python packages
RUN pip install --no-cache-dir \
    pandas \
    snakemake \
    cmapPy

# Install R packages from CRAN
RUN R -e 'install.packages(c( \
    "data.table", "tools", "dplyr", "ggplot2", "UpSetR", \
    "tidyr", "WGCNA", "devtools", "rmarkdown", "ggrepel", \
    "gprofiler2", "qs", "BiocManager" ))'

# Install MoTrPAC data package from GitHub
RUN R -e 'devtools::install_github("MoTrPAC/MotrpacRatTraining6moData")'

RUN apt-get update && apt-get install -y libfftw3-dev

RUN R -e 'install.packages("qqconf")'
RUN R -e 'devtools::install_github("MoTrPAC/MotrpacRatTraining6mo")'

RUN R -e "BiocManager::install(c('RRHO', 'fgsea', 'org.Hs.eg.db'))"
RUN R -e "install.packages('msigdbr')"

RUN pip install --no-cache-dir \
    scipy

RUN R -e 'install.packages("future.apply")'
RUN R -e 'install.packages("pbmcapply")'

RUN R -e "BiocManager::install(c('GO.db', 'impute', 'preprocessCore'))"
RUN R -e 'install.packages("WGCNA")'
RUN R -e 'install.packages("readr")'
RUN R -e 'install.packages("vegan")'
