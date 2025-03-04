# Start from Rocker RStudio image with R 4.4.1
FROM rocker/rstudio:4.4.1

# Install system dependencies
RUN apt-get update && apt-get install -y \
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

# Install Python packages
RUN pip3 install --no-cache-dir \
    pandas \
    snakemake \
    cmapPy

# Install R packages from CRAN
RUN R -e 'install.packages(c( \
    "data.table", "tools", "dplyr", "ggplot2", "UpSetR", \
    "tidyr", "WGCNA", "devtools", "rmarkdown", "ggrepel", \
    "gprofiler2", "qs", "BiocManager" ))'

# Install MotrpacRatTraining6moData from GitHub
RUN R -e 'devtools::install_github("MoTrPAC/MotrpacRatTraining6moData")'

