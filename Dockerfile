FROM rocker/rstudio:4.4.1


### Dependancies

RUN apt-get update && apt-get install -f && apt-get install -y python3 python3-setuptools python3-dev python3-pip
RUN apt-get install -y libcurl4-openssl-dev 
RUN apt-get install -y libcairo2-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev libxt-dev libharfbuzz-dev libfribidi-dev


### R packages

RUN R -e 'install.packages("rmarkdown")'
RUN R -e 'install.packages("UpSetR")'
RUN R -e 'install.packages("ggrepel")'
RUN R -e 'install.packages("gprofiler2")'
RUN R -e 'install.packages("data.table")'

### Bioconductor

RUN R -e 'install.packages("BiocManager", repos = "http://cran.rstudio.com/")'

RUN R -e 'install.packages("devtools")'
RUN R -e 'devtools::install_github("MoTrPAC/MotrpacRatTraining6moData")'


RUN apt-get update && apt-get install -y libglpk40 libglpk-dev

