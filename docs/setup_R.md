# R setup (offline network step only)

The online/inference path is pure Python; R is needed only to build co-expression networks (O5).

Tested: Ubuntu 24.04, R 4.3.3, WGCNA 1.74, dynamicTreeCut 1.63.1, fastcluster 1.3.0.

```bash
apt-get install -y r-base r-base-dev libcurl4-openssl-dev libssl-dev libxml2-dev libuv1-dev \
  libfontconfig1-dev libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev
Rscript -e 'options(repos=c(CRAN="https://cloud.r-project.org")); install.packages("BiocManager");
  BiocManager::install(c("impute","preprocessCore","GO.db","AnnotationDbi"), ask=FALSE, update=FALSE);
  install.packages(c("WGCNA","dynamicTreeCut"))'
```
