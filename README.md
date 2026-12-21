### Repository of the scripts used in Brückner, L., Xu, R., Tang, J. et al. Micronuclear ecDNA constrains tumor cell fitness and is associated with favorable patient survival. Nat Genet (2026). https://doi.org/10.1038/s41588-026-02782-w


#### Single micronucleus sequencing analysis (includes code for preprocessing, analysis and plotting; includes preprocessed raw files and plots)
> ###### [single_micronucleus_seq](https://github.com/henssen-lab/ecDNA_microncleus/tree/main/single_micronucleus_seq)

#### RNA sequencing analysis (includes code for processing, analysis and plotting; includes raw count data)
> ###### [RNAseq](https://github.com/henssen-lab/ecDNA_microncleus/tree/main/RNAseq)

#### ChIPseq plotting (includes code for processing, plotting)
> ###### [ChIPseq](https://github.com/henssen-lab/ecDNA_microncleus/tree/main/ChIPseq)

#### Nanopore replication fork analysis (includes code for processing, analysis and plotting)
> ###### [nanopore](https://github.com/henssen-lab/ecDNA_microncleus/tree/main/nanopore)


##### This code has been tested on aarch64-apple-darwin20 (64-bit) running under: macOS Monterey 12.3.
##### Raw data for this study has been deposited to ArrayExpress under accessions E-MTAB-16933 (RNAseq), E-MTAB-16944 (ChIPseq) and ENA under accessions PRJEB112294 (single micronucleus sequencing) and PRJEB111610 (nanopore).


##### (20.12.2026) Note: We'd like to thank J.B. for a discovering a typo in lines 728 and 767 in [run_analysis_plotting.R](https://github.com/henssen-lab/ecDNA_microncleus/blob/main/single_micronucleus_seq/scripts/run_analysis_plotting.R), in which the wrong variable was assigned for CDK4, leading to inaccurate CDK4 counts. This has now been corrected from 'CDK4 <- c(MDM2,x)' to 'CDK4 <- c(CDK4,x)' and the corresponding plots (suppl. figs. 9b,d) have been updated. This change does not change or impair the results, interpretations or conclusions of this article.

