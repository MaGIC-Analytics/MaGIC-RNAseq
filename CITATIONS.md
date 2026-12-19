# magic/rnaseq: Citations

magic/rnaseq has no DOI for version 1.1.0: cite it by name, version and repository
(<https://github.com/MaGIC-Analytics/MaGIC-RNAseq>), together with the tools and data sources
below. The "Methods and tool citations" section of each run's MultiQC report lists the entries
that apply to that run.

Each reference is given as its own source states it: the tool's citation page, the citation
metadata of the R package (`citation()` in the pipeline's images), `CITATIONS.md` of
nf-core/rnaseq for the tools both pipelines share, or the attribution file of the
`magic-r-enrich` image for the bundled data. A tool without a published reference is named with
its URL.

## [nf-core](https://pubmed.ncbi.nlm.nih.gov/32055031/)

> Ewels PA, Peltzer A, Fillinger S, Patel H, Alneberg J, Wilm A, Garcia MU, Di Tommaso P, Nahnsen S. The nf-core framework for community-curated bioinformatics pipelines. Nat Biotechnol. 2020 Mar;38(3):276-278. doi: 10.1038/s41587-020-0439-x. PubMed PMID: 32055031.

## [Nextflow](https://pubmed.ncbi.nlm.nih.gov/28398311/)

> Di Tommaso P, Chatzou M, Floden EW, Barja PP, Palumbo E, Notredame C. Nextflow enables reproducible computational workflows. Nat Biotechnol. 2017 Apr 11;35(4):316-319. doi: 10.1038/nbt.3820. PubMed PMID: 28398311.

## Pipeline tools

- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)

  > Andrews, S. (2010). FastQC: A Quality Control Tool for High Throughput Sequence Data [Online].

- [fastp](https://www.ncbi.nlm.nih.gov/pubmed/30423086/)

  > Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics. 2018 Sep 1;34(17):i884-i890. doi: 10.1093/bioinformatics/bty560. PubMed PMID: 30423086; PubMed Central PMCID: PMC6129281.

- [BBMap](https://sourceforge.net/projects/bbmap/) (BBSplit, with `--run_bbsplit`)

- [SortMeRNA](https://pubmed.ncbi.nlm.nih.gov/23071270/) (with `--run_sortmerna`)

  > Kopylova E, Noé L, Touzet H. SortMeRNA: fast and accurate filtering of ribosomal RNAs in metatranscriptomic data Bioinformatics. 2012 Dec 15;28(24):3211-7. doi: 10.1093/bioinformatics/bts611. Epub 2012 Oct 15. PubMed PMID: 23071270.

- [fq](https://github.com/stjude-rust-labs/fq) (read subsampling)

- [GffRead](https://pubmed.ncbi.nlm.nih.gov/32489650/)

  > Pertea G, Pertea M. GFF Utilities: GffRead and GffCompare. F1000Res. 2020 Apr 28;9:ISCB Comm J-304. doi: 10.12688/f1000research.23297.2. eCollection 2020. PubMed PMID: 32489650; PubMed Central PMCID: PMC7222033.

- [ea-utils](https://github.com/ExpressionAnalysis/ea-utils) (`gtf2bed`)

- [STAR](https://pubmed.ncbi.nlm.nih.gov/23104886/)

  > Dobin A, Davis CA, Schlesinger F, Drenkow J, Zaleski C, Jha S, Batut P, Chaisson M, Gingeras TR. STAR: ultrafast universal RNA-seq aligner Bioinformatics. 2013 Jan 1;29(1):15-21. doi: 10.1093/bioinformatics/bts635. Epub 2012 Oct 25. PubMed PMID: 23104886; PubMed Central PMCID: PMC3530905.

- [Salmon](https://pubmed.ncbi.nlm.nih.gov/28263959/)

  > Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. Salmon provides fast and bias-aware quantification of transcript expression Nat Methods. 2017 Apr;14(4):417-419. doi: 10.1038/nmeth.4197. Epub 2017 Mar 6. PubMed PMID: 28263959; PubMed Central PMCID: PMC5600148.

- [SAMtools](https://pubmed.ncbi.nlm.nih.gov/19505943/)

  > Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer N, Marth G, Abecasis G, Durbin R; 1000 Genome Project Data Processing Subgroup. The Sequence Alignment/Map format and SAMtools. Bioinformatics. 2009 Aug 15;25(16):2078-9. doi: 10.1093/bioinformatics/btp352. Epub 2009 Jun 8. PubMed PMID: 19505943; PubMed Central PMCID: PMC2723002.

- [Picard](http://broadinstitute.github.io/picard)

- [RSeQC](https://pubmed.ncbi.nlm.nih.gov/22743226/)

  > Wang L, Wang S, Li W. RSeQC: quality control of RNA-seq experiments Bioinformatics. 2012 Aug 15;28(16):2184-5. doi: 10.1093/bioinformatics/bts356. Epub 2012 Jun 27. PubMed PMID: 22743226.

- [Qualimap 2](https://pubmed.ncbi.nlm.nih.gov/26428292/)

  > Okonechnikov K, Conesa A, García-Alcalde F. Qualimap 2: advanced multi-sample quality control for high-throughput sequencing data Bioinformatics. 2016 Jan 15;32(2):292-4. doi: 10.1093/bioinformatics/btv566. Epub 2015 Oct 1. PubMed PMID: 26428292; PubMed Central PMCID: PMC4708105.

- [dupRadar](https://pubmed.ncbi.nlm.nih.gov/27769170/)

  > Sayols S, Scherzinger D, Klein H. dupRadar: a Bioconductor package for the assessment of PCR artifacts in RNA-Seq data BMC Bioinformatics. 2016 Oct 21;17(1):428. doi: 10.1186/s12859-016-1276-2. PubMed PMID: 27769170; PubMed Central PMCID: PMC5073875.

- [BEDTools](https://pubmed.ncbi.nlm.nih.gov/20110278/) (bigWig tracks, with `--save_bigwig`)

  > Quinlan AR, Hall IM. BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics. 2010 Mar 15;26(6):841-2. doi: 10.1093/bioinformatics/btq033. Epub 2010 Jan 28. PubMed PMID: 20110278; PubMed Central PMCID: PMC2832824.

- [UCSC tools](https://pubmed.ncbi.nlm.nih.gov/20639541/) (bigWig tracks, with `--save_bigwig`)

  > Kent WJ, Zweig AS, Barber G, Hinrichs AS, Karolchik D. BigWig and BigBed: enabling browsing of large distributed datasets. Bioinformatics. 2010 Sep 1;26(17):2204-7. doi: 10.1093/bioinformatics/btq351. Epub 2010 Jul 17. PubMed PMID: 20639541; PubMed Central PMCID: PMC2922891.

- [Kraken2](https://doi.org/10.1186/s13059-019-1891-0)

  > Wood, D. E., Lu, J., & Langmead, B. (2019). Improved metagenomic analysis with Kraken 2. Genome Biology, 20(1), 257. https://doi.org/10.1186/s13059-019-1891-0

- [Bracken](https://doi.org/10.7717/peerj-cs.104)

  > Lu, J., Breitwieser, F. P., Thielen, P., & Salzberg, S. L. (2017). Bracken: estimating species abundance in metagenomics data. PeerJ. Computer Science, 3(e104), e104. https://doi.org/10.7717/peerj-cs.104

- [KrakenTools](https://github.com/jenniferlu717/KrakenTools)

  > Lu J, Rincon N, Wood D E, Breitwieser F P, Pockrandt C, Langmead B, Salzberg S L, Steinegger M. Metagenome analysis using the Kraken software suite. Nature Protocols, doi: 10.1038/s41596-022-00738-y (2022)

- [Krona](https://github.com/marbl/Krona/wiki)

  > Ondov BD, Bergman NH, and Phillippy AM. Interactive metagenomic visualization in a Web browser. BMC Bioinformatics. 2011 Sep 30; 12(1):385. (PubMed 21961884)

- [MultiQC](https://pubmed.ncbi.nlm.nih.gov/27312411/)

  > Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics. 2016 Oct 1;32(19):3047-8. doi: 10.1093/bioinformatics/btw354. Epub 2016 Jun 16. PubMed PMID: 27312411; PubMed Central PMCID: PMC5039924.

- [Quarto](https://github.com/quarto-dev/quarto-cli) (the HTML report)

  > Allaire J.J., Teague C., Scheidegger C., Xie Y., Dervieux C., Woodhull G. Quarto. doi: 10.5281/zenodo.5960048

## R and R packages

- [R](https://www.R-project.org/)

  > R Core Team (2026). R: A Language and Environment for Statistical Computing. R Foundation for Statistical Computing, Vienna, Austria.

- [tximport](https://bioconductor.org/packages/tximport/)

  > Soneson C, Love MI, Robinson MD (2015). "Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences." F1000Research, 4. doi:10.12688/f1000research.7563.1

- [DESeq2](https://bioconductor.org/packages/DESeq2/)

  > Love MI, Huber W, Anders S (2014). "Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2." Genome Biology, 15, 550. doi:10.1186/s13059-014-0550-8

- [ashr](https://CRAN.R-project.org/package=ashr) (fold-change shrinkage, `--de_shrink ashr`, and the fallback of `apeglm`)

  > Stephens M, Carbonetto P, Gerard D, Lu M, Sun L, Willwerscheid J, Xiao N (2023). ashr: Methods for Adaptive Shrinkage, using Empirical Bayes. doi:10.32614/CRAN.package.ashr

- [apeglm](https://bioconductor.org/packages/apeglm/) (`--de_shrink apeglm`)

  > Zhu A, Ibrahim JG, Love MI (2018). "Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences." Bioinformatics. doi:10.1093/bioinformatics/bty895

- [limma](https://bioconductor.org/packages/limma/) (batch-corrected VST, with `--batch_col`)

  > Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK (2015). "limma powers differential expression analyses for RNA-sequencing and microarray studies." Nucleic Acids Research, 43(7), e47. doi:10.1093/nar/gkv007

- [fgsea](https://bioconductor.org/packages/fgsea/) (GSEA)

  > Korotkevich G, Sukhov V, Sergushichev A (2019). "Fast gene set enrichment analysis." bioRxiv. doi:10.1101/060012

- [clusterProfiler](https://bioconductor.org/packages/clusterProfiler/) (ORA)

  > Wu T, Hu E, Xu S, Chen M, Guo P, Dai Z, Feng T, Zhou L, Tang W, Zhan L, Fu x, Liu S, Bo X, Yu G (2021). "clusterProfiler 4.0: A universal enrichment tool for interpreting omics data." The Innovation, 2(3), 100141. doi:10.1016/j.xinn.2021.100141

- [GSVA](https://bioconductor.org/packages/GSVA/) (with `--run_gsva`)

  > Hänzelmann S, Castelo R, Guinney J (2013). "GSVA: gene set variation analysis for microarray and RNA-Seq data." BMC Bioinformatics, 14, 7. doi:10.1186/1471-2105-14-7

- [WGCNA](https://CRAN.R-project.org/package=WGCNA) (with `--run_wgcna`)

  > Langfelder P, Horvath S (2008). "WGCNA: an R package for weighted correlation network analysis." BMC Bioinformatics, 559. <https://link.springer.com/article/10.1186/1471-2105-9-559>

- [igraph](https://igraph.org) (STRING network, with `--run_string_ppi`)

  > Csárdi G, Nepusz T (2006). "The igraph software package for complex network research." InterJournal, Complex Systems, 1695.

## Data sources

The gene sets and the STRING tables for human and mouse are bundled in the image
`ghcr.io/magic-analytics/magic-r-enrich:1.0.1`; its attribution file
(`/opt/magic/data/ATTRIBUTION.md` in the image) states the sources, versions, licences and
changes in full. A custom gene-set directory (`--pathway_geneset_db`) or STRING directory
(`--string_db_dir`) replaces the bundled tables; GMT files (`--pathway_gmt`) carry their own
provenance.

- [Molecular Signatures Database (MSigDB)](https://www.gsea-msigdb.org/gsea/msigdb/), release 2026.1. Licence: CC BY 4.0. MSigDB asks users to cite Subramanian, Tamayo, et al. (2005) and, as appropriate, the source of each gene set:

  > Subramanian, Tamayo, et al. (2005), PNAS, <https://www.pnas.org/content/102/43/15545>

  > Liberzon, et al. (2011), Bioinformatics, <https://doi.org/10.1093/bioinformatics/btr260>

  > Liberzon, et al. (2015), Cell Systems (the hallmark collection), <https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4707969/>

- [Gene Ontology](https://geneontology.org/) (keys `go_bp`, `go_mf`, `go_cc`). Licence: CC BY 4.0.

  > Ashburner et al., "Gene ontology: tool for the unification of biology", Nat Genet 2000, doi:10.1038/75556

  > The Gene Ontology Consortium, "The Gene Ontology knowledgebase in 2026", Nucleic Acids Res 2025, doi:10.1093/nar/gkaf1292

- [Reactome](https://reactome.org/) (key `reactome`). Licence: CC0 1.0. Citation: <http://www.reactome.org/cite>.

- KEGG MEDICUS gene sets (key `kegg`): MSigDB gene sets derived from the freely available subset of [KEGG MEDICUS](https://www.genome.jp/kegg/medicus.html), (c) 2009- 2023 Kanehisa Laboratories. Licence: CC BY-SA 4.0 (the `kegg` rows of the bundled tables are offered under the same licence). KEGG legacy and BioCarta gene sets are not bundled.

- [WikiPathways](https://www.wikipathways.org/) (part of key `c2`). Licence: CC0 1.0. Citation: <https://www.wikipathways.org/cite.html>.

- [STRING](https://string-db.org/) v12.0 (with `--run_string_ppi`). Licence: CC BY 4.0.

  > Szklarczyk D, Kirsch R, Koutrouli M, Nastou K, Mehryary F, Hachilif R, Gable AL, Fang T, Doncheva NT, Pyysalo S, Bork P, Jensen LJ, von Mering C. The STRING database in 2023: protein-protein association networks and functional enrichment analyses for any sequenced genome of interest. Nucleic Acids Res. 2023;51(D1):D638-D646. PubMed 36370105.

## Software packaging and containerisation tools

- [Bioconda](https://pubmed.ncbi.nlm.nih.gov/29967506/)

  > Grüning B, Dale R, Sjödin A, Chapman BA, Rowe J, Tomkins-Tinch CH, Valieris R, Köster J; Bioconda Team. Bioconda: sustainable and comprehensive software distribution for the life sciences. Nat Methods. 2018 Jul;15(7):475-476. doi: 10.1038/s41592-018-0046-7. PubMed PMID: 29967506.

- [BioContainers](https://pubmed.ncbi.nlm.nih.gov/28379341/)

  > da Veiga Leprevost F, Grüning B, Aflitos SA, Röst HL, Uszkoreit J, Barsnes H, Vaudel M, Moreno P, Gatto L, Weber J, Bai M, Jimenez RC, Sachsenberg T, Pfeuffer J, Alvarez RV, Griss J, Nesvizhskii AI, Perez-Riverol Y. BioContainers: an open-source and community-driven framework for software standardization. Bioinformatics. 2017 Aug 15;33(16):2580-2582. doi: 10.1093/bioinformatics/btx192. PubMed PMID: 28379341; PubMed Central PMCID: PMC5870671.

- [Docker](https://dl.acm.org/doi/10.5555/2600239.2600241)

  > Merkel, D. (2014). Docker: lightweight linux containers for consistent development and deployment. Linux Journal, 2014(239), 2. doi: 10.5555/2600239.2600241.

- [Singularity](https://pubmed.ncbi.nlm.nih.gov/28494014/)

  > Kurtzer GM, Sochat V, Bauer MW. Singularity: Scientific containers for mobility of compute. PLoS One. 2017 May 11;12(5):e0177459. doi: 10.1371/journal.pone.0177459. eCollection 2017. PubMed PMID: 28494014; PubMed Central PMCID: PMC5426675.

- [Apptainer](https://apptainer.org/)
