## Introduction

Meteor2 is a plateform for quantitative metagenomics profiling of complex ecosystems.
Meteor2 relies on genes catalogue to perform species-level taxonomic profiling, functional analysis and strain-level population structure inference of metagenomic shotgun sequencing data.


## Dependencies

Besides python packages dependencies, Meteor requires:
- python 3.10+
- [bowtie2 2.3.5+](https://github.com/BenLangmead/bowtie2)
- [freebayes 1.3.6+](https://github.com/freebayes/freebayes)
<!-- - [mafft 7.487+](https://mafft.cbrc.jp/alignment/software/) -->

## Installation

Meteor is available with conda which includes all its dependencies:
```
conda create --name meteor -c conda-forge -c bioconda meteor
```

Or with pip with a recent Python 3.10+:
```
pip install meteor
```
You can test the installation of meteor with:
```
meteor test
```
## Getting started

Typically, the process will follow these steps:
1. [Download or build a reference catalogue with **meteor download**](#1-download-or-build-a-custom-reference)
2. [Organize the fastq into a specific directory structure with **meteor fastq**](#2-import-fastq)
3. [Generate the gene count table with **meteor mapping**](#3-generate-the-gene-count-table)
4. Compute taxonomical and/or functional abundances with **meteor profile**
5. Merge sample profiles with **meteor merge**
6. Generate strain profiles with **meteor strain**
7. Build phylogenetic trees with **meteor tree**.


### 1. Download your catalogue
-------------------------------------------

Meteor2 requires to download locally a microbial gene catalogue. There are currently 10 catalogues available through Meteor2, each one corresponding to a specific ecosystem. Type `meteor download --help` to get the list of available ecosystems. All catalogues are structured in exactly the same way and contain everything you need to get the whole process done: fasta files of the genes, Metagenomic Species (MSP) definition, functional and taxonomic annotation, etc. You can learn more about catalogue files and structure [here](#page_catalogue).

For a given ecosystem, two versions of the catalogue coexist: _full_ and _fast_. The _fast_ version is a streamlined version of the _full_ version, reduced to the 100 core genes of each MSP. It uses less time and memory to process samples, with a slight loss of specificity. Of course, functional profiling, which demands accessory genes detection, estimation and annotation, cannot be perform in fast mode.

Here, for demonstration purpose, we will take advantage of the fast mode, and download the catalogue associated with the human gut ecosytem:

```
meteor download -i human_gut --fast -o $CATALOGUE_DIR
```

Don't find your favourite ecosystem? Feel free to open an issue so that we can add it in a future release!

If you have already built your own catalogue, and you want to use it with Meteor2, we explain [here](#anchor) how you can achieve this.


### 2. Organize your sample directory
-------------------

Meteor2 needs fastq files to be in a specific architecture (basically, one directory for one sample containing all fastq, associated with specific json files). You will find comparable json files in all Meteor2 output. They are easily recognized thanks to their intruiguing suffix: _census_stage_N.json. In fastq directories, N = 0; in mapping directories, N = 1, etc. Don't overlook them, they are full of highly valuable information, such as "when? what parameters? which version?" or metrics directly computed on samples (examples will come later). 

In this tutorial, we will work on samples from [PRJEB42906](https://www.ebi.ac.uk/ena/browser/view/PRJEB42906), where healthy volunteers consumed a resistant dextrine or a control product and collected their feces at baseline and X weeks later. For saving time, we have selected 8 individuals from the resistant dextrine groups, and rarefied their samples (n = 16) to 100,000 reads each. To download them, type:

```
wget
```

All the fastq files are downloaded in the same directory. Fortunately, Meteor2 will help you in creating the correct directory structure:

```
meteor fastq
```


Meteor requires a first of fastq indexing:
```
meteor fastq -i <fastqdir>  [-p paired reads] -n <projectname> -o <outputdir>
```
When multiple sequencing are available for a library, the option -m allows to group these samples.
Example:

Illumina_lib1-**SAMPLE_01**.fastq <br />
Illumina_lib1-**SAMPLE_02**.fastq <br />
Illumina_lib2-**SAMPLE_01**.fastq <br />
Illumina_lib2-**SAMPLE_02**.fastq <br />

In this case, the following command will group these samples the same library:
```
meteor fastq -i ./  -m SAMPLE_\\d+ -n projectname -o outputdir
```

### 3. Generate the gene count table
----------------
Now you have your catalogue and your samples in the correct structure, you can finally start the actual sample processing!
Mapping the fastq files against the gene catalogue is a crucial step, as the mapped files (in cram format) really are the central piece of the whole Meteor2 machinery. They will be used to generate the gene count table from which species and functions abundance arise, but also to call SNPs and profile your sample at strain level.

 

The fastq files are mapped against a catalogue to generate a gene count table with the following command:
```
meteor mapping -i <fastqdir/sampledir> -r <refdir> -o <mappingdir>
```
We recommend to first filter out reads with low-quality, length < 60nt or belonging to the host.

### 4. Taxonomic and functional profiling
-------------------------

Genes from the catalogue are clustered into Metagenomic Species Pangeomes (MSP) with [MSPminer](https://academic.oup.com/bioinformatics/article/35/9/1544/5106712), and are functionnaly annotated against [KEGG r107](https://academic.oup.com/nar/article/36/suppl_1/D480/2507484), [DBcan](https://academic.oup.com/nar/article/51/W1/W115/7147496?login=true) (carbohydate active enzymes) and [MUSTARD](https://www.nature.com/articles/s41564-018-0292-6) (antibiotic resistant determinants).

 MSP and functional profiles are computed from the gene count table with the following command:

```
meteor profile -i <mappingdir/sampledir> -o <profiledir> -r <refdir> -n coverage
```

The "-n" parameter ensures read count normalization for gene length. If omitted, no normalization will be performed on the gene table.

This profiling step will generate:
- a Species abundance table;
- an ARD abundance table (full catalogue only);
- a DBCAN abundance table (full catalogue only);
- a Gut Metabolic Modules ([GMM](https://www.nature.com/articles/nmicrobiol201688)) abundance table (from the KO annotation) (full catalogue only).
- a Gut Brain Modules ([GBM](https://www.nature.com/articles/s41564-018-0337-x)) abundance table (from the KO, EGGNOG and TIGRFAM annotations) (full catalogue only).

### 5. Merging

To merge output from different samples into a single table, use the following command:

```
meteor merge -i <profiledir> -o <mergingdir>
```

### 5. Strain profiling
-------------------------

Meteor is capable of profiling strains in large metagenomic datasets. It identifies specific mutations from strains and applies them to the  gene catalog MSPs.

To use Meteor for strain profiling, use the following command:
```
meteor strain -i <mappingdir/sampledir> -o <straindir> -r <refdir>
```

Meteor computes mutation rates and trees between strains from samples using a GTR+GAMMA model with the following command:
```
meteor tree -i <straindir> -o <treedir>
```

## The METEOR team
The main contributors to METEOR:

* Franck Gauthier
* Amine Ghozlane
* Florian Plaza Oñate
* Nicolas Pons
* Florence Thirion


## Acknowledgements
Special thanks to the following people:
* Mathieu Almeida
* Emmanuelle Le Chatelier
