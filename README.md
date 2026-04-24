# 2026-aspergillus-bioutility

## Purpose

We aim to search for proteins that have putative bio-utility across the tree of life. Here we establish a bio-utility searching pipeline to identify both objective and relative outlier proteins across 90 Aspergillus species. This work has implications for the future developent of in silico bioprospecting and fungal diversity. This involves collating 

## Installation and Setup

To run the analyses in this workflow first clone the github repo using

```{bash}
git clone https://github.com/Arcadia-Science/2026-aspergillus-bioutility
```

This repository uses conda to manage software environments and installations. You can find operating system-specific instructions for installing miniconda [here](https://docs.conda.io/projects/miniconda/en/latest/). After installing conda and [mamba](https://mamba.readthedocs.io/en/latest/), run the following command to create the pipeline run environment.

```{bash}
mamba env create -n aspergillus-bioutility --file envs/environment.yml
conda activate aspergillus-bioutility
```

Once the environment is loaded you can run each analysis step using the corresponding notebook. 

## Data

TODO: Add details about the description of input / output data and links to Zenodo depositions, if applicable.

## Overview

### Description of the folder structure

### Methods

TODO: Include a brief, step-wise overview of analyses performed.

> Example:
>
> 1.  Download scripts using `download.ipynb`.
> 2.  Preprocess using `./preprocessing.sh -a data/`
> 3.  Run Snakemake pipeline `snakemake --snakefile Snakefile`
> 4.  Generate figures using `pub/make_figures.ipynb`.

### Compute Specifications

TODO: Describe what compute resources were used to run the analysis. For example, you could list the operating system, number of cores, RAM, and storage space.

## Contributing

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md).
