# Bioinformatics Pipelines

A starter collection of reproducible command-line workflows for sequence analysis, genomics, and phylogenetics.

## What is included?

| Tool | Purpose | Output |
| --- | --- | --- |
| [FASTA QC](scripts/fasta_qc.py) | Sequence length, GC content, ambiguity and gap counts | CSV |
| [Alignment statistics](scripts/alignment_stats.py) | Site variation and pairwise uncorrected p-distance | CSV |
| [Read QC](workflows/read_qc.sh) | FastQC reports for FASTQ files | HTML and ZIP |
| [Phylogeny](workflows/phylogeny.sh) | MAFFT alignment and IQ-TREE 2 maximum-likelihood tree inference | FASTA, CSV, logs and tree files |

The Python utilities use only the standard library. The Bash workflows require external bioinformatics software.

## Quick start

Clone the repository:

```bash
git clone https://github.com/anandhamozumder/bioinformatics-pipelines.git
cd bioinformatics-pipelines
```

Use Python 3.10 or later to run the standalone utilities:

```bash
python3 scripts/fasta_qc.py examples/synthetic_alignment.fasta
python3 scripts/alignment_stats.py examples/synthetic_alignment.fasta
python3 scripts/alignment_stats.py examples/synthetic_alignment.fasta --mode pairs
```

Save CSV tables with shell redirection, for example:

```bash
mkdir -p results
python3 scripts/fasta_qc.py examples/synthetic_alignment.fasta > results/fasta_qc.csv
python3 scripts/alignment_stats.py examples/synthetic_alignment.fasta --mode pairs > results/pairwise_distances.csv
```

The six synthetic example sequences each contain 120 nucleotides. The site summary is expected to report 77 invariant sites and 43 variable sites. The example is artificial and does not represent biological research data.

## External workflows

Install the optional dependencies with Conda:

```bash
conda env create -f environment.yml
conda activate bioinformatics-pipelines
```

Alternatively, install MAFFT, IQ-TREE 2 and FastQC using your preferred package manager. Ensure the commands `mafft`, `iqtree2`, `fastqc` and `python3` are available on your PATH. These dependency ranges are not a locked environment; record the resolved versions for an actual analysis.

### Read quality control

```bash
bash workflows/read_qc.sh results_fastqc path/to/reads_R1.fastq.gz path/to/reads_R2.fastq.gz
```

Replace the example paths with your own FASTQ files. The output directory must not already exist. Use distinct input basenames to avoid ambiguous report names.

### Phylogenetic analysis

```bash
bash workflows/phylogeny.sh path/to/sequences.fasta results_phylogeny
```

The wrapper runs sequence QC, MAFFT, alignment statistics, IQ-TREE ModelFinder and 1,000 ultrafast bootstrap replicates. A fixed seed and one thread are used to support repeatability. Outputs include `alignment.fasta`, `site_stats.csv`, `tree.treefile` and `tree.iqtree`. Input should contain homologous nucleotide sequences suitable for alignment and phylogenetic inference.

Inspect sequence quality, homology, alignment quality, recombination, model fit and branch support before making biological interpretations. The workflow does not automatically perform these biological assessments.

## Interpretation and limitations

- GC percentage is calculated over canonical A/C/G/T bases; gaps and ambiguous symbols are excluded.
- Invariant and variable sites are counted using observed canonical bases; sites with fewer than two canonical observations are reported separately.
- Parsimony-informative sites require at least two distinct canonical bases, each observed at least twice, and are a subset of variable sites.
- Pairwise p-distance is the proportion of differences among positions where both sequences contain canonical bases, using pairwise deletion. It is not a model-corrected evolutionary distance or a dN/dS estimate.
- Pairwise comparisons scale quadratically with the number of records. These introductory utilities are intended for small to moderate datasets, not very large assemblies.

## Testing

```bash
python3 -m unittest discover -s tests -v
bash -n workflows/read_qc.sh
bash -n workflows/phylogeny.sh
```

The Python utilities have been tested with unit tests and the bundled synthetic dataset. The external workflows have been syntax-checked; their end-to-end execution requires the installed bioinformatics tools and has not yet been validated here.

## Repository structure

```text
bioinformatics-pipelines/
├── scripts/          # Python command-line utilities
├── workflows/        # Bash workflow wrappers
├── examples/         # Synthetic demonstration sequences
├── tests/            # Automated Python unit tests
├── environment.yml   # Optional Conda environment
├── README.md
└── LICENSE
```

## License

Distributed under the [MIT License](LICENSE). The included example sequences are synthetic. No unpublished research datasets are bundled.
