# treereduce

Scripts for picking a smaller set of genetically distinct isolates out of a large public collection, then downloading their sequencing data.

These were written to subset *Candida auris* isolates from the [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/) database. This database groups closely related isolates into **SNP clusters** and publishes a SNP tree for each cluster. `treereduce` uses those trees to remove near-duplicate isolates, so the isolates left in each cluster are at least a chosen SNP distance from one another.

## Workflow

```
SNP trees (Newick)  ──reduce.py──►  selected isolates per SNP cluster
                    ──convert.py──► extract SRA run / assembly accessions
                    ──download.py─► reads (fastq.gz) or assemblies
```

`create_new_accession_list.py` is a separate path that builds a download list from a BioProject, without trees.

### How it works

For each tree, and for each distance threshold:

1. **Clean** the tree by removing single quotes from tip names.
2. **Build a distance matrix** of tip-to-tip distances with `gotree matrix`. In Pathogen Detection SNP trees, branch lengths are in SNPs, so these distances are approximate SNP distances.
3. **Pick isolates to drop.** The rows of the matrix are shuffled using a fixed random seed (`777`). The script walks through the rows in that order. For each isolate that has not already been dropped, it marks every other isolate closer than the threshold for removal. The result is a random but reproducible set of isolates that are all at least the threshold apart.
4. **Prune** the marked tips with `gotree prune` and recalculate the distance matrix of the pruned tree.
5. **Record** the isolates that remain.

The script also handles two gotree limitations. gotree cannot prune a tree down to exactly two tips, so the script keeps one extra tip in that case and drops it when it writes the isolate list. If the pruned matrix comes out empty, the script keeps one isolate from the tree, chosen at random, so that every SNP cluster is still represented.

## Notes and limitations

- Isolates are only removed **within** a SNP cluster. Clusters are processed separately, and every cluster keeps at least one isolate.
- Isolates that are not assigned to any SNP cluster have no tree, so `reduce.py` never sees them.
- Which isolate is kept from a group of close relatives is random but reproducible. Changing the seed can give a different selection of the same size or close to it.

## Requirements

- Python 3
- [gotree](https://github.com/evolbioinfo/gotree) v0.4.4 as a Singularity image, `gotree_0-4-4.sif`, in the folder you run from. `singularity_gotree.job` pulls it:
  ```bash
  singularity pull gotree_0-4-4.sif docker://evolbioinfo/gotree:v0.4.4
  ```
- For downloading: [SRA Toolkit](https://github.com/ncbi/sra-tools) (`fasterq-dump`) and [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/) (`datasets`)
- For `create_new_accession_list.py`: [Entrez Direct](https://www.ncbi.nlm.nih.gov/books/NBK179288/) (`esearch`, `efetch`)

The `.job` files are example SLURM scripts for the University of Michigan Great Lakes cluster. Change the account, paths and email before using them.

## 1. Choose isolates: `reduce.py`

### Input

- One Newick tree per SNP cluster from Pathogen Detection, saved in `trees/newick_trees/` with names ending in `.newick_tree.newick` (for example `PDS000123456.1.newick_tree.newick`). Everything before that suffix becomes the cluster's name in the output.


### Thresholds

By default, `reduce.py` runs at 5, 10, 20, 30, 40, 50, 60, 70, 80, 100, 200 and 500 SNPs. To change the thresholds, the input folder or the seed, edit the `__main__` block at the bottom of the script. Paths there must end with `/`.

```bash
module load singularity
python reduce.py        # or: sbatch run_reduce.job
```

### Output

There is one folder for each threshold, for example `results/results_t30/`:

| File | Contents |
|---|---|
| `summary/isolate_list_t30.tsv` | Selected isolates: `isolate<TAB>snp_cluster` (no header) |
| `summary/summary.tsv` | One row per cluster: original tree size, tips removed, new tree size, isolates selected |
| `<cluster>_pruned_cleaned_tree.newick` | Pruned tree |
| `<cluster>_pruned_distances.tsv` | Distance matrix of the pruned tree |
| `temp/` | Cleaned trees and distance matrices before pruning |

Looking at `summary.tsv` across thresholds is a quick way to see how much each threshold shrinks the dataset before you choose one.

## 2. Map isolates to accessions: `convert.py`

The trees are labelled with Pathogen Detection **isolate IDs** (`PDT...`). `convert.py` looks each one up in a table exported from the Pathogen Detection **Isolates Browser** (for example `c_auris_isolates_browser_all_02-17-25.tsv`). The script needs the columns `Isolate`, `Run` and `Assembly`.

- If the isolate has an SRA run, the script outputs the run (`run`, `SRR...`).
- If not, it outputs the assembly instead (`assembly`, `GCA_...`).

The input, output and lookup table are set at the bottom of the script. By default it reads the 30-SNP list:

```python
inp  = 'results/results_t30/summary/isolate_list_t30.tsv'
outp = 'sra_run_list_t30.tsv'
conv = 'c_auris_isolates_browser_all_02-17-25.tsv'
```

The output is a three-column, tab-separated file, `type<TAB>accession<TAB>snp_cluster`, which `download.py` takes as input.

## 3. Download data: `download.py`

```bash
python download.py \
  --input sra_run_list_t30.tsv \
  --output_dir /path/to/raw_reads/ \
  --temp /path/to/temp/ \
  --finished_directory_list /path/to/raw_reads/ /path/to/older_downloads/
```

- `run` rows are downloaded with `fasterq-dump --split-3`. The files are renamed to `<SRR>_R1.fastq.gz` / `<SRR>_R2.fastq.gz` and compressed. The script prints a warning if either read file is missing.
- `assembly` rows are downloaded with `datasets download genome accession` into `<output_dir>/assemblies/<GCA>/`, along with their GFF3, CDS, protein, RNA and sequence-report files.
- `--finished_directory_list` skips accessions that already have reads or an assembly folder in any of the listed folders. Pointing it at the output folder lets an interrupted download pick up where it stopped.

Note:
- **Everything in `--temp` is deleted** at the start of each run, so use a folder made only for this.
- Folder paths must end with `/`.
- The input must be tab-separated with exactly three columns, even if the file is named `.csv`.

See `run_download.job` for an example.

## Optional: download a whole BioProject: `create_new_accession_list.py`

This script handles samples that are not in Pathogen Detection SNP trees, such as new submissions. It lists every SRA run in a BioProject and leaves out runs whose accessions already appear in the `Sample` column of an existing assembly QC file. It writes a list that `download.py` can read, with `notree` in the cluster column.

```bash
python create_new_accession_list.py \
  --bioproject PRJNA1179935 \
  --master_qc_file master_qc.tsv \
  --output accessions_to_download.tsv
```

`mdhhs_accessions_dltable_2025-08-06.csv` is an example of the file this script writes.

