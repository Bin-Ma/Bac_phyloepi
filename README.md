
# PhyloEpi Tree Construction

This script (`Phyepi_tree.py`) constructs a phylogenetic tree based on DNA methylation patterns, enabling comparison with traditional sequence-based phylogenetic trees. It is designed for bacterial epigenetic studies, particularly for identifying epigenetic lineages and potential associations with phenotypes like antimicrobial resistance.

## Features

- Build a methylation-based phylogenetic tree (phylo-epigenetic tree)
- Outputs Newick format tree for downstream visualization

## Requirements

- Python 3.6+
- Dependencies:
  - `pandas`
  - `scipy`
  - `argparse`
  - `numpy`
  - `ape`
  - `rpy2`

Install required packages:

```bash
Bash: pip install pandas scipy numpy rpy2 
```
```
R: install.packages('ape')
```

### Required Arguments

| Argument       | Description                                                                 |
|----------------|-----------------------------------------------------------------------------|
| `index`        | Path to strain list (FASTA or identifier list for methylation presence).    |
| `out`          | Output prefix or directory for results.                                     |
| `methy_info`   | Methylation site data (CSV) with per-strain methylation status in column 8. |
| `motif_info`    | Motif infomation for each strains.      |



## Example

```bash
python Phyepi_tree.py \
  strain_index.csv \
    output/ \
    methylation_data.csv \
    motif_data.csv \
    
```

## Input Format

### `methy_info` CSV (example columns)

| Gene_ID | Site | Motif count |Methylation count| Strain count|Overlapping info|Length|Methylated_Strain_List |
|---------|------|-----|---|--|-|---|----------------------|
| 00001   | 125  | 80|60|84|0 |1000| strainA,strainC,...     |

### `motif_info` TSV
| Gene_ID | Site | strainB|strainC|strainD|strainE|strainF|strainG |
|---------|------|-----|---|--|-|---|----------------------|
| 00001   | 125  | 1|0|1|0 |1| 0     |

## Output

- `*.treefile`: Newick tree file based on methylation distance matrix
- Optionally, an annotated metadata-linked version for visualization in tools like iTOL
