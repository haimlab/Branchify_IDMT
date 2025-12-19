# IDMT - Independent Mutation and Reversal Tracking

## Overview

IDMT (Independent Mutation and Reversal Tracking) is a phylogenetic analysis tool that calculates mutation frequencies by traversing phylogenetic trees. It tracks independent mutations and reversals at specific amino acid positions, providing insights into evolutionary patterns and mutation dynamics.

## What IDMT Does

IDMT analyzes phylogenetic trees to:
1. **Track independent mutations**: Count mutations where an amino acid changes from parent to child
2. **Detect reversals**: Identify mutations that return to amino acids seen earlier in the evolutionary lineage
3. **Calculate frequencies**: Normalize mutation counts by intermediate nodes to get mutation frequencies
4. **Compare across groups**: Analyze multiple phylogenetic groups and calculate mean/geometric mean frequencies

## Prerequisites

- Python 3.x
- Required Python packages:
  - `Bio` (BioPython)
  - `pandas`
  - `numpy`
  - `scipy`

Install dependencies:
```bash
pip install biopython pandas numpy scipy
```

## Workflow Overview

The IDMT analysis follows this workflow:

```
Branchify Output (.txt) 
    ↓
Fasta_Splitter.py (creates grouped fasta files)
    ↓
Create phylogenetic trees for each group (.nwk files)
    ↓
Single-IDMT.py or Paired-IDMT.py (analyze mutations)
    ↓
Excel output with mutation frequencies
```

## Step-by-Step Workflow

### Step 1: Prepare Input Files

You need:
1. **Branchify output file** (`.txt` format) - Contains groups of accessions
   - Example: `Input files/B_0.4.txt`
   - Format: `Group_X_Y:` followed by accession numbers

2. **Full sequence FASTA file** - Contains all sequences
   - Example: `Input files/CladeB_AminoAcid(HXBC2).fasta`
   - Contains amino acid sequences for all accessions

3. **Consensus reference sequence** - Reference sequence file
   - Example: `Input files/Con_amino_B_lin.fa`
   - Must contain a sequence named `CON_B` (used as root)

### Step 2: Split Sequences into Groups (Fasta_Splitter.py)

The `Fasta_Splitter.py` script takes Branchify groups and creates separate FASTA files for each group.

**Configuration** (edit at top of file):
```python
INPUT_TXT_FILE = "Input files/B_0.4.txt"
INPUT_FASTA_FILE = "Input files/CladeB_AminoAcid(HXBC2).fasta"
CON_SEQUENCE_FILE = "Input files/Con_amino_B_lin.fa"
OUTPUT_FOLDER = "Grouped Fasta"
MIN_SEQUENCE_LIMIT = 30  # Minimum sequences per group
```

**Run:**
```bash
python Fasta_Splitter.py
```

**Output:**
- Creates `Grouped Fasta/` folder with files like:
  - `Group_0_241.fasta`
  - `Group_1_226.fasta`
  - etc.
- Each file contains:
  - `CON_B` sequence at the top (root sequence)
  - All sequences for accessions in that group

### Step 3: Create Phylogenetic Trees

For each group FASTA file, create a corresponding Newick tree file (`.nwk`):
- Use phylogenetic tree construction tools (e.g., RAxML, IQ-TREE, FastTree)
- Save trees in `Grouped nwk/` folder
- Files should match FASTA names: `Group_0_241.nwk`, `Group_1_226.nwk`, etc.
- Trees must be rooted with `CON_B` as the root

### Step 4: Run IDMT Analysis

Choose one of two analysis types:

#### Option A: Single-Site Analysis (Single-IDMT.py)

Analyzes each amino acid position individually (e.g., site 474, site 476).

**Configuration** (edit at top of file):
```python
fasta_folder = "Grouped Fasta"
nwk_folder = "Grouped nwk"
con_ref_file = "Input files/Con_amino_B_lin.fa"
root_name = "CON_B"
total_sites = 856  # Total number of amino acid positions
```

**Run:**
```bash
python Single-IDMT.py
```

**Output:**
- `CladeB_Mutation_Ratio.xlsx` with two sheets:
  - **Independent_Mutations**: Frequency of independent mutations per amino acid per site
  - **Summary**: Tree statistics (nodes, leaves, intermediate nodes) per group

**Output Format:**
- Columns: `Site`, `Amino Acid`, `Group_0_241`, `Group_1_226`, ..., `Mean`, `Geometric Mean`
- Rows: One per site-amino acid combination (856 sites × 20 amino acids = 17,120 rows)
- Values: Mutation frequency (0.0 to 1.0) or `-` if site was skipped

#### Option B: Paired-Site Analysis (Paired-IDMT.py)

Analyzes two sites together, tracking amino acid pairs (e.g., sites 474-476).

**Configuration** (edit at top of file):
```python
fasta_folder = "Grouped Fasta"
nwk_folder = "Grouped nwk"
con_ref_file = "Input files/Con_amino_B_lin.fa"
root_name = "CON_B"
site1 = 474  # First site (1-based)
site2 = 476  # Second site (1-based)
```

**Run:**
```bash
python Paired-IDMT.py
```

**Output:**
- `Combo_IDMT_474_476.xlsx` with three sheets:
  - **Independent_Mutations**: Frequency of independent mutations per amino acid pair
  - **Reversals**: Frequency of reversals per amino acid pair
  - **Summary**: Tree statistics per group

**Output Format:**
- Columns: `Site`, `474 Amino Acid`, `476 Amino Acid`, `Group_0_241`, ..., `Mean`, `Geometric Mean`
- Rows: One per amino acid pair (20 × 20 = 400 rows)
- Values: Mutation frequency or `-` if pair was skipped

## Key Concepts

### Independent Mutation
A mutation where the amino acid (or pair) changes from parent to child node.
- **Single-site**: Parent has D, child has N → Independent mutation to N
- **Paired-site**: Parent has (D, R), child has (N, G) → Independent mutation to (N, G)

### Reversal
An independent mutation that returns to an amino acid (or pair) seen earlier in the evolutionary lineage.
- **Example**: Root has D → changes to N → changes back to D
- The second change (N→D) is a reversal because D was in the ancestral lineage

### Lineage Stack
A history tracking mechanism that records amino acids (or pairs) from root to current node.
- Used to detect reversals
- Example: `[D, D, N, D, N]` means the lineage went: D → D → N → D → N

### Mode vs Reference Check
Before analyzing a site:
1. **Mode**: Most common amino acid in the dataset
2. **Reference**: Expected amino acid from consensus sequence
3. **If mode ≠ reference**: Site is skipped (marked as `-` in output)
4. **If mode = reference**: Site is analyzed

This ensures only stable/consistent sites are analyzed.

### Frequency Calculation
```
Frequency = (Number of mutations) / (Intermediate nodes)
```

- **Intermediate nodes** = Total nodes - Leaf nodes - 1 (root)
- Represents internal branches in the tree
- Normalizes mutation counts by tree structure

### Mean vs Geometric Mean
- **Mean**: Arithmetic average across all groups
- **Geometric Mean**: Better for ratios and multiplicative data
- Both are calculated only for groups where the site was analyzed (not skipped)

## File Structure

```
IDMT/
├── README.md                          # This file
├── Single-IDMT.py                     # Single-site analysis script
├── Paired-IDMT.py                     # Paired-site analysis script
├── Fasta_Splitter.py                  # Creates grouped FASTA files
├── Input files/                       # Input data
│   ├── B_0.4.txt                      # Branchify output (groups)
│   ├── CladeB_AminoAcid(HXBC2).fasta  # All sequences
│   └── Con_amino_B_lin.fa             # Consensus reference
├── Grouped Fasta/                     # Output from Fasta_Splitter
│   ├── Group_0_241.fasta
│   ├── Group_1_226.fasta
│   └── ...
├── Grouped nwk/                       # Phylogenetic trees (user-created)
│   ├── Group_0_241.nwk
│   ├── Group_1_226.nwk
│   └── ...
└── Explanation_Site_474.txt           # Detailed explanation (single site)
└── Explanation_Site_Pair_474_476.txt  # Detailed explanation (paired sites)
```

## Example Usage

### Example 1: Analyze Single Site 474

1. **Prepare files** (already done if following workflow)
2. **Edit Single-IDMT.py**:
   ```python
   total_sites = 856  # Or set to 474 if only analyzing up to site 474
   ```
3. **Run**: `python Single-IDMT.py`
4. **Result**: `CladeB_Mutation_Ratio.xlsx` with mutation frequencies for all sites

### Example 2: Analyze Site Pair 474-476

1. **Prepare files** (already done)
2. **Edit Paired-IDMT.py**:
   ```python
   site1 = 474
   site2 = 476
   ```
3. **Run**: `python Paired-IDMT.py`
4. **Result**: `Combo_IDMT_474_476.xlsx` with pair mutation frequencies

## Troubleshooting

### "No .nwk files found"
- Ensure `Grouped nwk/` folder exists and contains `.nwk` files
- Check that file names match FASTA file names (without extension)

### "FASTA file not found"
- Ensure `Grouped Fasta/` folder exists
- Run `Fasta_Splitter.py` first to create grouped FASTA files

### "CON_B not found in reference"
- Check that `Con_amino_B_lin.fa` contains a sequence with header `>CON_B`
- Verify the root name matches `root_name` configuration

### All values are "-" in output
- Check that mode amino acid matches reference amino acid
- Verify consensus reference file is correct
- Check that trees are properly rooted with CON_B

### "Accession not found" warnings
- Some accessions in Branchify groups may not be in the FASTA file
- This is normal if sequences were filtered
- Warnings don't stop execution

## Output Interpretation

### Single-Site Output
- **High frequency** (e.g., 0.25) = 25% of intermediate nodes show this mutation
- **Low frequency** (e.g., 0.01) = Rare mutation
- **"-"** = Site was skipped (mode ≠ reference)

### Paired-Site Output
- **High frequency for (N, G)** = Sites 474 and 476 frequently mutate together to N-G
- **Reversals** = Mutations that return to previously seen pairs
- Indicates **covariation** between the two sites

## Advanced Notes

- **Why track reversals?** Reversals indicate evolutionary pressure or functional constraints
- **Why use geometric mean?** Better for ratio data and multiplicative relationships
- **Why skip when mode ≠ reference?** Ensures analysis focuses on stable sites
- **Why normalize by intermediate nodes?** Accounts for tree structure differences between groups

## References

For detailed explanations, see:
- `Explanation_Site_474.txt` - Step-by-step single-site analysis
- `Explanation_Site_Pair_474_476.txt` - Step-by-step paired-site analysis

## Author

Rohith Rao Vujjini

