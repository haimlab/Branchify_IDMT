# Branchify + IDMT: Complete Phylogenetic Analysis Workflow

## Overview

This repository contains a two-stage phylogenetic analysis pipeline:
1. **Branchify**: Groups sequences based on phylogenetic tree branch lengths
2. **IDMT**: Analyzes mutation patterns within those groups

The workflow starts with Branchify to create phylogenetic groups, then uses those groups for detailed mutation analysis with IDMT.

## Complete Workflow

```
┌─────────────────────────────────────────────────────────────────┐
│                    STAGE 1: BRANCHIFY                           │
└─────────────────────────────────────────────────────────────────┘

1. Prepare Newick Files (Galaxy Workflow)
   ↓
2. Run Branchify Analysis
   ↓
3. Output: Group Files (.txt)
   ↓
   Each group contains accessions clustered by branch length

┌─────────────────────────────────────────────────────────────────┐
│                    STAGE 2: IDMT                                │
└─────────────────────────────────────────────────────────────────┘

4. Split Sequences into Groups (Fasta_Splitter.py)
   ↓
5. Create Phylogenetic Trees for Each Group
   ↓
6. Run IDMT Analysis (Single or Paired)
   ↓
7. Output: Excel Files with Mutation Frequencies
```

## Quick Start Guide

### Prerequisites

Install all required packages:
```bash
pip install biopython pandas numpy scipy
```

### Stage 1: Branchify Analysis

**Goal**: Create phylogenetic groups based on branch length thresholds.

1. **Prepare Newick Files**
   - Use the Galaxy workflow: `Branchify/Galaxy-Workflow-imported__Convert_Newick_for_branchify.ga`
   - Convert your original newick files to the required format
   - See `Branchify/README.md` for detailed instructions

2. **Configure Branchify**
   - Edit `Branchify/branchify.py`:
     ```python
     in_file_name = "path/to/your/converted_file.nwk"
     threshold = 0.2  # Adjust based on your needs
     out_file_name = "output.txt"
     ```

3. **Run Branchify**
   ```bash
   cd Branchify
   python branchify.py
   ```

4. **Output**
   - Creates a `.txt` file with groups like:
     ```
     Group_0_241:
     MG571981
     MG196922
     ...
     
     Group_1_226:
     ...
     ```
   - Each group contains accessions clustered by phylogenetic similarity

**Important**: Branchify output is required before proceeding to IDMT analysis.

### Stage 2: IDMT Analysis

**Goal**: Analyze mutation patterns within Branchify groups.

#### Step 1: Prepare Group Files

1. **Copy Branchify Output**
   - Copy your Branchify output file (e.g., `B_0.4.txt`) to `IDMT/Input files/`

2. **Prepare Sequence Files**
   - Ensure you have:
     - Full sequence FASTA file: `IDMT/Input files/CladeB_AminoAcid(HXBC2).fasta`
     - Consensus reference: `IDMT/Input files/Con_amino_B_lin.fa`

#### Step 2: Split Sequences into Groups

1. **Configure Fasta_Splitter**
   - Edit `IDMT/Fasta_Splitter.py`:
     ```python
     INPUT_TXT_FILE = "Input files/B_0.4.txt"  # Your Branchify output
     INPUT_FASTA_FILE = "Input files/CladeB_AminoAcid(HXBC2).fasta"
     CON_SEQUENCE_FILE = "Input files/Con_amino_B_lin.fa"
     MIN_SEQUENCE_LIMIT = 30  # Minimum sequences per group
     ```

2. **Run Fasta_Splitter**
   ```bash
   cd IDMT
   python Fasta_Splitter.py
   ```

3. **Output**
   - Creates `Grouped Fasta/` folder with files:
     - `Group_0_241.fasta`
     - `Group_1_226.fasta`
     - etc.
   - Each file contains sequences for that group + CON_B reference

#### Step 3: Create Phylogenetic Trees

For each group FASTA file, create a corresponding Newick tree:

1. **Use phylogenetic tree software** (RAxML, IQ-TREE, FastTree, etc.)
2. **Create trees** for each group FASTA file
3. **Save trees** in `IDMT/Grouped nwk/` folder:
   - `Group_0_241.nwk`
   - `Group_1_226.nwk`
   - etc.
4. **Ensure trees are rooted** with `CON_B` as root

#### Step 4: Run IDMT Analysis

Choose one of two analysis types:

**Option A: Single-Site Analysis**

Analyzes each amino acid position individually.

1. **Configure Single-IDMT.py**
   ```python
   fasta_folder = "Grouped Fasta"
   nwk_folder = "Grouped nwk"
   con_ref_file = "Input files/Con_amino_B_lin.fa"
   root_name = "CON_B"
   total_sites = 856
   ```

2. **Run**
   ```bash
   python Single-IDMT.py
   ```

3. **Output**: `CladeB_Mutation_Ratio.xlsx`
   - Independent mutation frequencies per site per amino acid
   - Summary statistics per group

**Option B: Paired-Site Analysis**

Analyzes two sites together (e.g., sites 474-476).

1. **Configure Paired-IDMT.py**
   ```python
   fasta_folder = "Grouped Fasta"
   nwk_folder = "Grouped nwk"
   con_ref_file = "Input files/Con_amino_B_lin.fa"
   root_name = "CON_B"
   site1 = 474
   site2 = 476
   ```

2. **Run**
   ```bash
   python Paired-IDMT.py
   ```

3. **Output**: `Combo_IDMT_474_476.xlsx`
   - Independent mutation frequencies per amino acid pair
   - Reversal frequencies per pair
   - Summary statistics per group

## Workflow Summary

| Stage | Tool | Input | Output | Purpose |
|-------|------|-------|--------|---------|
| **1. Prepare** | Galaxy Workflow | Original .nwk | Converted .nwk | Format conversion |
| **2. Group** | Branchify | Converted .nwk | Groups .txt | Create phylogenetic groups |
| **3. Split** | Fasta_Splitter | Groups .txt + FASTA | Grouped FASTA files | Separate sequences by group |
| **4. Tree** | Tree Software | Grouped FASTA | Grouped .nwk | Build trees per group |
| **5. Analyze** | IDMT | Grouped .nwk + FASTA | Excel results | Calculate mutation frequencies |

## Why This Two-Stage Approach?

### Branchify Stage
- **Groups sequences** by phylogenetic similarity
- **Reduces complexity** by analyzing smaller, related groups
- **Identifies clusters** based on evolutionary distance
- **Creates manageable datasets** for detailed analysis

### IDMT Stage
- **Analyzes mutations** within each group
- **Tracks evolutionary patterns** at specific sites
- **Compares groups** to identify common vs. group-specific mutations
- **Provides quantitative metrics** (frequencies, means, geometric means)

## Key Concepts

### Branchify Groups
- Sequences clustered by branch length threshold
- Smaller threshold = more groups, larger groups = fewer groups
- Groups represent evolutionary clusters

### IDMT Analysis
- **Independent mutations**: Amino acid changes from parent to child
- **Reversals**: Mutations returning to previously seen amino acids
- **Frequencies**: Normalized by intermediate nodes in tree
- **Mode vs Reference**: Only analyzes sites where dataset consensus matches reference

## Directory Structure

```
Branchify B + IDMT/
├── README.md                    # This file (overall workflow)
├── Branchify/                   # Stage 1: Grouping
│   ├── README.md               # Branchify documentation
│   ├── branchify.py            # Main Branchify script
│   ├── Galaxy-Workflow-...     # Galaxy workflow file
│   ├── Inputs/                 # Input newick files
│   └── Outputs/                # Branchify output (.txt files)
│
└── IDMT/                       # Stage 2: Mutation Analysis
    ├── README.md               # IDMT documentation
    ├── Fasta_Splitter.py      # Creates grouped FASTA files
    ├── Single-IDMT.py          # Single-site analysis
    ├── Paired-IDMT.py          # Paired-site analysis
    ├── Input files/            # Input data (FASTA, reference, Branchify output)
    ├── Grouped Fasta/          # Output from Fasta_Splitter
    └── Grouped nwk/            # Phylogenetic trees (user-created)
```

## Common Workflow Example

### Example: Analyze Sites 474-476 for Clade B

1. **Branchify**:
   ```bash
   cd Branchify
   # Edit branchify.py: in_file_name = "Inputs/B_Branchify_Rooted.nwk", threshold = 0.4
   python branchify.py
   # Output: Outputs/B_0.4.txt
   ```

2. **Copy Branchify Output**:
   ```bash
   cp Branchify/Outputs/B_0.4.txt IDMT/Input\ files/
   ```

3. **Split Sequences**:
   ```bash
   cd IDMT
   # Edit Fasta_Splitter.py: INPUT_TXT_FILE = "Input files/B_0.4.txt"
   python Fasta_Splitter.py
   # Output: Grouped Fasta/Group_*.fasta
   ```

4. **Create Trees** (using your preferred tree software):
   - Create trees for each `Group_*.fasta` file
   - Save as `Grouped nwk/Group_*.nwk`
   - Root with CON_B

5. **Run Paired-IDMT**:
   ```bash
   # Edit Paired-IDMT.py: site1 = 474, site2 = 476
   python Paired-IDMT.py
   # Output: Combo_IDMT_474_476.xlsx
   ```

## Important Notes

1. **Order Matters**: Always run Branchify first, then IDMT
2. **File Matching**: Group FASTA and NWK files must have matching names
3. **Root Sequence**: All trees must be rooted with CON_B
4. **Threshold Selection**: Branchify threshold affects group sizes and IDMT results
5. **Minimum Group Size**: Groups with too few sequences may be filtered out

## Troubleshooting

### Branchify Issues
- See `Branchify/README.md` for Branchify-specific troubleshooting
- Common: Newick format issues → Use Galaxy workflow first

### IDMT Issues
- See `IDMT/README.md` for IDMT-specific troubleshooting
- Common: Missing trees → Create trees for each group FASTA file
- Common: CON_B not found → Check reference file format

### Workflow Issues
- **Groups don't match**: Ensure Branchify output matches Fasta_Splitter input
- **Missing sequences**: Some accessions may not be in FASTA file (warnings are OK)
- **Tree errors**: Verify trees are properly rooted and formatted

## Next Steps

After completing the analysis:

1. **Review Excel outputs** for mutation frequencies
2. **Compare groups** using Mean and Geometric Mean columns
3. **Identify patterns** in independent mutations vs. reversals
4. **For paired analysis**: Look for covariation between sites

## Additional Resources

- **Branchify Details**: See `Branchify/README.md`
- **IDMT Details**: See `IDMT/README.md`
- **Single-Site Explanation**: See `IDMT/Explanation_Site_474.txt`
- **Paired-Site Explanation**: See `IDMT/Explanation_Site_Pair_474_476.txt`

## Author

Rohith Rao Vujjini

---

**Remember**: This is a two-stage process. Complete Branchify analysis first to create groups, then use those groups for IDMT mutation analysis.

