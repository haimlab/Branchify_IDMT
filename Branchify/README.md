# Branchify - Phylogenetic Tree Branching Analysis

## Overview

Branchify is a tool for analyzing phylogenetic trees by grouping sequences based on branch length thresholds. It computes branches bottom-up, creating groups of sub-trees where the distance from root to the furthest node is no more than a specified threshold.

## Prerequisites

- Python 3.x
- Required Python packages:
  - `Bio` (BioPython)
  - `re` (built-in)

Install BioPython if needed:
```bash
pip install biopython
```

## Step 1: Prepare Newick Files Using Galaxy Workflow

**⚠️ IMPORTANT: Before running the Branchify code, you MUST first convert your newick files to the correct format using the Galaxy workflow.**

### Galaxy Workflow Setup

1. **Locate the Galaxy Workflow file:**
   - The workflow file is located in this folder: `Galaxy-Workflow-imported__Convert_Newick_for_branchify.ga`

2. **Import the workflow into Galaxy:**
   - Open your Galaxy instance
   - Go to "Workflow" → "Import"
   - Upload the `Galaxy-Workflow-imported__Convert_Newick_for_branchify.ga` file
   - The workflow will be imported and ready to use

3. **Run the workflow:**
   - Upload your original newick file (.nwk) to Galaxy
   - Run the imported workflow on your newick file
   - Download the converted newick file

4. **Verify the format:**
   - The converted file should be in the format required by Branchify
   - Example converted files can be found in the `Inputs/` folder:
     - `B_Branchify_Rooted.nwk`
     - `AE_Branchify_Rooted.nwk`
     - `C_Branchify_Rooted.nwk`
     - `D_Branchify_Rooted.nwk`

**Note: The Branchify code will only work correctly with newick files that have been converted using this Galaxy workflow. Using unconverted files may result in errors or incorrect results.**

## Step 2: Configure and Run Branchify

### Configuration

Open `branchify.py` and modify the configuration section at the top of the file:

```python
# --- CONFIGURATION ---
# Set your inputs here:
in_file_name = "path/to/your/converted_file.nwk"  # Path to input newick file
threshold = 0.2  # Threshold value (or None to use DEFAULT_THRESHOLD)
out_file_name = "output.txt"  # Output file name (or None to print to stdout)
```

### Parameters

- **`in_file_name`**: Path to your converted newick file (must be in the format from the Galaxy workflow)
- **`threshold`**: Branch length threshold value. Sequences within this distance from the root will be grouped together. 
  - Default: `0.004` (if set to `None`)
  - Common values: `0.2`, `0.3`, `0.4` (see example outputs in `Outputs/` folder)
- **`out_file_name`**: Name of the output file where results will be saved

### Running the Script

Simply run the Python script:

```bash
python branchify.py
```

The script will:
1. Load the newick tree file
2. Traverse the tree and group sequences based on the threshold
3. Sort groups by size (largest first)
4. Save results to the specified output file

## Output Format

The output file contains grouped sequences in the following format:

```
Group_0_150:
sequence_id_1
sequence_id_2
sequence_id_3
...

Group_1_85:
sequence_id_4
sequence_id_5
...

Group_2_42:
...
```

Where:
- `Group_X_Y`: X is the group number (0-indexed), Y is the number of sequences in that group
- Each group is followed by the list of sequence IDs/accession numbers in that group
- Groups are separated by blank lines
- Groups are sorted by size (largest first)

## Example Files

- **Input examples**: See `Inputs/` folder for example converted newick files
- **Output examples**: See `Outputs/` folder for example results with different thresholds

## How It Works

The Branchify algorithm:

1. **Loads the phylogenetic tree** from the newick file
2. **Traverses the tree bottom-up**, starting from leaf nodes
3. **Groups sequences** where the cumulative branch length from root to furthest node is ≤ threshold
4. **Extracts accession numbers** from node names using pattern matching
5. **Sorts groups** by size (largest groups first)
6. **Outputs results** to a text file

## Troubleshooting

### Common Issues

1. **"No such file or directory" error:**
   - Check that `in_file_name` path is correct
   - Ensure the file exists and is accessible

2. **"Invalid newick format" error:**
   - Make sure you've converted your newick file using the Galaxy workflow first
   - Verify the file is a valid newick format

3. **Empty or unexpected results:**
   - Try adjusting the threshold value (higher threshold = larger groups)
   - Verify your newick file was properly converted by the Galaxy workflow

4. **Accession extraction issues:**
   - The code uses regex patterns to extract accession numbers from node names
   - If your node names don't match the pattern, they will be used as-is

## Author

Rohith Rao Vujjini

