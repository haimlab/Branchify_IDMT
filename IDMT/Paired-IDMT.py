import os
from Bio import Phylo, SeqIO
from collections import defaultdict, Counter
import pandas as pd
from scipy.stats import gmean
import numpy as np

# --- CONFIGURATION ---
fasta_folder = "Grouped Fasta"  # Folder containing .fasta files
nwk_folder = "Grouped nwk"      # Folder containing .nwk files
con_ref_file = "Input files/Con_amino_B_lin.fa"  # Reference sequence file
root_name = "CON_B"  # Name of the root sequence in the fasta files
Amino_acid_list = ["A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y"]

# Site pair to analyze (user-configurable)
site1 = 474  # First site (1-based)
site2 = 476  # Second site (1-based)
# ===========================================================

# --- LOAD CON REFERENCE ---
reference_seq = SeqIO.to_dict(SeqIO.parse(con_ref_file, "fasta"))["CON_B"].seq

# Convert to 0-based indices
site1_index = site1 - 1
site2_index = site2 - 1

# --- STORAGE ---
indep_store = defaultdict(lambda: defaultdict(str))
reversal_store = defaultdict(lambda: defaultdict(str))
summary_rows = []

# --- TRAVERSAL FUNCTION ---
def get_amino_acid_pair(sequences, node_name, site1_idx, site2_idx):
    """Get the amino acid pair (AA1, AA2) for a node at the two sites."""
    if node_name in sequences:
        aa1 = sequences[node_name].seq[site1_idx]
        aa2 = sequences[node_name].seq[site2_idx]
        return (aa1, aa2)
    return None

def traverse_and_count_pair(node, sequences, site1_idx, site2_idx, parent_pair, pair_lineage_stack, mutation_data, per_pair_counts):
    """Traverse tree and count mutations for amino acid pairs."""
    current_name = node.name
    current_pair = get_amino_acid_pair(sequences, current_name, site1_idx, site2_idx)
    
    # If node doesn't have sequence, use parent's pair
    if current_pair is None:
        current_pair = parent_pair

    mutation_data['total_mutations'] += 1

    # Check if pair is different from parent (independent mutation)
    is_independent = current_pair != parent_pair
    
    # Check if this pair was seen earlier in lineage (reversal)
    is_reversal = is_independent and current_pair in pair_lineage_stack[:-1]

    if is_independent:
        mutation_data['independent_mutations'] += 1
        # Store as string "AA1-AA2" for dictionary key
        pair_key = f"{current_pair[0]}-{current_pair[1]}"
        if pair_key in per_pair_counts:
            per_pair_counts[pair_key]['independent_mutations'] += 1

    if is_reversal:
        mutation_data['reversals'] += 1
        pair_key = f"{current_pair[0]}-{current_pair[1]}"
        if pair_key in per_pair_counts:
            per_pair_counts[pair_key]['reversals'] += 1

    # Update lineage stack
    new_stack = pair_lineage_stack + [current_pair]

    # Continue to children
    for child in node.clades:
        traverse_and_count_pair(child, sequences, site1_idx, site2_idx, current_pair, new_stack, mutation_data, per_pair_counts)

# --- LOOP OVER ALL .nwk AND .fasta PAIRS ---
# Get all .nwk files from nwk_folder
nwk_files = [f for f in os.listdir(nwk_folder) if f.endswith(".nwk")]

if not nwk_files:
    print(f"[ERROR] No .nwk files found in {nwk_folder}")
    exit(1)

print(f"[INFO] Found {len(nwk_files)} .nwk files in {nwk_folder}")
print(f"[INFO] Analyzing site pair: {site1} and {site2}")

for nwk_filename in nwk_files:
    # Extract prefix (filename without .nwk extension)
    prefix = nwk_filename.replace(".nwk", "")
    
    # Construct file paths
    nwk_file = os.path.join(nwk_folder, f"{prefix}.nwk")
    fasta_file = os.path.join(fasta_folder, f"{prefix}.fasta")
    
    # Check if both files exist
    if not os.path.exists(nwk_file):
        print(f"[WARN] NWK file not found: {nwk_file}, skipping.")
        continue
    
    if not os.path.exists(fasta_file):
        print(f"[WARN] FASTA file not found: {fasta_file}, skipping.")
        continue

    print(f"\n[INFO] Processing file pair: {prefix}.nwk + {prefix}.fasta")

    # Load tree and sequences
    tree = Phylo.read(nwk_file, "newick")
    sequences = SeqIO.to_dict(SeqIO.parse(fasta_file, "fasta"))

    # Count nodes (only once per file)
    total_nodes = sum(1 for _ in tree.find_clades())
    leaf_nodes = len(tree.get_terminals())
    intermediate_nodes = total_nodes - leaf_nodes - 1
    summary_rows.append({
        'File': prefix,
        'Total Nodes': total_nodes,
        'Leaf Nodes': leaf_nodes,
        'Intermediate Nodes': intermediate_nodes
    })

    # Get all amino acid pairs at the two sites
    site_pairs = []
    for seq in sequences.values():
        aa1 = seq.seq[site1_index]
        aa2 = seq.seq[site2_index]
        site_pairs.append((aa1, aa2))
    
    # Find mode (most common) pair
    mode_pair = Counter(site_pairs).most_common(1)[0][0]
    reference_pair = (reference_seq[site1_index], reference_seq[site2_index])

    print(f"  Site {site1} reference: {reference_pair[0]}, Site {site2} reference: {reference_pair[1]}")
    print(f"  Mode pair: ({mode_pair[0]}, {mode_pair[1]})")

    # Check if mode pair matches reference pair
    if mode_pair != reference_pair:
        print(f"  Mode pair ({mode_pair[0]}-{mode_pair[1]}) ≠ Reference pair ({reference_pair[0]}-{reference_pair[1]})")
        print(f"  → Skipping this file for site pair {site1}-{site2}")
        # Mark all possible pairs as '-'
        for aa1 in Amino_acid_list:
            for aa2 in Amino_acid_list:
                pair_key = f"{aa1}-{aa2}"
                indep_store[(f"{site1}-{site2}", aa1, aa2)][prefix] = '-'
                reversal_store[(f"{site1}-{site2}", aa1, aa2)][prefix] = '-'
        continue

    print(f"  ✅ Mode pair matches reference - analyzing...")

    # Get root pair (CON_B at both sites)
    root_pair = get_amino_acid_pair(sequences, root_name, site1_index, site2_index)
    
    # Initialize counters
    mutation_data = defaultdict(int)
    mutation_data['independent_mutations'] = 0
    mutation_data['reversals'] = 0
    mutation_data['total_mutations'] = 0
    
    # Initialize per-pair counts (for all possible AA1-AA2 combinations)
    per_pair_counts = {}
    for aa1 in Amino_acid_list:
        for aa2 in Amino_acid_list:
            pair_key = f"{aa1}-{aa2}"
            per_pair_counts[pair_key] = {'independent_mutations': 0, 'reversals': 0}

    # Traverse tree from root
    for child in tree.root.clades:
        traverse_and_count_pair(child, sequences, site1_index, site2_index, root_pair, [root_pair], mutation_data, per_pair_counts)

    # Calculate frequencies for each pair
    for aa1 in Amino_acid_list:
        for aa2 in Amino_acid_list:
            pair_key = f"{aa1}-{aa2}"
            ind_count = per_pair_counts[pair_key]['independent_mutations']
            rev_count = per_pair_counts[pair_key]['reversals']
            
            ind_freq = ind_count / intermediate_nodes if intermediate_nodes > 0 else 0.0
            rev_freq = rev_count / intermediate_nodes if intermediate_nodes > 0 else 0.0
            
            indep_store[(f"{site1}-{site2}", aa1, aa2)][prefix] = ind_freq
            reversal_store[(f"{site1}-{site2}", aa1, aa2)][prefix] = rev_freq

# --- BUILD DATAFRAMES ---

# Independent mutation frequency
indep_rows = []
for (site_pair, aa1, aa2), freq_dict in indep_store.items():
    row = {
        'Site': site_pair,
        f'{site1} Amino Acid': aa1,
        f'{site2} Amino Acid': aa2
    }
    row.update(freq_dict)
    values = [v for k, v in freq_dict.items() if v != '-']
    values = list(map(float, values))
    row['Mean'] = np.mean(values) if values else '-'
    row['Geometric Mean'] = gmean(values) if values and all(v > 0 for v in values) else '-'
    indep_rows.append(row)
indep_df = pd.DataFrame(indep_rows)

# Reversal mutation frequency
reversal_rows = []
for (site_pair, aa1, aa2), freq_dict in reversal_store.items():
    row = {
        'Site': site_pair,
        f'{site1} Amino Acid': aa1,
        f'{site2} Amino Acid': aa2
    }
    row.update(freq_dict)
    values = [v for k, v in freq_dict.items() if v != '-']
    values = list(map(float, values))
    row['Mean'] = np.mean(values) if values else '-'
    row['Geometric Mean'] = gmean(values) if values and all(v > 0 for v in values) else '-'
    reversal_rows.append(row)
reversal_df = pd.DataFrame(reversal_rows)

# Summary info per file
summary_df = pd.DataFrame(summary_rows)

# --- EXPORT TO EXCEL ---
output_file = f"Combo_IDMT_{site1}_{site2}.xlsx"
with pd.ExcelWriter(output_file, engine='openpyxl') as writer:
    indep_df.to_excel(writer, sheet_name='Independent_Mutations', index=False)
    reversal_df.to_excel(writer, sheet_name='Reversals', index=False)
    summary_df.to_excel(writer, sheet_name='Summary', index=False)

print(f"\n✅ Completed analysis. Excel saved as: {output_file}")
print(f"   Analyzed site pair: {site1} and {site2}")

