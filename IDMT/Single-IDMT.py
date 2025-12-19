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
total_sites = 856

# --- LOAD CON REFERENCE ---
reference_seq = SeqIO.to_dict(SeqIO.parse(con_ref_file, "fasta"))["CON_B"].seq

# --- STORAGE ---
indep_store = defaultdict(lambda: defaultdict(str))
reversal_store = defaultdict(lambda: defaultdict(str))
summary_rows = []

# --- TRAVERSAL FUNCTION ---
def get_amino_acid(sequences, node_name, position):
    return sequences[node_name].seq[position]

def traverse_and_count(node, sequences, position, parent_aa, aa_lineage_stack, mutation_data, per_aa_counts):
    current_name = node.name
    if current_name in sequences:
        current_aa = get_amino_acid(sequences, current_name, position)
    else:
        current_aa = parent_aa

    mutation_data['total_mutations'] += 1

    is_independent = current_aa != parent_aa
    is_reversal = is_independent and current_aa in aa_lineage_stack[:-1]

    if is_independent:
        mutation_data['independent_mutations'] += 1
        if current_aa in per_aa_counts:
            per_aa_counts[current_aa]['independent_mutations'] += 1

    if is_reversal:
        mutation_data['reversals'] += 1
        if current_aa in per_aa_counts:
            per_aa_counts[current_aa]['reversals'] += 1

    new_stack = aa_lineage_stack + [current_aa]

    for child in node.clades:
        traverse_and_count(child, sequences, position, current_aa, new_stack, mutation_data, per_aa_counts)

# --- LOOP OVER ALL .nwk AND .fasta PAIRS ---
# Get all .nwk files from nwk_folder
nwk_files = [f for f in os.listdir(nwk_folder) if f.endswith(".nwk")]

if not nwk_files:
    print(f"[ERROR] No .nwk files found in {nwk_folder}")
    exit(1)

print(f"[INFO] Found {len(nwk_files)} .nwk files in {nwk_folder}")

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

    for site_index in range(total_sites):
        site_aas = [seq.seq[site_index] for seq in sequences.values()]
        mode_aa = Counter(site_aas).most_common(1)[0][0]
        reference_aa = reference_seq[site_index]

        if mode_aa != reference_aa:
            for aa in Amino_acid_list:
                indep_store[(site_index + 1, aa)][prefix] = '-'
                reversal_store[(site_index + 1, aa)][prefix] = '-'
            continue

        root_aa = get_amino_acid(sequences, root_name, site_index)
        mutation_data = defaultdict(int)
        mutation_data['independent_mutations'] = 0
        mutation_data['reversals'] = 0
        mutation_data['total_mutations'] = 0
        per_aa_counts = {aa: {'independent_mutations': 0, 'reversals': 0} for aa in Amino_acid_list}

        for child in tree.root.clades:
            traverse_and_count(child, sequences, site_index, root_aa, [root_aa], mutation_data, per_aa_counts)

        for aa in Amino_acid_list:
            ind_freq = per_aa_counts[aa]['independent_mutations'] / intermediate_nodes if intermediate_nodes > 0 else 0.0
            rev_freq = per_aa_counts[aa]['reversals'] / intermediate_nodes if intermediate_nodes > 0 else 0.0
            indep_store[(site_index + 1, aa)][prefix] = ind_freq
            reversal_store[(site_index + 1, aa)][prefix] = rev_freq

# --- BUILD DATAFRAMES ---

# Independent mutation frequency
indep_rows = []
for (site, aa), freq_dict in indep_store.items():
    row = {'Site': site, 'Amino Acid': aa}
    row.update(freq_dict)
    values = [v for k, v in freq_dict.items() if v != '-']
    values = list(map(float, values))
    row['Mean'] = np.mean(values) if values else '-'
    row['Geometric Mean'] = gmean(values) if values and all(v > 0 for v in values) else '-'
    indep_rows.append(row)
indep_df = pd.DataFrame(indep_rows)

# Reversal mutation frequency
reversal_rows = []
for (site, aa), freq_dict in reversal_store.items():
    row = {'Site': site, 'Amino Acid': aa}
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
output_file = "CladeB_Mutation_Ratio.xlsx"
with pd.ExcelWriter(output_file, engine='openpyxl') as writer:
    indep_df.to_excel(writer, sheet_name='Independent_Mutations', index=False)
    summary_df.to_excel(writer, sheet_name='Summary', index=False)

print(f"\n✅ Completed analysis. Excel saved as: {output_file}")
