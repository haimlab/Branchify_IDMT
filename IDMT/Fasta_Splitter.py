import os

# ========== CONFIGURATION - USER CAN CHANGE THESE ==========
INPUT_TXT_FILE = "Input files/B_0.4.txt"
INPUT_FASTA_FILE = "Input files/CladeB_AminoAcid(HXBC2).fasta"
CON_SEQUENCE_FILE = "Input files/Con_amino_B_lin.fa"
OUTPUT_FOLDER = "Grouped Fasta"
MIN_SEQUENCE_LIMIT = 30  # Minimum number of sequences required in a group
# ===========================================================

def read_con_sequence(con_file):
    """Read the consensus sequence from the con file."""
    with open(con_file, 'r') as f:
        lines = f.readlines()
        # Find the header line (starts with >)
        header = None
        sequence = []
        for line in lines:
            line = line.strip()
            if line.startswith('>'):
                header = line
            elif line:
                sequence.append(line)
        return header, ''.join(sequence)

def parse_groups_from_txt(txt_file, min_limit):
    """Parse groups from the txt file and filter by minimum limit."""
    groups = {}
    current_group = None
    current_accessions = []
    
    with open(txt_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                # Empty line - save current group if it exists and meets criteria
                if current_group and len(current_accessions) >= min_limit:
                    groups[current_group] = current_accessions
                current_group = None
                current_accessions = []
            elif line.endswith(':'):
                # This is a group header (e.g., "Group_0_241:")
                # Save previous group if it exists and meets criteria
                if current_group and len(current_accessions) >= min_limit:
                    groups[current_group] = current_accessions
                # Start new group
                current_group = line.rstrip(':')
                current_accessions = []
            else:
                # This is an accession number
                if current_group:
                    current_accessions.append(line)
    
    # Don't forget the last group (in case file doesn't end with empty line)
    if current_group and len(current_accessions) >= min_limit:
        groups[current_group] = current_accessions
    
    return groups

def read_fasta_sequences(fasta_file):
    """Read all sequences from the fasta file into a dictionary."""
    sequences = {}
    current_header = None
    current_sequence = []
    
    with open(fasta_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                # Save previous sequence if exists
                if current_header:
                    sequences[current_header] = ''.join(current_sequence)
                # Start new sequence
                current_header = line[1:]  # Remove '>' character
                current_sequence = []
            elif line:
                current_sequence.append(line)
        
        # Don't forget the last sequence
        if current_header:
            sequences[current_header] = ''.join(current_sequence)
    
    return sequences

def write_group_fasta(group_name, accessions, sequences_dict, con_header, con_sequence, output_folder):
    """Write a fasta file for a group with con sequence at the top."""
    output_file = os.path.join(output_folder, f"{group_name}.fasta")
    
    with open(output_file, 'w') as f:
        # Write con sequence first (using con_b as header name)
        f.write(">CON_B\n")
        f.write(f"{con_sequence}\n")
        
        # Write sequences for each accession in the group
        for accession in accessions:
            if accession in sequences_dict:
                f.write(f">{accession}\n")
                seq = sequences_dict[accession]
                f.write(f"{seq}\n")
            else:
                print(f"Warning: Accession {accession} not found in fasta file for {group_name}")

def main():
    print("Starting Fasta Slitter...")
    print(f"Input TXT file: {INPUT_TXT_FILE}")
    print(f"Input FASTA file: {INPUT_FASTA_FILE}")
    print(f"Con sequence file: {CON_SEQUENCE_FILE}")
    print(f"Minimum sequence limit: {MIN_SEQUENCE_LIMIT}")
    print()
    
    # Read con sequence
    print("Reading consensus sequence...")
    con_header, con_sequence = read_con_sequence(CON_SEQUENCE_FILE)
    print(f"Con sequence header: {con_header}")
    print(f"Con sequence length: {len(con_sequence)}")
    print()
    
    # Parse groups from txt file
    print("Parsing groups from txt file...")
    groups = parse_groups_from_txt(INPUT_TXT_FILE, MIN_SEQUENCE_LIMIT)
    print(f"Found {len(groups)} groups with at least {MIN_SEQUENCE_LIMIT} sequences")
    for group_name, accessions in groups.items():
        print(f"  {group_name}: {len(accessions)} sequences")
    print()
    
    # Read all sequences from fasta file
    print("Reading sequences from fasta file...")
    sequences_dict = read_fasta_sequences(INPUT_FASTA_FILE)
    print(f"Loaded {len(sequences_dict)} sequences from fasta file")
    print()
    
    # Create output folder
    if not os.path.exists(OUTPUT_FOLDER):
        os.makedirs(OUTPUT_FOLDER)
        print(f"Created output folder: {OUTPUT_FOLDER}")
    else:
        print(f"Output folder already exists: {OUTPUT_FOLDER}")
    print()
    
    # Write group fasta files
    print("Writing group fasta files...")
    for group_name, accessions in groups.items():
        print(f"Writing {group_name}.fasta...")
        write_group_fasta(group_name, accessions, sequences_dict, con_header, con_sequence, OUTPUT_FOLDER)
    
    print()
    print("Done! All group fasta files have been created.")

if __name__ == "__main__":
    main()

