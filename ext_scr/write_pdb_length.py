#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
@Require ChimeraX, Inside ChimeraX run:
runscript write_pdb_length.py input_dir minAA maxAA
Example: runscript write_pdb_length.py /path/to/pdbs 30 500
If you run without the GUI, then type this
chimerax --nogui --offscreen --cmd "runscript write_pdb_length.py /path/to/pdbs 30 500" --exit 

"""
from chimerax.core.commands import run
import os.path
import sys, os
import csv
import glob

# Get command line arguments
if len(sys.argv) != 4:
    print("Usage: runscript write_pdb_length.py input_dir minAA maxAA")
    print("Example: runscript write_pdb_length.py /path/to/pdbs 30 500")
    sys.exit(1)

input_dir = sys.argv[1]
minAA = int(sys.argv[2])
maxAA = int(sys.argv[3])

# Check if input directory exists
if not os.path.exists(input_dir):
    print(f"Error: Input directory '{input_dir}' does not exist.")
    sys.exit(1)

# Initialize lists to store results
pdb_files = []
num_residues = []

# Find all PDB files in the input directory
pdb_pattern = os.path.join(input_dir, "*.pdb")
pdb_file_list = glob.glob(pdb_pattern)

if not pdb_file_list:
    print(f"No PDB files found in directory: {input_dir}")
    sys.exit(1)

print(f"Found {len(pdb_file_list)} PDB files to process...")
print(f"Filtering for proteins with {minAA}-{maxAA} residues...")

# Process each PDB file
for pdb_file in pdb_file_list:
    try:
        print(f"Processing: {os.path.basename(pdb_file)}")
        
        # Open the PDB file in ChimeraX
        model = run(session, 'open %s' % pdb_file)[0]
        
        # Get the number of residues
        residue_count = model.num_residues
        
        # Store the results
        pdb_files.append(os.path.basename(pdb_file))
        num_residues.append(residue_count)
        
        # Close the model to free memory
        run(session, 'close #%s' % model.id_string)
        
        print(f"  - Residues: {residue_count}")
        
    except Exception as e:
        print(f"Error processing {pdb_file}: {str(e)}")
        # Still add the file to the list with 0 residues or None
        pdb_files.append(os.path.basename(pdb_file))
        num_residues.append(0)

# Results table (plain Python, so no pandas is needed inside ChimeraX)
rows = list(zip(pdb_files, num_residues))

def write_table(path, table):
    with open(path, 'w', newline='') as fh:
        writer = csv.writer(fh)
        writer.writerow(['pdb_file', 'num_residues'])
        writer.writerows(table)

# Write to CSV file in current directory
output_csv = 'pdb_residue_counts.csv'
write_table(output_csv, rows)

# Filter proteins within the specified range
print(f"\nFiltering data...")
print(f"Total files before filtering: {len(rows)}")
print(f"Range: {minAA} to {maxAA} residues")

# Debug: show some examples
print("\nSample data:")
for name, count in rows[:5]:
    print(f"  {name}: {count} residues")

filtered = [(name, count) for name, count in rows if minAA <= count <= maxAA]

print(f"Files after filtering: {len(filtered)}")

# Create a simple list file with filtered PDB names
filtered_list_file = f'pdb_list_{minAA}_{maxAA}AA.txt'
with open(filtered_list_file, 'w') as f:
    for name, _ in filtered:
        f.write(f"{name}\n")

# Also create a CSV with only filtered results
filtered_csv = f'pdb_filtered_{minAA}_{maxAA}AA.csv'
write_table(filtered_csv, filtered)

print(f"\nResults written to: {output_csv}")
print(f"Filtered CSV written to: {filtered_csv}")
print(f"Filtered list written to: {filtered_list_file}")
print(f"Processed {len(pdb_files)} files total.")
print(f"Found {len(filtered)} files with {minAA}-{maxAA} residues.")

# Display summary statistics
counts = [count for _, count in rows]
print(f"\nSummary:")
print(f"  - Total files processed: {len(pdb_files)}")
print(f"  - Files in range ({minAA}-{maxAA} AA): {len(filtered)}")
print(f"  - Average residues (all): {sum(counts) / len(counts):.1f}")
print(f"  - Average residues (filtered): {sum(c for _, c in filtered) / len(filtered):.1f}" if len(filtered) > 0 else "  - No files in specified range")
print(f"  - Min residues: {min(counts)}")
print(f"  - Max residues: {max(counts)}")
