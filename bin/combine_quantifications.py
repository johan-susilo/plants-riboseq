#!/usr/bin/env python3
"""
Enhanced combine script for both featureCounts and Cufflinks outputs.

This script creates combined matrices for:
1. featureCounts raw counts (*_counts.txt)
2. Cufflinks FPKM values (*_genes.fpkm_tracking)

Usage:
  python3 combine_quantification.py --data-folder PATH --samplesheet SAMPLESHEET
"""
import argparse
import csv
import os
import sys
from glob import glob

def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--data-folder",
        default=".",
        help="Folder to search for quantification files (default: current directory)",
    )
    p.add_argument(
        "--samplesheet",
        required=True,
        help="CSV metadata file with a 'sample' column to define sample names and order",
    )
    p.add_argument(
        "--output-prefix",
        default="combined",
        help="Output prefix for combined files (default: combined)",
    )
    return p.parse_args()

def read_samplesheet(samplesheet_path):
    """Read samplesheet and extract sample names."""
    sample_names = []
    with open(samplesheet_path, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            sample_names.append(row['sample'])
    return sample_names

def find_quantification_files(data_folder):
    """Find featureCounts and Cufflinks files."""
    # Look for featureCounts files
    featurecounts_pattern = os.path.join(data_folder, "**", "*_counts.txt")
    featurecounts_files = glob(featurecounts_pattern, recursive=True)
    
    # Look for Cufflinks FPKM files
    cufflinks_pattern = os.path.join(data_folder, "**", "*_genes.fpkm_tracking")
    cufflinks_files = glob(cufflinks_pattern, recursive=True)
    
    return featurecounts_files, cufflinks_files

def extract_sample_name(filepath):
    """Extract sample name from file path."""
    basename = os.path.basename(filepath)
    # Remove common suffixes
    if basename.endswith('_counts.txt'):
        return basename.replace('_counts.txt', '')
    elif basename.endswith('_genes.fpkm_tracking'):
        return basename.replace('_genes.fpkm_tracking', '')
    else:
        return basename.split('.')[0]

def combine_featurecounts(files, sample_names, output_path):
    """Combine featureCounts files into a single matrix."""
    print(f"Combining {len(files)} featureCounts files...")
    
    # Read all files and combine
    all_data = {}
    for file_path in files:
        sample_name = extract_sample_name(file_path)
        if sample_name not in sample_names:
            print(f"Warning: Sample {sample_name} not found in samplesheet, skipping...")
            continue
            
        print(f"  Processing: {sample_name}")
        
        try:
            # Read featureCounts output (skip comment lines and blank lines)
            with open(file_path, 'r') as f:
                lines = [line.rstrip('\n') for line in f if line.strip() and not line.startswith('#')]

            # Parse as tab-delimited. Skip header line (starts with 'Geneid') and any malformed lines.
            data = []
            for line in lines:
                parts = line.split('\t')
                if len(parts) < 7:
                    # not a data line
                    continue
                # Skip header row if present
                if parts[0].strip().lower() == 'geneid':
                    continue
                gene_id = parts[0]
                # Safely parse count column (featureCounts: last column is sample count)
                count_str = parts[6].strip()
                try:
                    count = int(count_str)
                except ValueError:
                    # If the count column isn't an integer (e.g. header/sample name), skip this line
                    # or attempt to find a numeric column among later columns
                    parsed = False
                    for idx in range(6, len(parts)):
                        try:
                            count = int(parts[idx].strip())
                            parsed = True
                            break
                        except ValueError:
                            continue
                    if not parsed:
                        # give a helpful warning and skip
                        print(f"Warning: could not parse count for gene '{gene_id}' in {file_path}; skipping line")
                        continue
                data.append((gene_id, count))
            
            all_data[sample_name] = dict(data)
            
        except Exception as e:
            print(f"Error processing {file_path}: {e}")
            continue
    
    if not all_data:
        print("No featureCounts data found!")
        return
    
    # Get all genes
    all_genes = set()
    for sample_data in all_data.values():
        all_genes.update(sample_data.keys())
    all_genes = sorted(all_genes)
    
    # Create combined matrix
    with open(output_path, 'w') as f:
        # Write header
        header = ['gene_id'] + [s for s in sample_names if s in all_data]
        f.write('\t'.join(header) + '\n')
        
        # Write data
        for gene in all_genes:
            row = [gene]
            for sample in sample_names:
                if sample in all_data:
                    count = all_data[sample].get(gene, 0)
                    row.append(str(count))
            f.write('\t'.join(row) + '\n')
    
    print(f"featureCounts matrix written to: {output_path}")
    print(f"  Genes: {len(all_genes)}")
    print(f"  Samples: {len([s for s in sample_names if s in all_data])}")

def combine_cufflinks_fpkm(files, sample_names, output_path):
    """Combine Cufflinks FPKM files into a single matrix."""
    print(f"Combining {len(files)} Cufflinks FPKM files...")
    
    # Read all files and combine
    all_data = {}
    for file_path in files:
        sample_name = extract_sample_name(file_path)
        if sample_name not in sample_names:
            print(f"Warning: Sample {sample_name} not found in samplesheet, skipping...")
            continue
            
        print(f"  Processing: {sample_name}")
        
        try:
            # Read Cufflinks genes.fpkm_tracking file
            with open(file_path, 'r') as f:
                reader = csv.DictReader(f, delimiter='\t')
                sample_data = {}
                for row in reader:
                    gene_id = row['gene_id']
                    fpkm = float(row['FPKM'])
                    sample_data[gene_id] = fpkm
                all_data[sample_name] = sample_data
                
        except Exception as e:
            print(f"Error processing {file_path}: {e}")
            continue
    
    if not all_data:
        print("No Cufflinks FPKM data found!")
        return
    
    # Get all genes
    all_genes = set()
    for sample_data in all_data.values():
        all_genes.update(sample_data.keys())
    all_genes = sorted(all_genes)
    
    # Create combined matrix
    with open(output_path, 'w') as f:
        # Write header
        header = ['gene_id'] + [s for s in sample_names if s in all_data]
        f.write('\t'.join(header) + '\n')
        
        # Write data
        for gene in all_genes:
            row = [gene]
            for sample in sample_names:
                if sample in all_data:
                    fpkm = all_data[sample].get(gene, 0.0)
                    row.append(f"{fpkm:.6f}")
            f.write('\t'.join(row) + '\n')
    
    print(f"Cufflinks FPKM matrix written to: {output_path}")
    print(f"  Genes: {len(all_genes)}")
    print(f"  Samples: {len([s for s in sample_names if s in all_data])}")

def main():
    args = parse_args()
    
    # Read samplesheet
    print(f"Reading samplesheet: {args.samplesheet}")
    sample_names = read_samplesheet(args.samplesheet)
    print(f"Found {len(sample_names)} samples: {sample_names}")
    
    # Find quantification files
    print(f"Searching for quantification files in: {args.data_folder}")
    featurecounts_files, cufflinks_files = find_quantification_files(args.data_folder)
    
    print(f"Found {len(featurecounts_files)} featureCounts files")
    print(f"Found {len(cufflinks_files)} Cufflinks files")
    
    # Combine featureCounts
    if featurecounts_files:
        output_counts = f"{args.output_prefix}.HTseq_report"
        combine_featurecounts(featurecounts_files, sample_names, output_counts)
    else:
        print("No featureCounts files found!")
    
    # Combine Cufflinks FPKM
    if cufflinks_files:
        output_fpkm = f"{args.output_prefix}.FPKM_matrix"
        combine_cufflinks_fpkm(cufflinks_files, sample_names, output_fpkm)
    else:
        print("No Cufflinks FPKM files found!")
    
    print("Combination complete!")

if __name__ == "__main__":
    main()
