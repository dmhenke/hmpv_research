#!/usr/bin/env python3
"""
fetch_genomes.py

This script downloads representative reference genomes for Human Metapneumovirus (hMPV)
subgroups A1, A2, B1, and B2 from NCBI Nucleotide using Entrez E-utilities.
Saved files include complete GenBank records with full gene/CDS annotations.
"""

import os
import urllib.request
import urllib.error

# NCBI Accession numbers for representative hMPV subgroups
HMPV_REFERENCES = {
    "A1_NC_039199": "NC_039199",
    "A2_FJ168779": "FJ168779",
    "B1_AY525843": "AY525843",
    "B2_FJ168778": "FJ168778"
}

def download_reference_genomes(output_dir="data/reference_genomes"):
    # Ensure output directory exists
    os.makedirs(output_dir, exist_ok=True)
    
    print(f"Initializing download of hMPV reference genomes into: {output_dir}\n")
    
    for filename, accession in HMPV_REFERENCES.items():
        # Construct Entrez EFetch URL for GenBank flat file format (text)
        url = (
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
            f"db=nuccore&id={accession}&rettype=gb&retmode=text"
        )
        
        target_path = os.path.join(output_dir, f"{filename}.gb")
        print(f"Downloading Subgroup Reference {accession} -> {target_path}...")
        
        try:
            # Bypassing SSL verification context for macOS environments with missing root certs
            import ssl
            ssl_context = ssl._create_unverified_context()
            
            # Use urllib to fetch the sequence and write to file
            req = urllib.request.Request(
                url, 
                headers={'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)'}
            )
            with urllib.request.urlopen(req, context=ssl_context) as response, open(target_path, "wb") as out_file:
                out_file.write(response.read())
            print(f" Successfully downloaded {accession}.\n")
            
        except urllib.error.URLError as e:
            print(f" Error fetching {accession}: {e.reason}\n")
        except Exception as e:
            print(f" Unexpected error for {accession}: {e}\n")
            
    print("Download process completed.")

if __name__ == "__main__":
    download_reference_genomes()
