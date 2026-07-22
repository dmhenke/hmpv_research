#!/usr/bin/env python3
"""
scripts/make_gtfs.py

This script parses the four hMPV subgroup reference genomes from GenBank (.gb) format
and writes corresponding, standardized GTF (Gene Transfer Format) files.
It includes gene, transcript, exon, CDS, and UTR annotations where appropriate.
"""

import os
from Bio import SeqIO

def clean_value(val):
    if not val:
        return ""
    # Strip quotes or newlines
    return str(val).replace('"', '\\"').replace('\n', ' ')

def convert_gb_to_gtf(gb_path, gtf_path):
    print(f"Parsing GenBank record: {gb_path} -> {gtf_path}...")
    
    # Read record
    record = SeqIO.read(gb_path, "genbank")
    seq_id = record.id
    
    # First pass: collect all gene features and store their coordinates
    genes = {}
    for feature in record.features:
        if feature.type == "gene":
            gene_name = feature.qualifiers.get("gene", [None])[0]
            locus_tag = feature.qualifiers.get("locus_tag", [None])[0]
            
            # Map by gene name and locus tag
            key = gene_name or locus_tag
            if key:
                # Biopython locations are 0-based, start-inclusive, end-exclusive
                # GTF is 1-based, inclusive
                start = int(feature.location.start) + 1
                end = int(feature.location.end)
                genes[key] = {
                    "start": start,
                    "end": end,
                    "locus_tag": locus_tag,
                    "db_xref": feature.qualifiers.get("db_xref", [""])[0]
                }

    # Open GTF for writing
    with open(gtf_path, "w") as f:
        # Write headers
        f.write(f"#description: Gene annotations for hMPV reference strain {record.description}\n")
        f.write(f"#accession: {seq_id}\n")
        f.write(f"#organism: {record.annotations.get('organism', 'Human metapneumovirus')}\n")
        f.write("#format: gtf\n")
        
        # Track CDS count for indexing or debugging
        cds_index = 0
        
        for feature in record.features:
            if feature.type == "gene":
                gene_name = feature.qualifiers.get("gene", [""])[0]
                locus_tag = feature.qualifiers.get("locus_tag", [""])[0]
                db_xref = feature.qualifiers.get("db_xref", [""])[0]
                
                # Determine standard name
                name = gene_name or locus_tag or "unknown_gene"
                
                start = int(feature.location.start) + 1
                end = int(feature.location.end)
                
                attributes = (
                    f'gene_id "{clean_value(name)}"; '
                    f'gene_name "{clean_value(name)}"; '
                )
                if locus_tag:
                    attributes += f'locus_tag "{clean_value(locus_tag)}"; '
                if db_xref:
                    attributes += f'db_xref "{clean_value(db_xref)}"; '
                    
                # GTF line
                f.write(
                    f"{seq_id}\tNCBI\tgene\t{start}\t{end}\t.\t+\t.\t{attributes}\n"
                )
                
            elif feature.type == "CDS":
                cds_index += 1
                gene_name = feature.qualifiers.get("gene", [""])[0]
                locus_tag = feature.qualifiers.get("locus_tag", [""])[0]
                product = feature.qualifiers.get("product", [""])[0]
                protein_id = feature.qualifiers.get("protein_id", [""])[0]
                db_xref = feature.qualifiers.get("db_xref", [""])[0]
                
                # Get core gene name
                gname = gene_name or locus_tag or f"gene_{cds_index}"
                
                # Determine a unique transcript ID for overlapping CDSs (e.g. M2-1 and M2-2)
                if gname == "M2":
                    if "2-1" in product or "2_1" in product or "YP_009513269" in protein_id:
                        tx_id = "M2-1_tx"
                        product_name = "matrix protein 2-1"
                    elif "2-2" in product or "2_2" in product or "YP_009513270" in protein_id:
                        tx_id = "M2-2_tx"
                        product_name = "matrix protein 2-2"
                    else:
                        tx_id = f"M2-CDS{cds_index}_tx"
                        product_name = product
                else:
                    tx_id = f"{gname}_tx"
                    product_name = product
                
                # Get the coordinates for the corresponding gene feature (to write UTRs and transcripts)
                gene_info = genes.get(gname, None)
                if gene_info:
                    gene_start = gene_info["start"]
                    gene_end = gene_info["end"]
                else:
                    gene_start = int(feature.location.start) + 1
                    gene_end = int(feature.location.end)
                
                cds_start = int(feature.location.start) + 1
                cds_end = int(feature.location.end)
                
                # Write transcript line (spanning entire gene region if available)
                tx_attr = (
                    f'gene_id "{clean_value(gname)}"; '
                    f'transcript_id "{clean_value(tx_id)}"; '
                    f'gene_name "{clean_value(gname)}"; '
                )
                if product_name:
                    tx_attr += f'product "{clean_value(product_name)}"; '
                f.write(
                    f"{seq_id}\tNCBI\ttranscript\t{gene_start}\t{gene_end}\t.\t+\t.\t{tx_attr}\n"
                )
                
                # Write exon line (spanning entire gene region if available, since there is no splicing)
                exon_attr = (
                    f'gene_id "{clean_value(gname)}"; '
                    f'transcript_id "{clean_value(tx_id)}"; '
                    f'exon_number "1"; '
                    f'gene_name "{clean_value(gname)}"; '
                )
                f.write(
                    f"{seq_id}\tNCBI\texon\t{gene_start}\t{gene_end}\t.\t+\t.\t{exon_attr}\n"
                )
                
                # Write UTRs if applicable
                if gene_info:
                    # 5' UTR (before CDS on + strand)
                    if gene_start < cds_start:
                        utr5_start = gene_start
                        utr5_end = cds_start - 1
                        utr5_attr = (
                            f'gene_id "{clean_value(gname)}"; '
                            f'transcript_id "{clean_value(tx_id)}"; '
                            f'gene_name "{clean_value(gname)}"; '
                        )
                        f.write(
                            f"{seq_id}\tNCBI\tfive_prime_UTR\t{utr5_start}\t{utr5_end}\t.\t+\t.\t{utr5_attr}\n"
                        )
                    
                    # 3' UTR (after CDS on + strand)
                    if gene_end > cds_end:
                        utr3_start = cds_end + 1
                        utr3_end = gene_end
                        utr3_attr = (
                            f'gene_id "{clean_value(gname)}"; '
                            f'transcript_id "{clean_value(tx_id)}"; '
                            f'gene_name "{clean_value(gname)}"; '
                        )
                        f.write(
                            f"{seq_id}\tNCBI\tthree_prime_UTR\t{utr3_start}\t{utr3_end}\t.\t+\t.\t{utr3_attr}\n"
                        )
                
                # Write CDS line (spanning coding region exactly)
                cds_attr = (
                    f'gene_id "{clean_value(gname)}"; '
                    f'transcript_id "{clean_value(tx_id)}"; '
                    f'exon_number "1"; '
                    f'gene_name "{clean_value(gname)}"; '
                )
                if product_name:
                    cds_attr += f'product "{clean_value(product_name)}"; '
                if protein_id:
                    cds_attr += f'protein_id "{clean_value(protein_id)}"; '
                
                # Coding frame: check codon_start (1, 2, or 3). GTF frame is 0, 1, or 2 (representing base offset).
                # codon_start=1 -> offset=0, codon_start=2 -> offset=1, codon_start=3 -> offset=2
                codon_start = int(feature.qualifiers.get("codon_start", [1])[0])
                frame = str(codon_start - 1)
                
                f.write(
                    f"{seq_id}\tNCBI\tCDS\t{cds_start}\t{cds_end}\t.\t+\t{frame}\t{cds_attr}\n"
                )

    print(f"Successfully generated GTF file: {gtf_path}")

def main():
    ref_dir = "data/reference_genomes"
    for fn in os.listdir(ref_dir):
        if fn.endswith(".gb"):
            name_parts = fn.split("_")
            subg = name_parts[0] # e.g. A1, A2, B1, B2
            gb_path = os.path.join(ref_dir, fn)
            gtf_path = os.path.join(ref_dir, fn.replace(".gb", ".gtf"))
            convert_gb_to_gtf(gb_path, gtf_path)

if __name__ == "__main__":
    main()
