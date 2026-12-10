import argparse
import sys
import pandas as pd

BASES = "ACGT"

def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("-d", "--dedup-list", required=True,
                        help="Deduplication list TSV (Trees to be kept for a dataset).")
    ap.add_argument("-s", "--spectra", required=True,
                    help="Mutation spectra TSV (one row per sample, proportion per type).")
    ap.add_argument("-n", "--nucleotides", required=True,
                    help="Nucleotide count TSV with A,C,G,T columns.")
    ap.add_argument("-o", "--output", default="-",
                    help="Output TSV path (default: stdout).")
    ap.add_argument("--spectra-key", default="Sample",
                    help="Join column in the spectra file (default: Sample).")
    ap.add_argument("--nuc-key", default="Subdir",
                    help="Join column in the nucleotide file (default: Subdir).")
    ap.add_argument("--no-renormalize", action="store_true",
                    help="Emit raw opportunity-corrected values (proportion / source-base "
                         "frequency) without rescaling each row to sum to 1.")
    ap.add_argument("--keep-cols", default="Total_Mutations,Number_Tips",
                    help="Comma-separated spectra columns to carry through "
                         "(default: Total_Mutations,Number_Tips).")
    ap.add_argument("--report-freqs", action="store_true",
                    help="Also emit the genomic A/C/G/T frequencies used.")
    args = ap.parse_args()
