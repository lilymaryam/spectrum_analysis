import argparse
import csv
import os
import sys

KEEP_COLS = ["Total_Mutations", "Number_Tips"]
MUT_COLS = ["AC", "AG", "AT", "CA", "CG", "CT", "GA", "GC", "GT", "TA", "TC", "TG"]
TREE_SUFFIX = "_pruned_masked.pb.gz"
REPORT_SUFFIX = "_single_split_report.txt"


def main():
    parser = argparse.ArgumentParser(description="Combine single split reports for trees in a dedup list into one TSV.")
    parser.add_argument("--dedup", required=True, help="dedup list, one tree path per line")
    parser.add_argument("--reports-dir", required=True, help="directory holding the single split reports")
    parser.add_argument("--output", required=True, help="output TSV")
    args = parser.parse_args()

    with open(args.dedup) as f:
        trees = [line.strip() for line in f if line.strip()]

    rows = []
    for tree in trees:
        base = os.path.basename(tree)
        if not base.endswith(TREE_SUFFIX):
            print(f"WARNING: unexpected tree filename, skipping: {tree}", file=sys.stderr)
            continue
        prefix = base[: -len(TREE_SUFFIX)]  # {virus}_{reroot_type}
        virus = prefix.rsplit("_", 1)[0]
        report = os.path.join(args.reports_dir, prefix + REPORT_SUFFIX)

        if not os.path.exists(report):
            print(f"WARNING: no report found for {tree}, expected {report}", file=sys.stderr)
            continue

        with open(report) as f:
            reader = csv.DictReader(f, delimiter="\t", lineterminator="\n")
            first = next(reader, None)
        if first is None:
            print(f"WARNING: report is empty, skipping: {report}", file=sys.stderr)
            continue

        rows.append([virus] + [first[c] for c in KEEP_COLS + MUT_COLS])

    with open(args.output, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["virus"] + KEEP_COLS + MUT_COLS)
        writer.writerows(rows)

    print(f"Wrote {len(rows)} of {len(trees)} trees to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()