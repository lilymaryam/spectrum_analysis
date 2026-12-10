import argparse
import csv
import itertools
import math
import os
import sys

from scipy.spatial.distance import cosine as cosine_distance

MUT_COLS = ["AC", "AG", "AT", "CA", "CG", "CT", "GA", "GC", "GT", "TA", "TC", "TG"]
NORMALIZED_SUFFIX = "_normalized_spectra.tsv"


def cosine(a, b):
    dot = sum(x * y for x, y in zip(a, b))
    norm_a = math.sqrt(sum(x * x for x in a))
    norm_b = math.sqrt(sum(y * y for y in b))
    if norm_a == 0 or norm_b == 0:
        return float("nan")
    return dot / (norm_a * norm_b)


def cosine_scipy(a, b):
    # scipy returns cosine distance, so similarity is 1 minus it
    return 1 - cosine_distance(a, b)


def clr(values, pseudocount):
    values = [v + pseudocount for v in values]
    total = sum(values)
    logs = [math.log(v / total) for v in values]
    mean_log = sum(logs) / len(logs)
    return [x - mean_log for x in logs]


def main():
    parser = argparse.ArgumentParser(description="Pairwise cosine similarity of normalized spectra across rooting methods for one virus.")
    parser.add_argument("--virus", required=True, help="virus name as it appears in the virus column")
    parser.add_argument("--methods", required=True, nargs="+", help="rooting methods, e.g. midpoint outgroup treetime ...")
    parser.add_argument("--data-dir", required=True, help="directory holding the {method}_normalized_spectra.tsv files")
    parser.add_argument("--output", required=True, help="output TSV")
    parser.add_argument("--pseudocount", type=float, default=1e-6, help="added to every fraction before CLR so zeros can be logged")
    args = parser.parse_args()

    spectra = {}
    for method in args.methods:
        path = os.path.join(args.data_dir, f"{method}{NORMALIZED_SUFFIX}")
        if not os.path.exists(path):
            print(f"WARNING: no normalized spectra file for {method}, expected {path}", file=sys.stderr)
            continue
        with open(path) as f:
            matches = [row for row in csv.DictReader(f, delimiter="\t") if row["virus"] == args.virus]
        if len(matches) == 0:
            print(f"WARNING: {args.virus} not found in {path}, skipping {method}", file=sys.stderr)
            continue
        if len(matches) > 1:
            print(f"WARNING: {args.virus} appears {len(matches)} times in {path}, skipping {method}", file=sys.stderr)
            continue
        spectra[method] = clr([float(matches[0][c]) for c in MUT_COLS], args.pseudocount)

    rows = []
    for a, b in itertools.combinations(spectra, 2):
        rows.append([args.virus, a, b, f"{cosine_scipy(spectra[a], spectra[b]):.6f}"])

    with open(args.output, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["virus", "method_a", "method_b", "cosine_similarity"])
        writer.writerows(rows)

    print(f"Wrote {len(rows)} pairs from {len(spectra)} of {len(args.methods)} methods to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()

'''
import argparse
import csv
import itertools
import math
import os
import sys

from scipy.spatial.distance import cosine as cosine_distance

MUT_COLS = ["AC", "AG", "AT", "CA", "CG", "CT", "GA", "GC", "GT", "TA", "TC", "TG"]
REPORT_SUFFIX = "_single_split_report.txt"


def cosine(a, b):
    dot = sum(x * y for x, y in zip(a, b))
    norm_a = math.sqrt(sum(x * x for x in a))
    norm_b = math.sqrt(sum(y * y for y in b))
    if norm_a == 0 or norm_b == 0:
        return float("nan")
    return dot / (norm_a * norm_b)


def cosine_scipy(a, b):
    # scipy returns cosine distance, so similarity is 1 minus it
    return 1 - cosine_distance(a, b)


def clr(values, pseudocount):
    values = [v + pseudocount for v in values]
    total = sum(values)
    logs = [math.log(v / total) for v in values]
    mean_log = sum(logs) / len(logs)
    return [x - mean_log for x in logs]


def main():
    parser = argparse.ArgumentParser(description="Pairwise cosine similarity of single split spectra across rooting methods for one virus.")
    parser.add_argument("--virus", required=True, help="virus name as it appears in the report filenames")
    parser.add_argument("--methods", required=True, nargs="+", help="rooting methods, e.g. midpoint outgroup treetime ...")
    parser.add_argument("--reports-dir", required=True, help="directory holding the single split reports")
    parser.add_argument("--output", required=True, help="output TSV")
    parser.add_argument("--pseudocount", type=float, default=1e-6, help="added to every fraction before CLR so zeros can be logged")
    args = parser.parse_args()

    spectra = {}
    for method in args.methods:
        report = os.path.join(args.reports_dir, f"{args.virus}_{method}{REPORT_SUFFIX}")
        if not os.path.exists(report):
            print(f"WARNING: no report found for {method}, expected {report}", file=sys.stderr)
            continue
        with open(report) as f:
            first = next(csv.DictReader(f, delimiter="\t"), None)
        if first is None:
            print(f"WARNING: report is empty, skipping: {report}", file=sys.stderr)
            continue
        spectra[method] = clr([float(first[c]) for c in MUT_COLS], args.pseudocount)

    rows = []
    for a, b in itertools.combinations(spectra, 2):
        rows.append([args.virus, a, b, f"{cosine_scipy(spectra[a], spectra[b]):.6f}"])

    with open(args.output, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["virus", "method_a", "method_b", "cosine_similarity"])
        writer.writerows(rows)

    print(f"Wrote {len(rows)} pairs from {len(spectra)} of {len(args.methods)} methods to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
'''