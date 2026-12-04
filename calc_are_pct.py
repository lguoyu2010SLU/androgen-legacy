import csv

for cond in ["PBMC", "Monocyte"]:
    infile = f"02_homer_motif/{cond}_ARE_annotated_peaks.txt"
    with open(infile) as f:
        reader = csv.reader(f, delimiter='\t')
        header = next(reader)
        rows = list(reader)

    total_peaks = len(rows)
    motif_col_indices = [i for i, h in enumerate(header) if "Distance From Peak" in h]

    print(f"\n=== {cond}: total peaks = {total_peaks} ===")
    if not motif_col_indices:
        print("WARNING: no motif columns detected in header:")
        print(header)
        continue
    for idx in motif_col_indices:
        col_name = header[idx]
        n_with_motif = sum(1 for row in rows if len(row) > idx and row[idx].strip() != "")
        pct = 100 * n_with_motif / total_peaks if total_peaks > 0 else 0
        print(f"{col_name[:75]:<75} : {n_with_motif}/{total_peaks} peaks ({pct:.2f}%)")