import csv, subprocess, sys, shutil, zipfile, io
from pathlib import Path

dest = Path("results")
dest.mkdir(exist_ok=True)


def get(path):
    return Path(path).read_text().strip()


data = list(csv.DictReader(open("cvdata.tsv"), delimiter="\t"))
all_scores = []
with open(dest / "CV_folds.csv", "w", newline="") as summary, open(
    dest / "CV_regions.csv", "w", newline=""
) as reg:
    sw = csv.writer(summary)
    rw = csv.writer(reg)
    sw.writerow(["fold", "group", "training_n", "held_out_n", "scored_n", "DMRs"])
    rw.writerow(["fold", "group", "hg38", "start", "end", "training_difference"])
    for fold in range(1, 6):
        for group, male in [("Overall", None), ("Boys", "1"), ("Girls", "0")]:
            d = f"{fold}/{group}/"
            vals = list(csv.reader(io.StringIO(get(d + "scores.tsv")), delimiter="\t"))
            regions = list(
                csv.reader(io.StringIO(get(d + "regions.tsv")), delimiter="\t")
            )
            current = [r for r in data if male == None or r["male"] == male]
            held = {r["id"] for r in current if int(r["fold"]) == fold}
            train = {r["id"] for r in current} - held
            assert held == {v[2] for v in vals} and len(vals) == len(held)
            assert train == {v.split()[0] for v in get(d + "train").splitlines()}
            assert all(int(v[3]) == len(regions) for v in vals)
            sw.writerow(
                [
                    fold,
                    group,
                    len(train),
                    len(held),
                    sum(v[-1] != "NA" for v in vals),
                    len(regions),
                ]
            )
            for r in regions:
                rw.writerow([fold, group] + r)
            all_scores += vals
with open("scores.tsv", "w", newline="") as f:
    csv.writer(f, delimiter="\t").writerows(all_scores)
