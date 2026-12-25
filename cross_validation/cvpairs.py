from pathlib import Path
import sys, csv, random

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scores"))
from prepare_mss_data import align_clinical

clinical, matching, info = map(Path, sys.argv[1:])
cohort, _ = align_clinical(clinical, matching, info)
rows = list(csv.DictReader(open("Overall/design.tsv"), delimiter="\t"))
for r in rows:
    (x,) = [
        x
        for x in cohort.values()
        if abs(x["pc1"] - float(r["PC1"])) < 1e-8
        and abs(x["pc2"] - float(r["PC2"])) < 1e-8
    ]
    assert x["male"] == int(r["Male"]) and x["gdm"] == int(r["observed"])
    x["id"] = int(r["Index"])
pairs = list(range(1, 31))
rng = random.Random(731208)
for iteration in range(100000):
    rng.shuffle(pairs)
    for x in cohort.values():
        x["fold"] = pairs.index(x["pair"]) // 6 + 1
    ns = [
        [
            sum(x["fold"] == f and x["male"] and x["gdm"] == a for x in cohort.values())
            for a in [0, 1]
        ]
        for f in range(1, 6)
    ]
    if all(a == 3 and b in (3, 4) for a, b in ns):
        break
else:
    raise ValueError()
print(ns)
with open("cvdata.tsv", "w", newline="") as out:
    w = csv.DictWriter(out, fieldnames=list(x), delimiter="\t")
    w.writeheader()
    w.writerows(sorted(cohort.values(), key=lambda z: z["id"]))
