import csv, subprocess as sp, os, time, statistics as st, bisect, array, concurrent.futures as cf
from pathlib import Path

src = Path.cwd()

rows = list(csv.DictReader(open(src / "cvdata.tsv"), delimiter="\t"))
design = (src / "Overall/design.tsv").read_text().splitlines()


def getdata(path):
    a = array.array("I")
    with open(path, "rb") as stream:
        a.fromfile(stream, path.stat().st_size // 4)
    return a


def scan(c):
    if (d / (c + ".dmr.tsv")).exists():
        return
    sp.run(["./filter", d, c], check=True)
    sp.run(
        ["./dss_scan", d, c, "0"],
        check=True,
        stdout=sp.DEVNULL,
        env=dict(os.environ, OMP_NUM_THREADS="2"),
    )


def evaluate():
    candidates = []
    for c in chromosomes:
        candidates.extend(
            r
            for r in csv.DictReader(open(d / (c + ".dmr.tsv")), delimiter="\t")
            if int(r["stable"])
        )
    hits = [
        r
        for r in csv.reader(open(d / "met.tsv"), delimiter="\t")
        if r and float(r[3]) < 0.05
    ]
    scores = {i: [] for i in ids}
    regions = []
    for r in candidates:
        c = r["chr"]
        lo, hi = int(r["start"]), int(r["end"])
        if not any(h[0] == c and min(int(h[2]), hi) > max(int(h[1]), lo) for h in hits):
            continue
        pos = getdata(d / (c + ".pos"))
        sites = pos[bisect.bisect_left(pos, lo) : bisect.bisect_right(pos, hi + 0)]
        values = {}
        for i in ids:
            base = Path("raw") / i / c
            x = getdata(base.with_suffix(".pos"))
            with open(base.with_suffix(".pair"), "rb") as stream:
                vals = []
                for site in sites:
                    j = bisect.bisect_left(x, site)
                    if j < len(x) and x[j] == site:
                        stream.seek(4 * j)
                        v = int.from_bytes(stream.read(4), "little")
                        if v >> 16:
                            vals.append((v & 65535) / (v >> 16))
                if vals:
                    values[i] = st.mean(vals)
        delta = st.mean(
            values[i] for i in train if i in values and ids[i]["gdm"] == "1"
        ) - st.mean(values[i] for i in train if i in values and ids[i]["gdm"] == "0")
        regions.append([c, lo, hi, delta])
        for i, v in values.items():
            scores[i].append(v if delta > 0 else -v)
    raw = {i: st.mean(v) for i, v in scores.items() if v and len(v) == len(regions)}
    with open(d / "regions.tsv", "w") as f:
        csv.writer(f, delimiter="\t").writerows(regions)
    with open(d / "scores.tmp", "w") as f:
        for i in ids:
            if i in train:
                continue
            z = "NA"
            if i in raw:
                ref = [raw[k] for k in train if k in raw]
                z = (raw[i] - st.mean(ref)) / st.stdev(ref)
            print(fold, group, i, len(regions), z, sep="\t", file=f)
    (d / "scores.tmp").replace(d / "scores.tsv")
    print(time.ctime(), d, len(candidates), len(regions), len(raw), flush=True)


if len(list(Path("raw").glob("*/loci.ready"))) != 60:
    raise RuntimeError("Expected 60 parsed samples")
chromosomes = ["chr" + str(i) for i in range(1, 23)]
for fold in range(1, 6):
    for group, sex in [("Overall", None), ("Boys", "1"), ("Girls", "0")]:
        d = Path(str(fold)) / group
        if (d / "scores.tsv").exists():
            continue
        d.mkdir(parents=True, exist_ok=True)
        ids = {r["id"]: r for r in rows if sex is None or sex == r["male"]}
        train = [i for i, r in ids.items() if int(r["fold"]) != fold]
        with open(d / "design.tsv", "w") as f, open(d / "train", "w") as g:
            print(design[0], file=f)
            for j, i in enumerate(train, 1):
                print(j, design[int(i)].split("\t", 1)[1], sep="\t", file=f)
                print(i, 2 * int(ids[i]["male"]) + int(ids[i]["gdm"]), file=g)
        print(time.ctime(), d, "start", flush=True)
        with cf.ThreadPoolExecutor(2) as pool:
            list(pool.map(scan, chromosomes))
        if not (d / "met.tsv").exists():
            with open(d / "met.tmp", "wb") as out, open(
                d / "met.log", "wb"
            ) as log, sp.Popen(["./emit_metilene_tsv", d, "0"], stdout=sp.PIPE) as prod:
                sp.run(
                    "metilene -a Control -b GDM -m 3 -M 100 -d 0.1 -c 1 -t 4 /dev/stdin".split(),
                    stdin=prod.stdout,
                    stdout=out,
                    stderr=log,
                    check=True,
                )
                assert prod.wait() == 0
            (d / "met.tmp").replace(d / "met.tsv")
        evaluate()
        for c in chromosomes:
            for suffix in [".N", ".Y"]:
                (d / (c + suffix)).unlink(missing_ok=True)
