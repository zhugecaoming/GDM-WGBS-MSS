
"""Summarize the matched-label null runs and reconcile their observed baseline."""
import csv
import json
import math
import sys
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

groups = ("Overall", "Boys", "Girls")
runs = ("observed", "shuffle_1", "shuffle_2")
chrs = [f"chr{i}" for i in range(1,23)]
cpgn = {"Overall":25651754, "Boys":25765586, "Girls":25764027}
wgbn = {"Overall":60,"Boys":32,"Girls":28}
sexn = {"Overall":(30,30),"Boys":(15,17),"Girls":(15,13)}


def read_tsv(f):
    with f.open(newline="",encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def read_metilene(f):
    out={}
    with f.open() as file:
        for row in csv.reader(file,delimiter="\t"):
            if not row:
                continue
            if len(row)!=10 or row[0] not in chrs:
                raise ValueError(f"Invalid Metilene row in {f}.")
            key=(row[0],int(row[1]),int(row[2]))
            if key in out:
                raise ValueError(f"Duplicate Metilene region {key}.")
            out[key]=float(row[3])
    return out


def interval(r):
    return r["chr"],int(r["start"]),int(r["end"])


def positive_overlaps(candidates, pass_q):
    grouped=defaultdict(list)
    for (chr,start,end), q in pass_q.items():
        grouped[chr].append((start,end,q))
    indexed={}
    for chr,ranges in grouped.items():
        ordered=sorted(ranges)
        indexed[chr]=[r[0] for r in ordered],ordered
    row_out=[]
    for c in candidates:
        chr,start,end=interval(c)
        starts, hits=indexed.get(chr,([],[]))
        before=bisect_left(starts,end)
        pos=[(a,b,q) for a,b,q in hits[:before] if min(b,end)>max(a,start)]
        end_only=any(min(b,end)==max(a,start) for a,b,q in hits[:bisect_left(starts,end+1)])
        d=dict(c)
        d["num_met_overlap"]=len(pos)
        d["boundary_only"]=int(end_only)
        d["final"]=bool(pos) and int(c["stable"])==1
        d["met_best_q"]=min((m[2] for m in pos),default=None)
        row_out.append(d)
    return row_out


def summarize(scan):
    digest=[]
    region_rows=[]
    for group in groups:
        for assignment in runs:
            sub=scan/group if assignment=="observed" else scan/"coverage_rerun"/assignment/group
            rows=[r for c in chrs for r in read_tsv(sub/(c+".dmr.tsv")) if r["run"]==assignment]
            raw=read_metilene(sub/(assignment+".metilene.tsv"))
            q={k:v for k,v in raw.items() if v<.05}
            regions=positive_overlaps(rows,q)
            counts={"group":group,"assignment":assignment,"DSS_regions":len(regions),
                    "LOO_stable":sum(int(r['stable']) for r in regions),
                    "metilene_regions":len(raw),"metilene_q_lt_005":len(q),
                    "DSS_metilene_intersection":sum(r['num_met_overlap']>0 for r in regions),
                    "final_DMRs":sum(r['final'] for r in regions)}
            digest.append(counts)
            for r in regions: r["group"]=group
            region_rows.extend(regions)
    with (scan/'counts_summary.tsv').open('w',newline='') as handle:
        output=csv.DictWriter(handle,delimiter='\t',fieldnames=list(digest[0]))
        output.writeheader()
        output.writerows(digest)
    if region_rows:
        with (scan/'candidate_regions.tsv').open('w',newline='') as handle:
            output=csv.DictWriter(handle,delimiter='\t',fieldnames=list(region_rows[0]))
            output.writeheader()
            output.writerows(region_rows)

if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit("Supply the analysis directory.")
    summarize(Path(sys.argv[1]).resolve())

