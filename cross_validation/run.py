# Run on Linux in a new private working directory.
import argparse
from pathlib import Path
import shutil
import subprocess
import sys

scripts = Path(__file__).resolve().parent
source = scripts.parent / "permutation"
sys.path.insert(0, str(source))
from rerun import make_tools

parser = argparse.ArgumentParser()
for name in ("wgbs", "clinical", "matching", "export_dir", "mss_dir", "work"):
    parser.add_argument(name, type=Path)
args = parser.parse_args()
work = args.work.resolve()
work.mkdir(parents=True, exist_ok=False)
for name in ("Overall", "mss"):
    (work / name).mkdir()
for name in ("raw_ids.tsv", "design.tsv"):
    shutil.copyfile(args.export_dir / "Overall" / name, work / "Overall" / name)
for name in ("traits.tsv", "mss_models.tsv"):
    shutil.copyfile(args.mss_dir / name, work / "mss" / name)


def run(script, *inputs):
    subprocess.run([sys.executable, scripts / script, *inputs], cwd=work, check=True)


raw = args.wgbs.resolve() / "GDM_ALL"
run(
    "cvpairs.py",
    args.clinical.resolve(),
    args.matching.resolve(),
    raw / "sample_info.xlsx",
)
make_tools(work)
subprocess.run(
    ["g++", "-O3", "-std=c++17", scripts / "cvfilter.cpp", "-o", work / "filter"],
    check=True,
)
manifest = (work / "Overall/raw_ids.tsv").read_text().splitlines()
if len(manifest) != 60:
    raise ValueError("Expected 60 reports")
for expected, line in enumerate(manifest, 1):
    index, name = line.split("\t")
    if int(index) != expected or Path(name).name != name:
        raise ValueError("Invalid report order or filename")
    with (raw / name).open("rb") as report:
        subprocess.run(
            [work / "parse_raw_cpg", work / "raw" / index, index],
            stdin=report,
            check=True,
        )
run("cvflow.py")
run("cvfinish.py")
subprocess.run(["Rscript", scripts / "cvfit.R"], cwd=work, check=True)
