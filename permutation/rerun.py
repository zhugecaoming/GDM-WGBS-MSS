
"""Rebuild the label-dependent CpG filter and rerun DSS, local LOO and Metilene."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import csv
import os
import shutil
import subprocess
import sys

chromosomes=tuple(f"chr{i}" for i in range(1,23))
groups={"Overall":("GDM_ALL","metilene"),"Boys":("GDM_Male","metilene"),"Girls":("GDM_Female","DSS")}
tools_path=Path(__file__).resolve().parent


def make_tools(work):
    builds=(("parse_raw_cpg",["-lz"]),("refilter_autosomes",["-fopenmp"]),
            ("dss_scan",["-fopenmp","-ffp-contract=off"]),("emit_metilene_tsv",["-fopenmp"]))
    for name,flags in builds:
        subprocess.run(["g++","-O3","-std=c++17",str(tools_path/(name+".cpp")),
                        *flags,"-o",str(work/name)],check=True)


def parse_source(work, source):
    design=(work/"Overall"/"raw_ids.tsv").read_text().splitlines()
    raw_dir=source/"GDM_ALL"
    def parse(line):
        i,name=line.split("\t")
        if Path(name).name!=name:
            raise ValueError("Expected only a CpG report filename.")
        out=work/"raw_cpg"/f"sample_{int(i):02}"
        if (out/"loci.ready").exists():
            return
        with (raw_dir/name).open("rb") as stream:
            subprocess.run([str(work/"parse_raw_cpg"),str(out),i],stdin=stream,check=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(parse,design))


def scan_by_chr(work):
    for i,c in enumerate(chromosomes):
        subprocess.run([str(work/"refilter_autosomes"),str(work),c],check=True)
        for group in groups:
            for label in (0,1,2):
                sub=work/group if label==0 else work/"coverage_rerun"/f"shuffle_{label}"/group
                if (sub/(c+".dmr.tsv")).exists():
                    continue
                cmd=[str(work/"dss_scan"),str(sub),c,str(label)]
                subprocess.run(cmd,check=True,env={**os.environ,"OMP_NUM_THREADS":"4"})


def call_metilene(work, wgb, program, threads):
    for group,(folder,met_sub) in groups.items():
        dest=work/group/"observed.metilene.tsv"
        if not dest.exists():
            shutil.copyfile(wgb/folder/met_sub/"metilene_result.tsv",dest)
    def permute(g):
        for label in (1,2):
            run=f"shuffle_{label}"
            sub=work/"coverage_rerun"/run/g
            dest=sub/(run+".metilene.tsv")
            if dest.is_file():
                continue
            temporary=dest.with_suffix(".partial")
            cmd=[program,"-a","Control","-b","GDM","-m","3","-M","100","-d","0.1",
                 "-c","1","-t",str(threads),"/dev/stdin"]
            with temporary.open("wb") as output, (sub/(run+".metilene.log")).open("wb") as err:
                with subprocess.Popen([str(work/"emit_metilene_tsv"),str(sub),str(label)],
                                      stdout=subprocess.PIPE) as producer:
                    subprocess.run(cmd,stdin=producer.stdout,stdout=output,stderr=err,check=True,
                                   env={**os.environ,"LC_ALL":"C"})
                    producer.stdout.close()
                    if producer.wait():
                        raise RuntimeError(f"Could not export complete Metilene input for {g}/{run}.")
            temporary.replace(dest)
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(permute,groups))


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("analysis_directory",type=Path)
    cli.add_argument("wgbs_directory",type=Path)
    cli.add_argument("--metilene",default="metilene")
    cli.add_argument("--threads",type=int,default=6)
    args=cli.parse_args()
    work,wgbs=args.analysis_directory.resolve(),args.wgbs_directory.resolve()
    make_tools(work)
    parse_source(work,wgbs)
    scan_by_chr(work)
    call_metilene(work,wgbs,args.metilene,args.threads)
    subprocess.run([sys.executable,str(tools_path/"combine_results.py"),str(work)],check=True)

