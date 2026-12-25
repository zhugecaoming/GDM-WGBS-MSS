"""Verify and prepare the boys' GLUa1–MSS–outcome data for local analysis."""
import argparse
from pathlib import Path
import math
import statistics as st

from prepare_mss_data import (
    align_clinical, as_number, get_regions, id_index, require_number, rows_by_header,
    write_tsv,
)


def main(args):
    cohort, matching_sex_disagreements = align_clinical(
        args.clinical, args.matching, args.wgbs
    )
    clinical = id_index(rows_by_header(args.clinical))
    wgbs = id_index(rows_by_header(args.wgbs))
    archived = id_index(rows_by_header(args.mss))
    boys = {key: row for key, row in cohort.items() if row["male"]}
    if set(boys) != set(archived) or len(boys) != 32:
        raise ValueError("The archived MSS scores must match the expected cohort of 32 boys")
    regions = get_regions(args.dmr_audit)["男孩"]
    if set(regions) != {name for name in next(iter(archived.values())) if name.startswith("chr")}:
        raise ValueError("The archived MSS region names differ from the audited DMRs")

    centers = {}
    scales = {}
    for region in regions:
        values = [require_number(row, region) for row in archived.values()]
        if any(x < 0 or x > 1 for x in values) or st.stdev(values) == 0:
            raise ValueError("Invalid methylation proportion distribution")
        centers[region], scales[region] = st.mean(values), st.stdev(values)

    prepared = []
    for key, boy in boys.items():
        fasting = as_number(clinical[key]["GLUa1"], "fasting OGTT GLUa1")
        fasting_wgbs = as_number(wgbs[key]["GLUa1"], "WGBS GLUa1")
        if ((fasting is None) != (fasting_wgbs is None) or
            (fasting is not None and not math.isclose(fasting, fasting_wgbs, abs_tol=1e-10))):
            raise ValueError("Fasting glucose in the clinical and WGBS copies does not agree")
        methylation = {name: require_number(archived[key], name) for name in regions}
        archived_score = require_number(archived[key], "MRS")
        rebuilt = st.mean(regions[n][0] * methylation[n] for n in regions)
        if abs(rebuilt - archived_score) > 1e-10:
            raise ValueError("Archived MSS differs from the signed mean of region methylation")
        regional_z = st.mean(
            regions[n][0] * (methylation[n] - centers[n]) / scales[n] for n in regions
        )
        prepared.append(dict(
            pair=boy["pair"], gdm=boy["gdm"], fasting=fasting,
            mss=archived_score, mss_regional_z=regional_z,
            bmi=boy["bmi"], hdl=boy["hdl"], maternal_age=boy["maternal_age"],
            pre_bmi=boy["pre_bmi"], pc1=boy["pc1"], pc2=boy["pc2"],
        ))

    if sum(row["gdm"] for row in prepared) != 17:
        raise ValueError("Unexpected GDM composition among boys")
    args.out.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out / "boys_mediation_inputs.tsv", prepared)
    write_tsv(args.out / "source_audit.tsv", [dict(
        n_boys=len(prepared), dmr_regions=len(regions),
        fasting_all_verified_wgbs=len(prepared),
        missing_fasting=sum(row["fasting"] is None for row in prepared),
        missing_mss=sum(row["mss"] is None for row in prepared),
        missing_bmi=sum(row["bmi"] is None for row in prepared),
        missing_hdl=sum(row["hdl"] is None for row in prepared),
        matching_sex_disagreements=matching_sex_disagreements,
    )])
    print("Verified archived MSS and fasting glucose linkage for the 32 boys.")
    print("Valid BMI, HDL-C:", sum(row["bmi"] is not None for row in prepared),
          sum(row["hdl"] is not None for row in prepared))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("clinical", "matching", "wgbs", "mss", "dmr_audit", "out"):
        parser.add_argument(name, type=Path)
    main(parser.parse_args())