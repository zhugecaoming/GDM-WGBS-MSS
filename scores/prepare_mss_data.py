"""Join local source files and reconstruct the two recorded MSS definitions."""
import argparse
import csv
import math
import statistics as st
from pathlib import Path

from openpyxl import load_workbook

STRATA = {
    "overall": ("all", "总", "全体", "All", 60),
    "boys": ("male", "男", "男孩", "Boys", 32),
    "girls": ("female", "女", "女孩", "Girls", 28),
}
# key, historical result label, source field, display name, physical unit
TRAITS = [
    ("bmi", "BMI", None, "BMI", "kg/m²"),
    ("wc", "WC", "腰围", "腰围", "cm"),
    ("bf", "BF%", "体脂百分比", "体脂百分比", "%"),
    ("tc", "TC", "总胆固醇", "总胆固醇（TC）", "mmol/L"),
    ("hdl", "HDL-C", "高密度脂蛋白胆固醇", "HDL-C", "mmol/L"),
    ("non_hdl", "non-HDL-C", None, "non-HDL-C", "mmol/L"),
    ("ldl", "LDL-C", "低密度脂蛋白胆固醇", "LDL-C", "mmol/L"),
    ("tg", "TG", "甘油三酯", "甘油三酯（TG）", "mmol/L"),
    ("glucose", "Glucose", "葡萄糖", "空腹血糖", "mmol/L"),
    ("insulin", "Insulin", "胰岛素", "空腹胰岛素", "μIU/mL"),
    ("hba1c", "HbA1c", "糖化血红蛋白", "HbA1c", "%"),
    ("mdi", "y2_mdi", "y2_mdi", "2 岁 MDI", "分"),
    ("pdi", "y2_pdi", "y2_pdi", "2 岁 PDI", "分"),
    ("nonverbal", "非言语", "非言语", "非言语", "分"),
    ("working_memory", "工作记忆", "工作记忆", "工作记忆", "分"),
    ("processing_speed", "加工速度", "加工速度", "加工速度", "分"),
    ("fluid_reasoning", "流体推理", "流体推理", "流体推理", "分"),
    ("cognitive_efficiency", "认知效率", "认知效率", "认知效率", "分"),
    ("visual_spatial", "视觉空间", "视觉空间", "视觉空间", "分"),
    ("verbal_comprehension", "言语理解", "言语理解", "言语理解", "分"),
    ("general_ability", "一般能力", "一般能力", "一般能力", "分"),
    ("language_reception", "语言接收", "语言接收", "语言接收", "分"),
    ("fsiq", "总智商", "总智商", "总智商", "分"),
]
LEGACY_LABELS = {label: key for key, label, *_ in TRAITS if key != "non_hdl"}


def records(path, sheet=None, min_row=1, max_row=None):
    book = load_workbook(path, read_only=True, data_only=True)
    ws = book[sheet] if sheet else book.worksheets[0]
    try:
        yield from ws.iter_rows(min_row=min_row, max_row=max_row, values_only=True)
    finally:
        book.close()


def rows_by_header(path):
    rows = records(path)
    headings = next(rows)
    return [dict(zip(headings, row)) for row in rows if any(c is not None for c in row)]


def as_number(value, field):
    if value is None or str(value).strip().casefold() in {"", "na", "n/a", "nan", "null", "--"}:
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"Invalid numeric field {field}") from None
    if not math.isfinite(result):
        raise ValueError(f"Non-finite value in {field}")
    return result


def require_number(row, field):
    value = as_number(row[field], field)
    if value is None:
        raise ValueError(f"Required numeric field is missing: {field}")
    return value


def id_index(rows):
    keys = [str(row["NO2"]).strip() if row["NO2"] is not None else "" for row in rows]
    if "" in keys or len(keys) != len(set(keys)):
        raise ValueError("Missing or duplicated NO2 values")
    return dict(zip(keys, rows))


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_pairs(path):
    columns = ["row", "NO2", "gdm", "maternal_age", "pre_bmi", "sex", "age", "lung", "distance", "subclass"]
    with path.open(encoding="gb18030", newline="") as file:
        original = csv.reader(file)
        next(original)
        return id_index([dict(zip(columns, row, strict=True)) for row in original if row])


def get_regions(path):
    by_label = {spec[2]: {} for spec in STRATA.values()}
    for _, group, gene, chrom, start, end, diff, *_ in records(path, "38个DMR核查", 8, 45):
        name = f"{chrom}_{start}"
        target = by_label[group]
        if name in target or diff == 0:
            raise ValueError("Invalid DMR region map")
        target[name] = (1 if diff > 0 else -1, str(gene), chrom, start, end)
    if [len(v) for v in by_label.values()] != [13, 13, 12]:
        raise ValueError("Audited DMR set has unexpected region counts")
    return by_label


def phenotype_values(row):
    values = {key: as_number(row[field], field) for key, _, field, _, _ in TRAITS if field}
    height = as_number(row["身高"], "身高")
    weight = as_number(row["体重"], "体重")
    tc, hdl = values["tc"], values["hdl"]
    if (height is not None and height <= 0) or (weight is not None and weight <= 0):
        raise ValueError("Non-positive height or weight")
    if tc is not None and hdl is not None and not 0 < hdl <= tc:
        raise ValueError("Invalid paired TC and HDL-C")
    values["bmi"] = weight / ((height / 100) ** 2) if height is not None and weight is not None else None
    values["non_hdl"] = tc - hdl if tc is not None and hdl is not None else None
    return values


def align_clinical(clinical_path, matching_path, info_path):
    clinical = id_index(rows_by_header(clinical_path))
    pairs = read_pairs(matching_path)
    info = id_index(rows_by_header(info_path))
    if set(clinical) != set(pairs) or set(clinical) != set(info) or len(clinical) != 60:
        raise ValueError("Clinical, WGBS and matching data contain different participants")
    unique_pairs = {key: index for index, key in enumerate(sorted({
        (r["lung"], r["subclass"]) for r in pairs.values()
    }), 1)}
    if len(unique_pairs) != 30:
        raise ValueError("The archived match file must contain 30 pairs")
    cohort = {}
    matching_sex_disagreements = 0
    for key, c in clinical.items():
        p, w = pairs[key], info[key]
        gdm = require_number(c, "diabetes")
        sex = require_number(c, "sex1")
        if not (gdm in {0, 1} and sex in {1, 2} and w["Diagnosis"] in {"GDM", "Control"}):
            raise ValueError("Unexpected group or sex code")
        if not (gdm == (w["Diagnosis"] == "GDM") == require_number(p, "gdm")
                and w["Sex"] == {1: "M", 2: "F"}[sex]
                and p["sex"] in {"男", "女"}
                and require_number(p, "age") == require_number(w, "Age")):
            raise ValueError("Clinical, WGBS or matching cohort code differs")
        matching_sex_disagreements += int(p["sex"] != {1: "男", 2: "女"}[sex])
        age, bmi = (require_number(c, field) for field in ("VAR7", "PBMI"))
        if not all(math.isclose(x, y, rel_tol=1e-10, abs_tol=1e-8) for x, y in (
            (age, require_number(w, "VAR7")), (bmi, require_number(w, "PBMI")),
            (age, require_number(p, "maternal_age")), (bmi, require_number(p, "pre_bmi")),
            (require_number(c, "PC1"), require_number(w, "PC1")),
            (require_number(c, "PC2"), require_number(w, "PC2")),
        )):
            raise ValueError("Maternal age or BMI differs across sources")
        cohort[key] = {
            "gdm": int(gdm), "male": int(sex == 1),
            "pair": unique_pairs[(p["lung"], p["subclass"])],
            "maternal_age": age, "pre_bmi": bmi,
            "pc1": require_number(c, "PC1"), "pc2": require_number(c, "PC2"),
            **phenotype_values(c),
        }
    for pair in unique_pairs.values():
        labels = sorted(row["gdm"] for row in cohort.values() if row["pair"] == pair)
        if labels != [0, 1]:
            raise ValueError("Each archived matched pair requires one per exposure group")
    return cohort, matching_sex_disagreements


def main(args):
    cohort, matching_sex_disagreements = align_clinical(args.clinical, args.matching, args.wgbs)
    region_maps = get_regions(args.dmr_audit)
    forest = rows_by_header(args.project / "森林图.xlsx")
    results, historical, audit_rows, mss_summary = [], [], [], []

    for stratum, (suffix, legacy_suffix, group_label, fig_group, n_expected) in STRATA.items():
        scores = id_index(rows_by_header(args.project / f"DMR_mean_{suffix}.xlsx"))
        expected_keys = {key for key, row in cohort.items()
                         if stratum == "overall" or row["male"] == (stratum == "boys")}
        if set(scores) != expected_keys or len(scores) != n_expected:
            raise ValueError(f"{stratum}: the DMR score table cohort differs from clinical records")
        regions = region_maps[group_label]
        if set(regions) != {k for k in next(iter(scores.values())) if k.startswith("chr")}:
            raise ValueError(f"{stratum}: score and audited Table 2 DMR columns differ")
        centers, scales = {}, {}
        for name, (sign, gene, chrom, start, end) in regions.items():
            v = [require_number(row, name) for row in scores.values()]
            if any(x < 0 or x > 1 for x in v) or st.stdev(v) == 0:
                raise ValueError(f"{stratum}: invalid DMR methylation proportions")
            centers[name], scales[name] = st.mean(v), st.stdev(v)
            audit_rows.append(dict(stratum=stratum, gene=gene, chrom=chrom,
                                   start=start, end=end, score_direction=sign))
        abs_differences, raw_values, formula_values, exposures = [], [], [], []
        for key, row in scores.items():
            archival = require_number(row, "MRS")
            methyl = {name: require_number(row, name) for name in regions}
            raw_rebuilt = st.mean(methyl[n] * regions[n][0] for n in regions)
            manuscript = st.mean((methyl[n] - centers[n]) / scales[n] * regions[n][0]
                                 for n in regions)
            abs_differences.append(abs(raw_rebuilt - archival))
            raw_values.append(archival)
            formula_values.append(manuscript)
            participant = cohort[key]
            exposures.append(participant["gdm"])
            results.append({"stratum": stratum, "archived_mss": archival,
                            "manuscript_mss": manuscript, **participant})
        mss_summary.append(dict(
            stratum=stratum, n=n_expected, n_gdm=sum(exposures),
            regions=len(regions), signed_raw_max_difference=max(abs_differences),
            archived_mean=st.mean(raw_values), archived_sd=st.stdev(raw_values),
            manuscript_sd=st.stdev(formula_values),
            score_correlation=st.correlation(raw_values, formula_values),
            gdm_correlation_archived=st.correlation(exposures, raw_values),
            gdm_correlation_manuscript=st.correlation(exposures, formula_values),
        ))

        legacy = rows_by_header(args.project / f"MRS-表型-{legacy_suffix}.xlsx")
        expected_forest = {r["Trait"]:r for r in forest if r["Sex"] == fig_group}
        if {r["phenotype"] for r in legacy} != LEGACY_LABELS.keys() or len(legacy) != 22:
            raise ValueError(f"{stratum}: unexpected historical testing family")
        for row in legacy:
            trait = row["phenotype"]
            f = expected_forest.get(trait)
            if f and any(abs(row[a] - f[b]) > 1e-12 for a, b in (
                ("estimate", "Beta"), ("p_value", "p_value"), ("ci_lower", "LowerCI"),
                ("ci_upper", "UpperCI"), ("fdr", "fdr"),
            )):
                raise ValueError(f"{stratum}: historical output differs from the Figure 4A table")
            historical.append(dict(
                stratum=stratum, trait=LEGACY_LABELS[trait], archive_beta=row["estimate"],
                archive_lcl=row["ci_lower"], archive_ucl=row["ci_upper"],
                archive_p=row["p_value"], archive_q=row["fdr"],
                figure_4a=int(f is not None),
            ))

    args.out.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out / "model_inputs.tsv", results)
    write_tsv(args.out / "cohort_audit.tsv", [dict(
        n=len(cohort), gdm=sum(r["gdm"] for r in cohort.values()),
        pairs=len({r["pair"] for r in cohort.values()}),
        matching_sex_disagreements=matching_sex_disagreements,
    )])
    write_tsv(args.out / "archived_results.tsv", historical)
    write_tsv(args.out / "score_audit.tsv", mss_summary)
    write_tsv(args.out / "score_regions.tsv", audit_rows)
    write_tsv(args.out / "traits.tsv", [
        dict(trait=key, archive_label=label,
             source=field or {"bmi": "体重/(身高/100)^2", "non_hdl": "总胆固醇－高密度脂蛋白胆固醇"}[key],
             label_zh=cn, unit=unit, is_metabolic=int(i < 11))
        for i, (key, label, field, cn, unit) in enumerate(TRAITS)
    ])
    print("Aligned 60 unique children and 30 archived pairs. Verified labels and 38 score regions.")
    for row in mss_summary:
        print(row["stratum"], "archived minus signed raw MSS maximum absolute difference:",
              f'{row["signed_raw_max_difference"]:.3g}')


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "clinical", "matching", "wgbs", "dmr_audit", "out"):
        parser.add_argument(name, type=Path)
    main(parser.parse_args())