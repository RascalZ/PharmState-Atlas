import hashlib
import json
import os
import re
import sys
from itertools import combinations
from pathlib import Path

OUT = Path(__file__).resolve().parent
REPAIR = OUT.parents[1]
PROJECT = REPAIR.parent
os.environ.setdefault("MPLCONFIGDIR", str(OUT / "cache" / "matplotlib"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd


PLAN = OUT.parent / "cross_cancer_state_pilot_20261109/metadata/unit_plan.csv"
R3 = OUT.parent / "r3_cycle_overlap_and_controls_20261120/tables/r3_cycle_unit_pairs.csv"
IDENTITY = PROJECT / "NEW/data/confirmed/GSE173278/pdo_samples.csv"
SOFT = REPAIR / "identity/cells/sources/GSE173278_family.soft.txt"
METHODS = {"ucell_signed": "UCell", "bcs": "Beyondcell"}
VERSIONS = {164: "paired_reduced", 312: "paired_full"}
STUDY = "GSE173278"
SIGNATURE = "sig-21304"


def source_samples():
    records = {}
    for line_number, line in enumerate(SOFT.read_text(encoding="utf-8-sig").splitlines(), 1):
        if line.startswith("^SAMPLE = "):
            gsm = line.split(" = ", 1)[1]
            assert gsm not in records
            records[gsm] = {"soft_line": line_number}
        elif line.startswith("!Sample_title = "):
            records[gsm]["title"] = line.split(" = ", 1)[1]
        elif line.startswith("!Sample_characteristics_ch1 = "):
            key, _, value = line.split(" = ", 1)[1].partition(": ")
            records[gsm][key] = value
    return records


def assemble_units():
    plan = pd.read_csv(PLAN).query("dataset_id == @STUDY").copy()
    identities = pd.read_csv(IDENTITY).query("dataset_id == @STUDY")
    effects = pd.read_csv(R3, float_precision="round_trip").query(
        "dataset_id == @STUDY and signature_id == @SIGNATURE and signature_source == 'CTRP'"
    )
    assert plan.gsm.is_unique and plan.unit_id.is_unique and identities.gsm_accession.is_unique
    assert not effects.duplicated(["unit_id", "method"]).any()
    assert not effects.duplicated(["gsm", "method"]).any()
    assert set(effects.method) == set(METHODS)
    primary = plan.stratum.eq("GBM173_primary_firstgen")
    assert primary.equals(plan.is_main) and primary.equals(plan.patient_condition.eq("primary"))
    assert plan.condition_detail.str.startswith("first generation,").all()
    assert set(effects.gsm) == set(plan.loc[primary, "gsm"])
    assert effects.groupby("gsm").method.nunique().eq(len(METHODS)).all()

    author = source_samples()
    plan = plan.merge(identities[["gsm_accession", "patient_id", "source_specimen_label",
                                 "source_subject_label", "source_title", "geo_sample_start_line",
                                 "cell_count"]], left_on="gsm", right_on="gsm_accession",
                      how="left", validate="one_to_one")
    for row in plan.itertuples():
        source = author[row.gsm]
        assert row.source_title == source["title"]
        assert row.source_subject_label == source["patient id"]
        assert row.patient_condition == source["tumour type"]
        assert source["sample type"] == "organoid"
        assert row.source_specimen == row.source_specimen_label
        assert row.donor_id == f"{STUDY}::{row.patient_id}"
        assert row.n_cells == row.cell_count
        assert row.geo_sample_start_line == source["soft_line"]

    ids = plan.source_title.str.extract(r"^(JK\d+_reg[12])_org_(\S+) \[scRNA-seq\]$")
    assert ids[0].equals(plan.source_specimen) and ids[1].notna().all()
    plan["region"] = ids[0].str[-1].astype(int)
    plan["author_culture_number"] = ids[1]
    plan["culture_label_status"] = "numbered_explant"
    plan["culture_id"] = plan.source_specimen + "_org_" + ids[1]
    splits = ids[1].str.fullmatch(r"\d+\.\d+")
    pools = ids[1].str.endswith("mix")
    variants = ids[1].str.contains("_")
    assert (ids[1].str.isdecimal() | splits | pools | variants).all()
    plan.loc[splits, "culture_label_status"] = "indexed_split_candidate_no_archived_culture_fit"
    plan.loc[splits, "culture_id"] = (plan.source_specimen + "_org_" + ids[1].str.split(".", regex=False).str[0])[splits]
    plan.loc[pools, "culture_label_status"] = "pooled_explants_no_separate_effect"
    plan.loc[variants, "culture_label_status"] = "replicate_suffix_without_separate_culture_proof"
    assert not plan.loc[plan.culture_label_status.eq("numbered_explant"), "culture_id"].duplicated().any()

    plan = plan.merge(pd.DataFrame({"method": list(METHODS)}), how="cross")
    keys = ["dataset_id", "donor_id", "unit_id", "gsm", "method"]
    units = plan.merge(effects, on=keys, how="left", validate="one_to_one", indicator=True)
    assert (units._merge.eq("both") == units.is_main).all()
    assert units.loc[units.is_main, "n_registered"].eq(units.loc[units.is_main, "n_cells"]).all()
    units = units.rename(columns={"_merge": "archive_join"})
    units["eligible_164"] = (units.is_main & units.reduced_effect.notna()
                             & units.culture_label_status.eq("numbered_explant"))
    common = units.groupby("unit_id").eligible_164.transform("sum").eq(len(METHODS))
    units["in_main"] = common
    units["in_one_method_only"] = units.groupby("unit_id").eligible_164.transform("sum").eq(1)
    units["coverage_reason"] = units.reduced_reason.fillna("")
    no_archive = ~units.is_main
    units.loc[no_archive, "coverage_reason"] = (
        "recurrent_outside_primary_stratum" + units.loc[no_archive, "pre_score_hold"].fillna("").map(
            lambda reason: f";{reason}" if reason else ""
        )
    )
    unresolved = units.is_main & ~units.culture_label_status.eq("numbered_explant")
    units.loc[unresolved, "coverage_reason"] = (
        units.loc[unresolved, "culture_label_status"] + ";" + units.loc[unresolved, "coverage_reason"]
    ).str.rstrip(";")
    units.loc[units.eligible_164 & ~common, "coverage_reason"] = "other_method_HOLD"
    assert units.loc[~units.eligible_164, "coverage_reason"].ne("").all()
    assert units.loc[common, "pair_status"].eq("PAIRED").all()
    assert units.loc[common, "support_relation"].eq("identical").all()
    assert units.loc[common, "paired_reduced"].eq(units.loc[common, "reduced_effect"]).all()
    assert units.loc[common, "paired_full"].eq(units.loc[common, "full_effect"]).all()
    for arm in ("S", "R"):
        for version in ("full", "reduced"):
            assert units.loc[common, f"paired_{arm}"].eq(units.loc[common, f"{version}_support_{arm}"]).all()
    return units.sort_values(["patient_condition", "patient_id", "region", "source_title", "method"])


def direction(value):
    if pd.isna(value):
        return "HOLD"
    if value == 0:
        return "zero"
    return "lower" if value < 0 else "higher"


def near_zero(value):
    return pd.notna(value) and 0 < abs(value) < .01


def summarize(units):
    regions, within, leave_one, coverage = [], [], [], []
    for (condition, donor, region), entries in units.groupby(["patient_condition", "patient_id", "region"]):
        unique = entries.drop_duplicates("gsm")
        coverage.append({
            "condition": condition, "donor": donor, "region": region,
            "source_specimen": unique.source_specimen.iloc[0], "registered_GSMs_n": len(unique),
            "registered_GSMs": "|".join(unique.gsm), "common_cultures_n": int(unique.in_main.sum()),
            **{f"{method}_eligible_n": int(entries.loc[entries.method.eq(method), "eligible_164"].sum())
               for method in METHODS},
            "HOLD_GSM_methods": "|".join(
                f"{row.gsm}/{row.method}: {row.coverage_reason}" for row in entries.itertuples()
                if not row.eligible_164
            ),
        })

    primary = units[units.is_main]
    main = primary[primary.in_main]
    for (donor, method), registered in primary.groupby(["patient_id", "method"]):
        relevant = main[(main.patient_id == donor) & (main.method == method)]
        for version, column in VERSIONS.items():
            for region in (1, 2):
                group = relevant[relevant.region.eq(region)]
                source = registered[registered.region.eq(region)]
                distances = []
                for a, b in combinations(group.itertuples(), 2):
                    absolute = abs(getattr(a, column) - getattr(b, column))
                    distances.append(absolute)
                    within.append(dict(donor=donor, method=method, version=version, region=region,
                                       gsm_a=a.gsm, gsm_b=b.gsm, absolute_difference=absolute))
                value = group[column].mean()
                regions.append(dict(
                    donor=donor, method=method, version=version, region=region,
                    source_specimen=source.source_specimen.iloc[0] if len(source) else "",
                    n_cultures=len(group), gsms="|".join(group.gsm),
                    n_high=int(group.paired_S.sum()) if len(group) else None,
                    n_low=int(group.paired_R.sum()) if len(group) else None,
                    effect=value, direction=direction(value), near_zero_nonzero=near_zero(value),
                    within_pairs=len(distances), within_abs_min=min(distances, default=None),
                    within_abs_max=max(distances, default=None),
                    reason="" if len(group) else "no_common_eligible_culture" if len(source) else "no_registered_region",
                ))
                if len(group) < 2:
                    continue
                other = relevant[relevant.region.ne(region)]
                for removed in group.itertuples():
                    remaining = group[group.gsm.ne(removed.gsm)]
                    adjusted = remaining[column].mean()
                    counterpart = other[column].mean()
                    gap_before = (value - counterpart) * (1 if region == 2 else -1)
                    gap_after = (adjusted - counterpart) * (1 if region == 2 else -1)
                    leave_one.append(dict(
                        donor=donor, method=method, version=version, region=region, removed_gsm=removed.gsm,
                        retained_gsms="|".join(remaining.gsm), other_gsms="|".join(other.gsm),
                        n_region=len(remaining), n_other=len(other), effect_before=value,
                        effect_after=adjusted, other_effect=counterpart,
                        absolute_region_gap=abs(gap_after), region2_minus_region1_before=gap_before,
                        region2_minus_region1_after=gap_after,
                        regional_order_changed=direction(gap_before) != direction(gap_after) if len(other) else None,
                        direction_changed=direction(adjusted) != direction(value),
                        near_zero_after=near_zero(adjusted), pair_status="PAIRED" if len(other) else "HOLD",
                    ))

    region_table = pd.DataFrame(regions)
    pairs = []
    for (donor, method, version), entries in region_table.groupby(["donor", "method", "version"]):
        first, second = list(entries.sort_values("region").itertuples())
        paired = pd.notna(first.effect) and pd.notna(second.effect)
        neg = int(first.effect < 0) + int(second.effect < 0) if paired else None
        pairs.append(dict(
            donor=donor, method=method, version=version, pair_status="PAIRED" if paired else "HOLD",
            region1_effect=first.effect, region2_effect=second.effect,
            region1_n=first.n_cultures, region2_n=second.n_cultures,
            region1_status=first.direction, region2_status=second.direction,
            region1_near_zero=first.near_zero_nonzero, region2_near_zero=second.near_zero_nonzero,
            raw_sign_agreement=(first.direction == second.direction) if paired else None,
            pair_has_zero=any(entry.direction == "zero" for entry in (first, second)) if paired else None,
            absolute_region_gap=abs(first.effect - second.effect), n_lower_regions=neg,
            region1_within_max=first.within_abs_max, region2_within_max=second.within_abs_max,
        ))
    return region_table, pd.DataFrame(pairs), pd.DataFrame(within), pd.DataFrame(leave_one), pd.DataFrame(coverage)


def draw(main, regions, pairs):
    donors = sorted(main.patient_id.unique())
    colors = {1: "#007B82", 2: "#A13C68"}
    markers = {1: "o", 2: "s"}
    xmin = min(main[column].min() for column in VERSIONS.values()) - .023
    xmax = max(.026, max(main[column].max() for column in VERSIONS.values()) + .023)
    mpl_style = {"font.family": "DejaVu Sans", "font.size": 10, "pdf.fonttype": 42,
                 "axes.spines.right": False, "axes.spines.top": False, "axes.spines.left": False,
                 "axes.edgecolor": "#93A1AA", "text.color": "#152A38", "axes.labelcolor": "#152A38",
                 "xtick.color": "#334B58", "ytick.color": "#334B58"}
    with matplotlib.rc_context(mpl_style):
        fig, axes = plt.subplots(2, 2, sharex=True, figsize=(9.5, 6.8))
        fig.subplots_adjust(left=.12, right=.975, top=.795, bottom=.15, hspace=.42, wspace=.22)
        fig.text(.12, .951, "Erlotinib signature and cycle RNA across GBM sampling regions",
                 fontsize=15, fontweight="bold")
        pair_count = pairs[(pairs.version == 164) & pairs.pair_status.eq("PAIRED")].donor.nunique()
        fig.text(.12, .907, f"GSE173278  |  first-generation primary explants  |  {main.gsm.nunique()} cultures, "
                 f"{len(donors)} donors, {pair_count} region pairs",
                 fontsize=10, color="#415966")
        handles = [Line2D([], [], marker=markers[k], ls="None", color=colors[k], label=f"Region {k} mean")
                   for k in colors]
        handles.append(Line2D([], [], marker="o", ls="None", markerfacecolor="white", markersize=4,
                              color="#415966", label="Individual culture"))
        fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.112, .882), frameon=False, ncol=3)
        for row, (version, column) in enumerate(VERSIONS.items()):
            for col, (method, label) in enumerate(METHODS.items()):
                ax = axes[row, col]
                frame = regions[(regions.method == method) & (regions.version == version)]
                ax.set_title(f"{label} · {version} cycle genes", loc="left", fontweight="bold", fontsize=11)
                ax.axvspan(-.01, .01, color="#EEF1F4", lw=0, zorder=0)
                ax.axvline(0, color="#5C7280", lw=.9, ls="--", zorder=1)
                ax.grid(axis="x", color="#E0E7EB", lw=.6, zorder=0)
                ax.set(xlim=(xmin, xmax), ylim=(len(donors)-.5, -.5), yticks=range(len(donors)), yticklabels=donors)
                ax.tick_params(axis="y", length=0)
                for y, donor in enumerate(donors):
                    d = frame[frame.donor.eq(donor)].sort_values("region")
                    vals = pairs[(pairs.donor == donor) & (pairs.method == method) & (pairs.version == version)].iloc[0]
                    ax.axhline(y+.5, color="#EDF1F4", lw=.7, zorder=0)
                    if vals.pair_status == "PAIRED":
                        ax.plot(d.effect, [y-.15, y+.15], color="#708591", lw=1.0, zorder=2)
                    for region in d.itertuples():
                        ypos = y + (-.15 if region.region == 1 else .15)
                        if pd.isna(region.effect):
                            ax.text(.97, ypos, f"R{region.region} HOLD", color="#556B77", fontsize=8,
                                    ha="right", va="center", transform=ax.get_yaxis_transform())
                            continue
                        color, marker = colors[region.region], markers[region.region]
                        raw = main[(main.patient_id == donor) & (main.method == method)
                                   & (main.region == region.region)][column]
                        if len(raw) > 1:
                            ax.scatter(raw, [ypos]*len(raw), s=25, marker=marker, facecolor="white",
                                       edgecolor=color, linewidth=.9, zorder=3)
                        ax.scatter(region.effect, ypos, s=48, marker=marker, color=color,
                                   edgecolor="white", linewidth=.65, zorder=4)
        fig.supxlabel("Depth-adjusted cycle RNA score difference (signature high − low)", x=.55, y=.067, fontsize=11)
        fig.text(.12, .022, "Shading marks |difference| < 0.01. Region numbers refer to sampling within each donor.",
                 fontsize=9, color="#415966")
        for suffix in ("png", "pdf"):
            fig.savefig(OUT / "figures" / f"gbm_erlotinib_regions.{suffix}", dpi=300, facecolor="white")
        plt.close(fig)


def run():
    tables = OUT / "tables"
    for directory in (tables, OUT / "figures", OUT / "checks"):
        directory.mkdir(parents=True, exist_ok=True)
    units = assemble_units()
    regions, pairs, within, leave_one, coverage = summarize(units)
    main = units[units.in_main].copy()
    for version, column in VERSIONS.items():
        main[f"direction_{version}"] = main[column].map(direction)
        main[f"near_zero_{version}"] = main[column].map(near_zero)
    columns = ["dataset_id", "signature_id", "signature_source", "patient_id", "patient_condition",
               "stratum", "source_specimen", "region", "author_culture_number", "culture_id",
               "culture_label_status", "source_title", "geo_sample_start_line", "gsm", "unit_id", "method",
               "n_cells", "pre_score_hold", "archive_join", "in_main", "in_one_method_only", "eligible_164",
               "reduced_effect", "full_effect", "reduced_support_S", "reduced_support_R",
               "full_support_S", "full_support_R", "reduced_reason", "full_reason", "pair_reason",
               "coverage_reason", "support_relation", "paired_reduced", "paired_full", "paired_S", "paired_R",
               "full_plan_id", "reduced_plan_id", "labels_source", "case_source", "support_source"]
    outputs = {
        "unit_coverage": units[columns], "region_coverage": coverage,
        "common_unit_effects": main[columns + ["direction_164", "direction_312", "near_zero_164", "near_zero_312"]],
        "method_only_units": units.loc[units.in_one_method_only, columns],
        "special_culture_records": units.loc[units.culture_label_status.ne("numbered_explant"), columns],
        "region_effects": regions, "donor_region_pairs": pairs, "within_region_culture_differences": within,
        "leave_one_culture_out": leave_one,
    }
    for name, frame in outputs.items():
        frame.to_csv(tables / f"{name}.csv", index=False, encoding="utf-8-sig")

    # Reconstruct the plotted region means directly from the archived GSM rows.
    archived = pd.read_csv(R3, float_precision="round_trip").query(
        "dataset_id == @STUDY and signature_id == @SIGNATURE and signature_source == 'CTRP'"
    )
    for row in regions[regions.n_cultures.gt(0)].itertuples():
        source = archived[archived.gsm.isin(row.gsms.split("|")) & archived.method.eq(row.method)]
        assert len(source) == row.n_cultures and abs(source[VERSIONS[row.version]].mean() - row.effect) < 1e-12
        assert (source.paired_S.sum(), source.paired_R.sum()) == (row.n_high, row.n_low)
    draw(main, regions, pairs)
    primary = pairs[(pairs.version == 164) & (pairs.method == "ucell_signed")]
    common_units = main.gsm.nunique()
    common_donors = main.patient_id.nunique()
    paired = primary.loc[primary.pair_status.eq("PAIRED"), "donor"].tolist()
    source_paths = [PLAN, R3, IDENTITY, SOFT, REPAIR / "current_repair_release.json",
                    REPAIR / "cohort/eligibility_errata_20261104.json"]
    skills = [PROJECT / ".agents/skills" / path for path in (
        "scientific-visualization/SKILL.md", "scientific-visualization/references/publication_guidelines.md",
        "matplotlib/SKILL.md",
    )]
    audit = {
        "scope": "Read-only archived exploratory expression association",
        "scientific_method_gate": "HOLD_FOR_SCIENTIFIC_VALIDATION",
        "primary_registered_gsms": units.loc[units.is_main, "gsm"].nunique(),
        "recurrent_gsms_outside_archive": units.loc[~units.is_main, "gsm"].nunique(),
        "common_cultures": common_units, "common_donors": common_donors, "paired_donors": paired,
        "expected_roster_matches": (common_units, common_donors, len(paired)) == (17, 5, 4),
        "single_region_donors": primary.loc[(primary.region1_n + primary.region2_n > 0)
                                              & primary.pair_status.eq("HOLD"), "donor"].tolist(),
        "replayed_region_points": int(regions.n_cultures.gt(0).sum()),
        "archive_support": "312/164 identical support for each common culture and method; method-specific cell sets",
        "sources": {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in source_paths},
        "skills_sha256": {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in skills},
        "software": {"python": sys.version.split()[0], "pandas": pd.__version__, "matplotlib": matplotlib.__version__},
        "command": f"& '{Path(sys.executable).as_posix()}' -B -X utf8 '{Path(__file__).resolve().as_posix()}'",
    }
    (OUT / "checks" / "verification.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(f"Common cultures={common_units}, donors={common_donors}, pairs={len(paired)}")
    print(pairs.loc[pairs.pair_status.eq("PAIRED")].to_string(index=False))
    print(f"Leave-one-culture checks={len(leave_one)}, direction changes={leave_one.direction_changed.sum()}")


if __name__ == "__main__":
    run()
