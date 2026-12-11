"""Score every BRCA1 missense variant tested in the lab with three cheap predictors,
and measure how well each one picks out the variants that broke BRCA1.

Writes results/summary.json, results/variants.csv, results/*.png and site/index.html.
"""
import json
import pathlib

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from foldlab.core import (BLOSUM62, FUNC_CUT, LOF_CUT, auroc, bootstrap_ci,  # noqa: E402
                          coding_effect, read_fasta, read_plddt, sge_class, translate)

ROOT = pathlib.Path(__file__).parent
DATA, RES, SITE = ROOT / "data", ROOT / "results", ROOT / "site"

# Domain boundaries from UniProt P38398 annotations.
DOMAINS = {"RING (1-109)": (1, 109), "BRCT (1642-1855)": (1642, 1855)}


def domain_of(res):
    for name, (a, b) in DOMAINS.items():
        if a <= res <= b:
            return name
    return "other"


def load():
    cds = read_fasta(DATA / "cds.fa")
    protein = translate(cds)
    sge = pd.read_csv(DATA / "sge.csv")
    rows = []
    for hgvs, score, rna in zip(sge.hgvs_nt, sge.score, sge.score_rna):
        eff = coding_effect(hgvs, cds)
        if eff is None or pd.isna(score):
            continue
        kind, res, ref, alt = eff
        rows.append(dict(hgvs_nt=hgvs.split(":")[1], kind=kind, residue=res, ref=ref, alt=alt,
                         sge_score=score, rna_score=rna))
    v = pd.DataFrame(rows)
    plddt = read_plddt(DATA / "AF-P38398-F1-model_v6.pdb")
    am = pd.read_csv(DATA / "AF-P38398-F1-aa-substitutions.csv")
    am_map = dict(zip(am.protein_variant, am.am_pathogenicity))
    # Sanity check: the AlphaFold model and RefSeq protein are the same sequence length.
    assert max(plddt) == len(protein.rstrip("*")), (max(plddt), len(protein))
    v["plddt"] = v.residue.map(plddt)
    v["alphamissense"] = [am_map.get(f"{r}{p}{a}") for r, p, a in zip(v.ref, v.residue, v.alt)]
    v["blosum62"] = [BLOSUM62.get((r, a)) for r, a in zip(v.ref, v.alt)]
    v["sge_class"] = v.sge_score.map(sge_class)
    v["domain"] = v.residue.map(domain_of)
    return v, protein


def evaluate(df, label):
    """AUROC for each predictor, oriented so higher = more likely to break the protein."""
    y = (df.sge_class == "LOF").astype(int).values
    preds = {
        "AlphaFold confidence (pLDDT)": df.plddt.values,
        "AlphaMissense": df.alphamissense.values,
        "BLOSUM62 (negated)": -df.blosum62.values,
    }
    out = {"subset": label, "n": int(len(df)), "n_lof": int(y.sum()), "predictors": {}}
    for name, s in preds.items():
        lo, hi = bootstrap_ci(s, y)
        out["predictors"][name] = {"auroc": round(auroc(s, y), 3),
                                   "ci95": [round(lo, 3), round(hi, 3)]}
    return out


def main():
    RES.mkdir(exist_ok=True)
    SITE.mkdir(exist_ok=True)
    v, protein = load()
    counts = v.kind.value_counts().to_dict()
    mis = v[v.kind == "missense"].copy()
    assert mis.alphamissense.notna().all(), "AlphaMissense missing a variant"
    clear = mis[mis.sge_class != "INT"]

    # Splicing check: a missense change that lowers RNA levels may break BRCA1 by
    # messing up splicing, not by changing the protein. Flag those using the SGE RNA score.
    lof = clear[clear.sge_class == "LOF"]
    rna_low = lof[lof.rna_score < -1.0]  # RNA at less than half of normal (log2 < -1)

    results = {
        "inputs": {"coding_snvs": int(len(v)), "by_kind": {k: int(n) for k, n in counts.items()},
                   "missense": int(len(mis)),
                   "missense_by_class": mis.sge_class.value_counts().to_dict(),
                   "cutoffs": {"FUNC_above": FUNC_CUT, "LOF_below": LOF_CUT},
                   "residues_covered": int(mis.residue.nunique()),
                   "missense_by_domain": mis.domain.value_counts().to_dict()},
        "all": evaluate(clear, "all missense, FUNC vs LOF"),
        "by_domain": [evaluate(clear[clear.domain == d], d) for d in DOMAINS
                      if (clear.domain == d).sum() > 0],
        "plddt_of_lof_missense": {"median": float(lof.plddt.median()),
                                  "share_above_70": round(float((lof.plddt > 70).mean()), 3)},
        "plddt_of_func_missense": {
            "median": float(clear[clear.sge_class == "FUNC"].plddt.median()),
            "share_above_70": round(float((clear[clear.sge_class == "FUNC"].plddt > 70).mean()), 3)},
        "lof_missense_with_low_rna": {"n": int(len(rna_low)), "of": int(len(lof)),
                                      "variants": rna_low.hgvs_nt.tolist()},
    }
    # Where does each predictor go wrong? Top 'confident misses': LOF variants AlphaMissense calls benign.
    miss = lof[lof.alphamissense < 0.34].sort_values("alphamissense")
    results["lof_called_benign_by_alphamissense"] = {
        "n": int(len(miss)), "of": int(len(lof)),
        "examples": [f"{r.ref}{r.residue}{r.alt} ({r.hgvs_nt}, AM {r.alphamissense:.2f}, "
                     f"RNA {r.rna_score:.2f})" for r in miss.head(10).itertuples()]}
    results["lof_called_benign_by_alphamissense"]["n_low_rna"] = int((miss.rna_score < -1.0).sum())
    # Same benchmark with the likely-splicing variants taken out.
    protein_only = clear[~clear.hgvs_nt.isin(rna_low.hgvs_nt)]
    results["all_without_low_rna_lof"] = evaluate(
        protein_only, "missense, FUNC vs LOF, low-RNA LOF removed")
    fp = clear[(clear.sge_class == "FUNC") & (clear.alphamissense >= 0.564)]
    results["func_called_pathogenic_by_alphamissense"] = {
        "n": int(len(fp)), "of": int((clear.sge_class == "FUNC").sum())}

    mis.to_csv(RES / "variants.csv", index=False)
    (RES / "summary.json").write_text(json.dumps(results, indent=2))
    plot(mis, clear, results)
    write_site(results)
    print(json.dumps(results, indent=2))


def plot(mis, clear, results):
    colors = {"FUNC": "#4a7fb0", "INT": "#b0b0b0", "LOF": "#c8553d"}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), gridspec_kw={"width_ratios": [1, 1]})
    for i, (dname, (a, b)) in enumerate(DOMAINS.items()):
        ax = axes[i]
        sub = mis[mis.domain == dname]
        for cls in ["FUNC", "INT", "LOF"]:
            s = sub[sub.sge_class == cls]
            ax.scatter(s.residue, s.sge_score, s=9, c=colors[cls], label=cls, alpha=0.8)
        ax2 = ax.twinx()
        res = sorted(sub.residue.unique())
        ax2.plot(res, [sub[sub.residue == r].plddt.iloc[0] for r in res], c="black", lw=1)
        ax2.set_ylim(0, 100)
        ax2.set_ylabel("AlphaFold confidence (pLDDT)")
        ax.set_title(f"BRCA1 {dname}")
        ax.set_xlabel("residue")
        ax.set_ylabel("lab function score (SGE)")
        ax.axhline(LOF_CUT, ls=":", c="#c8553d", lw=0.8)
        if i == 0:
            ax.legend(loc="lower left", fontsize=8)
    fig.tight_layout()
    fig.savefig(RES / "domains.png", dpi=130)
    fig.savefig(SITE / "domains.png", dpi=130)
    plt.close(fig)


def write_site(r):
    def row(ev):
        cells = "".join(f"<td>{p['auroc']:.3f} <span class=ci>({p['ci95'][0]:.2f}–{p['ci95'][1]:.2f})</span></td>"
                        for p in ev["predictors"].values())
        return f"<tr><td>{ev['subset']}</td><td>{ev['n']} ({ev['n_lof']} broken)</td>{cells}</tr>"

    heads = "".join(f"<th>{k}</th>" for k in r["all"]["predictors"])
    rows = (row(r["all"]) + "".join(row(e) for e in r["by_domain"])
            + row(r["all_without_low_rna_lof"]))
    lof_b = r["lof_called_benign_by_alphamissense"]
    examples = "".join(f"<li><code>{e}</code></li>" for e in lof_b["examples"])
    html = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Fold vs lab: BRCA1</title>
<style>
body{{font:16px/1.55 system-ui,sans-serif;max-width:860px;margin:2rem auto;padding:0 1rem;color:#222}}
table{{border-collapse:collapse;width:100%;margin:1rem 0}}td,th{{border-bottom:1px solid #ddd;padding:.4rem;text-align:left;font-size:14px}}
.ci{{color:#777;font-size:12px}}img{{max-width:100%}}code{{font-size:13px}}.note{{background:#f5f5f0;padding:.6rem 1rem;border-left:3px solid #aaa}}
</style></head><body>
<h1>Fold vs lab: do cheap predictions match what broke BRCA1 in the lab?</h1>
<p>BRCA1 is a gene that repairs broken DNA. When it stops working, tumours lose a repair pathway
(homologous recombination). In 2018, Findlay and colleagues edited {r['inputs']['coding_snvs']:,} single-letter
changes into BRCA1's coding regions in human cells and measured which ones killed its function.
I used their {r['inputs']['missense']:,} missense changes (ones that swap one amino acid) as ground truth
and asked how well three quick predictors rank them.</p>
<p class=note>All numbers on this page come from <code>python run.py</code> on public data. AUROC: 1.0 means the
predictor ranks every broken variant above every working one; 0.5 is a coin flip. Brackets are 95% bootstrap intervals.</p>
<table><tr><th>Variants</th><th>n</th>{heads}</tr>{rows}</table>
<img src="domains.png" alt="Lab function scores per residue with AlphaFold confidence overlaid">
<h2>Where the best predictor misses</h2>
<p>AlphaMissense calls {lof_b['n']} of the {lof_b['of']} lab-broken missense variants "likely benign".
{lof_b['n_low_rna']} of those {lof_b['n']} also cut BRCA1's RNA to under half of normal, compared with
{r['lof_missense_with_low_rna']['n']} of all {r['lof_missense_with_low_rna']['of']} broken missense variants.
Low RNA points to a splicing problem, which a model that only looks at the protein can't see.
It also flags {r['func_called_pathogenic_by_alphamissense']['n']} of {r['func_called_pathogenic_by_alphamissense']['of']} working variants as "likely pathogenic".
The lowest-scored misses:</p>
<ul>{examples}</ul>
<p>Data: MaveDB urn:mavedb:00000097-0-2 (CC0), AlphaFold DB P38398 v6, AlphaMissense via AlphaFold DB, RefSeq NM_007294.3.</p>
</body></html>"""
    (SITE / "index.html").write_text(html, encoding="utf-8")


if __name__ == "__main__":
    main()
