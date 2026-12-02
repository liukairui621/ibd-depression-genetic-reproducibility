#!/usr/bin/env python3
import os, sys, subprocess
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from scipy.stats import spearmanr, pearsonr

REV = os.environ.get("PONE_REV_DIR", "revisions/PONE_R1_20261201")
MUNGED = f"{REV}/data/munged_reconciled"
SG_DATA = f"{REV}/data/supergnova"
OUT = f"{REV}/results/r3_4_supergnova"
PY = "${CONDA_PREFIX:-/usr/local}/bin/python3"
SG = f"{REV}/software/SUPERGNOVA/supergnova.py"
BFILE = "${IBD_DATA_ROOT:-./data}/00_RawData/Reference/LD_EUR/1000G_EUR_Phase3_plink/1000G.EUR.QC.@"
LD_CACHE = f"{SG_DATA}/1000G_EUR_QC_hm3_ldscores.pkl"

os.makedirs(f"{SG_DATA}/partition", exist_ok=True)
os.makedirs(f"{SG_DATA}/sumstats_clean", exist_ok=True)
os.makedirs(OUT, exist_ok=True)

blocks = pd.read_csv("${IBD_DATA_ROOT:-./data}/00_RawData/Reference/LAVA/LAVA_blocks_fixed.txt", sep=r"\s+")
for c in range(1, 23):
    sub = blocks[blocks["CHR"] == c][["CHR", "START", "STOP"]].rename(columns={"CHR": "chr", "START": "start", "STOP": "end"})
    sub.to_csv(f"{SG_DATA}/partition/lava_chr{c}.bed", sep="\t", index=False)

for trait in ["MDD_Howard2019", "IBD_FinnGen_R12", "DEP_FinnGen_R12", "IBD_deLange2017"]:
    out_gz = f"{SG_DATA}/sumstats_clean/{trait}.clean.sumstats.gz"
    if not os.path.exists(out_gz):
        df = pd.read_csv(f"{MUNGED}/{trait}.sumstats.gz", sep=r"\s+")
        df = df.dropna(subset=["SNP", "A1", "A2", "Z", "N"])
        df.to_csv(out_gz, sep="\t", index=False, compression="gzip")

# Precompute 1000G.EUR.QC.@ LD scores across ALL union SNPs once so both pairs share exact reference LD scores
if not os.path.exists(LD_CACHE):
    print("Precomputing 1000G.EUR.QC.@ reference LD scores across union SNPs...", flush=True)
    sys.path.insert(0, f"{REV}/software/SUPERGNOVA")
    from ldsc_thin import ldscore
    bims = []
    for c in range(1, 23):
        b = pd.read_csv(BFILE.replace("@", str(c)) + ".bim", sep="\t", header=None, names=["CHR", "SNP", "CM", "BP", "A1", "A2"])
        bims.append(b[["CHR", "SNP", "BP"]])
    all_bim = pd.concat(bims, ignore_index=True)
    ld_all = ldscore(BFILE, all_bim)
    ld_all.to_pickle(LD_CACHE)
    print(f"Saved {len(ld_all)} reference LD scores to {LD_CACHE}", flush=True)

pairs = [
    ("HowardMDD__FinnGenIBD", "MDD_Howard2019", 500199, "IBD_FinnGen_R12", 500348),
    ("FinnGenDEP__deLangeIBD", "DEP_FinnGen_R12", 494164, "IBD_deLange2017", 59957),
]
procs = []
for pair_id, t1, n1, t2, n2 in pairs:
    out_txt = f"{OUT}/{pair_id}_supergnova.txt"
    cmd = [
        PY, SG,
        f"{SG_DATA}/sumstats_clean/{t1}.clean.sumstats.gz",
        f"{SG_DATA}/sumstats_clean/{t2}.clean.sumstats.gz",
        "--N1", str(n1), "--N2", str(n2),
        "--bfile", BFILE,
        "--partition", f"{SG_DATA}/partition/lava_chr@.bed",
        "--thread", "8",
        "--ld-cache", LD_CACHE,
        "--out", out_txt
    ]
    print("Launching:", " ".join(cmd), flush=True)
    procs.append((pair_id, subprocess.Popen(cmd, cwd=f"{REV}/software/SUPERGNOVA")))

for pair_id, p in procs:
    rc = p.wait()
    if rc != 0:
        raise RuntimeError(f"SUPERGNOVA failed for {pair_id} with exit code {rc}")

d1 = pd.read_csv(f"{OUT}/HowardMDD__FinnGenIBD_supergnova.txt", sep=r"\s+")
d2 = pd.read_csv(f"{OUT}/FinnGenDEP__deLangeIBD_supergnova.txt", sep=r"\s+")
b_map = blocks.rename(columns={"CHR": "chr", "START": "start", "STOP": "end"})
d1 = b_map.merge(d1, on=["chr", "start", "end"], how="left")
d2 = b_map.merge(d2, on=["chr", "start", "end"], how="left")

for df in (d1, d2):
    valid = df["p"].notna()
    df["q_within_pair"] = np.nan
    df.loc[valid, "q_within_pair"] = multipletests(df.loc[valid, "p"], method="fdr_bh")[1]

comb_p = pd.concat([d1[["LOC", "p"]].assign(pair=1), d2[["LOC", "p"]].assign(pair=2)]).dropna(subset=["p"])
comb_p["q_pooled"] = multipletests(comb_p["p"], method="fdr_bh")[1]
d1 = d1.merge(comb_p[comb_p["pair"]==1][["LOC", "q_pooled"]], on="LOC", how="left")
d2 = d2.merge(comb_p[comb_p["pair"]==2][["LOC", "q_pooled"]], on="LOC", how="left")

d1.to_csv(f"{OUT}/HowardMDD__FinnGenIBD_supergnova_annotated.tsv", sep="\t", index=False)
d2.to_csv(f"{OUT}/FinnGenDEP__deLangeIBD_supergnova_annotated.tsv", sep="\t", index=False)

merged = d1.merge(d2, on=["LOC", "chr", "start", "end"], suffixes=("_pair1", "_pair2"))
both_est = merged[merged["p_pair1"].notna() & merged["p_pair2"].notna()].copy()
both_est["same_sign_cov"] = np.sign(both_est["rho_pair1"]) == np.sign(both_est["rho_pair2"])
both_est["replicated_q05_within"] = (both_est["q_within_pair_pair1"] < 0.05) & (both_est["q_within_pair_pair2"] < 0.05) & both_est["same_sign_cov"]
both_est["replicated_q05_pooled"] = (both_est["q_pooled_pair1"] < 0.05) & (both_est["q_pooled_pair2"] < 0.05) & both_est["same_sign_cov"]
both_est["replicated_nom_p05"] = (both_est["p_pair1"] < 0.05) & (both_est["p_pair2"] < 0.05) & both_est["same_sign_cov"]
merged.to_csv(f"{OUT}/SUPERGNOVA_reciprocal_merged_2495blocks.tsv", sep="\t", index=False)

r_pear, p_pear = pearsonr(both_est["rho_pair1"], both_est["rho_pair2"])
r_spear, p_spear = spearmanr(both_est["rho_pair1"], both_est["rho_pair2"])
summary = {
    "n_total_blocks": len(blocks),
    "n_estimable_pair1": int(d1["p"].notna().sum()),
    "n_estimable_pair2": int(d2["p"].notna().sum()),
    "n_estimable_both_pairs": len(both_est),
    "n_q05_within_pair1": int((d1["q_within_pair"] < 0.05).sum()),
    "n_q05_within_pair2": int((d2["q_within_pair"] < 0.05).sum()),
    "n_q05_pooled_pair1": int((d1["q_pooled"] < 0.05).sum()),
    "n_q05_pooled_pair2": int((d2["q_pooled"] < 0.05).sum()),
    "n_nom_p05_pair1": int((d1["p"] < 0.05).sum()),
    "n_nom_p05_pair2": int((d2["p"] < 0.05).sum()),
    "n_replicated_q05_within": int(both_est["replicated_q05_within"].sum()),
    "n_replicated_q05_pooled": int(both_est["replicated_q05_pooled"].sum()),
    "n_replicated_nom_p05": int(both_est["replicated_nom_p05"].sum()),
    "prop_same_sign_cov_all_both": float(both_est["same_sign_cov"].mean()),
    "pearson_r_local_gcov": float(r_pear), "pearson_p": float(p_pear),
    "spearman_r_local_gcov": float(r_spear), "spearman_p": float(p_spear),
    "sum_local_gcov_pair1": float(d1["rho"].sum()),
    "sum_local_gcov_pair2": float(d2["rho"].sum()),
}
pd.DataFrame([summary]).to_csv(f"{OUT}/SUPERGNOVA_summary.tsv", sep="\t", index=False)
print("=== SUPERGNOVA SUMMARY ===", flush=True)
print(pd.Series(summary).to_string(), flush=True)
print("=== Block 2449 in SUPERGNOVA ===", flush=True)
print(merged[merged["LOC"] == 2449].to_string(), flush=True)
print("=== Top q<0.10 blocks in either pair ===", flush=True)
top_any = merged[(merged["q_within_pair_pair1"] < 0.10) | (merged["q_within_pair_pair2"] < 0.10)]
print(top_any[["LOC", "chr", "start", "end", "rho_pair1", "corr_pair1", "p_pair1", "q_within_pair_pair1", "rho_pair2", "corr_pair2", "p_pair2", "q_within_pair_pair2"]].to_string(), flush=True)
