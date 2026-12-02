#!/usr/bin/env python3
import gzip, os, re, subprocess
import numpy as np
import pandas as pd

REV = os.environ.get("PONE_REV_DIR", "revisions/PONE_R1_20261201")
BASE = os.environ.get("IBD_PROJECT_ROOT", ".")
MUNGED = f"{REV}/data/munged_reconciled"
OUT = f"{REV}/results/r3_2_intercept"
PY_LDSC = "${CONDA_PREFIX:-/usr/local}/envs/ldsc/bin/python"
LDSC = "${LDSC_DIR:-./software/ldsc}/ldsc.py"
LD = "${IBD_DATA_ROOT:-./data}/00_RawData/Reference/LD_EUR/LDscore/LDscore."
W = "${IBD_DATA_ROOT:-./data}/00_RawData/Reference/LD_EUR/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."
os.makedirs(f"{OUT}/logs", exist_ok=True)

def parse_summary_table(log_path):
    lines = open(log_path).read().splitlines()
    start = None
    for i, ln in enumerate(lines):
        if ln.strip().startswith("Summary of Genetic Correlation Results"):
            start = i + 1
            break
    rows = []
    hdr = lines[start].split()
    for ln in lines[start+1:]:
        if not ln.strip() or ln.strip().startswith("Analysis finished"):
            break
        sp = ln.split()
        if len(sp) >= len(hdr):
            d = dict(zip(hdr, sp))
            rows.append({
                "p1": os.path.basename(d["p1"]).replace(".sumstats.gz", ""),
                "p2": os.path.basename(d["p2"]).replace(".sumstats.gz", ""),
                "rg": float(d["rg"]), "se": float(d["se"]),
                "z": float(d["z"]), "p": float(d["p"]),
                "gcov_int": float(d["gcov_int"]), "gcov_int_se": float("nan") if d["gcov_int_se"]=="NA" else float(d["gcov_int_se"]),
            })
    return pd.DataFrame(rows)

dep_traits = ["MDD_Howard2019", "UKB_LifetimeMDD", "UKB_MDDRecur", "UKB_GPpsy", "UKB_ICD10Dep"]
ibd_traits = ["IBD_FinnGen_R12", "CD_FinnGen_R12", "UC_FinnGen_R12", "IBD_deLange2017", "CD_deLange2017", "UC_deLange2017"]

# Batch per IBD trait: 1 IBD trait against all 5 depression traits in one LDSC call!
all_free, all_zero, all_chisq80 = [], [], []
dep_paths = [f"{MUNGED}/{d}.sumstats.gz" for d in dep_traits]
zeros = ",".join(["0"] * (1 + len(dep_traits)))

for b in ibd_traits:
    b_path = f"{MUNGED}/{b}.sumstats.gz"
    rg_arg = ",".join([b_path] + dep_paths)
    o_f = f"{OUT}/logs/batch_free__{b}"
    o_z = f"{OUT}/logs/batch_zeroint__{b}"
    o_c = f"{OUT}/logs/batch_chisq80__{b}"
    os.path.exists(o_f+".log") or subprocess.run([PY_LDSC, LDSC, "--rg", rg_arg, "--ref-ld-chr", LD, "--w-ld-chr", W, "--out", o_f], check=True)
    os.path.exists(o_z+".log") or subprocess.run([PY_LDSC, LDSC, "--rg", rg_arg, "--intercept-gencov", zeros, "--ref-ld-chr", LD, "--w-ld-chr", W, "--out", o_z], check=True)
    os.path.exists(o_c+".log") or subprocess.run([PY_LDSC, LDSC, "--rg", rg_arg, "--chisq-max", "80", "--ref-ld-chr", LD, "--w-ld-chr", W, "--out", o_c], check=True)
    all_free.append(parse_summary_table(o_f + ".log"))
    all_zero.append(parse_summary_table(o_z + ".log"))
    all_chisq80.append(parse_summary_table(o_c + ".log"))

df_f = pd.concat(all_free, ignore_index=True).rename(columns={"p1": "ibd_trait", "p2": "dep_trait"})
df_f["gcov_int_z_free"] = df_f["gcov_int"] / df_f["gcov_int_se"]
df_z = pd.concat(all_zero, ignore_index=True).rename(columns={"p1": "ibd_trait", "p2": "dep_trait"})
df_c = pd.concat(all_chisq80, ignore_index=True).rename(columns={"p1": "ibd_trait", "p2": "dep_trait"})
df_c["gcov_int_z_chisq80"] = df_c["gcov_int"] / df_c["gcov_int_se"]

merged = (df_f[["dep_trait", "ibd_trait", "rg", "se", "p", "gcov_int", "gcov_int_se", "gcov_int_z_free"]]
          .rename(columns={"rg": "rg_free", "se": "se_free", "p": "p_free", "gcov_int": "gcov_int_free", "gcov_int_se": "gcov_int_se_free"})
          .merge(df_z[["dep_trait", "ibd_trait", "rg", "se", "p"]].rename(columns={"rg": "rg_zeroint", "se": "se_zeroint", "p": "p_zeroint"}), on=["dep_trait", "ibd_trait"])
          .merge(df_c[["dep_trait", "ibd_trait", "rg", "se", "p", "gcov_int", "gcov_int_z_chisq80"]].rename(columns={"rg": "rg_chisq80", "se": "se_chisq80", "p": "p_chisq80", "gcov_int": "gcov_int_chisq80"}), on=["dep_trait", "ibd_trait"]))
merged["delta_rg_zeroint_minus_free"] = merged["rg_zeroint"] - merged["rg_free"]
merged.to_csv(f"{OUT}/rg_free_vs_zeroint_vs_chisq80_all30.tsv", sep="\t", index=False)
print("=== FINNGEN PAIRS: FREE vs ZERO-INTERCEPT vs CHISQ<=80 ===")
print(merged[merged["ibd_trait"].str.contains("FinnGen")].to_string())

# 2. HM3 build & AF drift audit + FIN LD-score check
frq_dfs = [pd.read_csv(f"${IBD_DATA_ROOT:-./data}/00_RawData/Reference/LD_EUR/1000G_Phase3_frq/1000G.EUR.QC.{c}.frq", sep=r"\s+")[["CHR", "SNP", "A1", "A2", "MAF"]] for c in range(1, 23)]
eur_frq = pd.concat(frq_dfs, ignore_index=True)
hm3_lds = [pd.read_csv(f"${IBD_DATA_ROOT:-./data}/00_RawData/Reference/LD_EUR/LDscore/LDscore.{c}.l2.ldscore.gz", sep=r"\s+")[["CHR", "SNP", "BP", "L2"]] for c in range(1, 23)]
hm3 = pd.concat(hm3_lds, ignore_index=True).merge(eur_frq, on=["CHR", "SNP"], how="left")
hm3_set = set(hm3["SNP"])

fg_rows = []
with gzip.open("${IBD_DATA_ROOT:-./data}/00_RawData/GWAS/IBD/IBD_STRICT_FinnGen_R12.gz", "rt") as fh:
    hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
    col_i = {k: i for i, k in enumerate(hdr)}
    for line in fh:
        sp = line.rstrip("\n").split("\t")
        rs_field = sp[col_i["rsids"]]
        if not rs_field: continue
        for rs in rs_field.split(","):
            if rs in hm3_set:
                fg_rows.append((rs, sp[col_i["chrom"]], int(sp[col_i["pos"]]), sp[col_i["ref"]], sp[col_i["alt"]], float(sp[col_i["af_alt"]])))
fg_hm3 = pd.DataFrame(fg_rows, columns=["SNP", "fg_chr", "fg_pos38", "fg_ref", "fg_alt", "fg_af_alt"]).drop_duplicates("SNP")
m_af = hm3.merge(fg_hm3, on="SNP", how="inner")
m_af["chr_concordant"] = m_af["CHR"].astype(str) == m_af["fg_chr"].astype(str)
same_a1 = (m_af["A1"] == m_af["fg_alt"]) & (m_af["A2"] == m_af["fg_ref"])
flip_a1 = (m_af["A1"] == m_af["fg_ref"]) & (m_af["A2"] == m_af["fg_alt"])
m_af = m_af[same_a1 | flip_a1].copy()
m_af["fg_af_aligned"] = np.where(same_a1[same_a1 | flip_a1], m_af["fg_af_alt"], 1.0 - m_af["fg_af_alt"])
m_af["abs_af_diff"] = (m_af["fg_af_aligned"] - m_af["MAF"]).abs()

af_diag = {
    "n_hm3_matched": len(m_af),
    "n_chr_discordant_38_vs_37": int((~m_af["chr_concordant"]).sum()),
    "prop_chr_concordant": float(m_af["chr_concordant"].mean()),
    "median_abs_af_diff_FIN_vs_EUR": float(m_af["abs_af_diff"].median()),
    "prop_af_diff_gt_0.05": float((m_af["abs_af_diff"] > 0.05).mean()),
    "prop_af_diff_gt_0.10": float((m_af["abs_af_diff"] > 0.10).mean()),
    "prop_af_diff_gt_0.15": float((m_af["abs_af_diff"] > 0.15).mean()),
}
pd.DataFrame([af_diag]).to_csv(f"{OUT}/finngen_hm3_build_and_af_audit.tsv", sep="\t", index=False)
print("=== FinnGen HM3 Build & AF Audit ===")
print(pd.Series(af_diag).to_string())

# Filter |dAF|<=0.10 and re-run FinnGen IBD & UC against all 5 dep traits
keep_af_snps = set(m_af[m_af["chr_concordant"] & (m_af["abs_af_diff"] <= 0.10)]["SNP"])
os.makedirs(f"{OUT}/munged_af_filtered", exist_ok=True)
af_batches = []
for b in ["IBD_FinnGen_R12", "UC_FinnGen_R12"]:
    df_m = pd.read_csv(f"{MUNGED}/{b}.sumstats.gz", sep=r"\s+")
    df_m.loc[~df_m["SNP"].isin(keep_af_snps), ["Z", "N"]] = np.nan
    p_af = f"{OUT}/munged_af_filtered/{b}_dAF0.10.sumstats.gz"
    df_m.to_csv(p_af, sep="\t", index=False, compression="gzip", na_rep="")
    o_af = f"{OUT}/logs/batch_dAF0.10__{b}"
    subprocess.run([PY_LDSC, LDSC, "--rg", ",".join([p_af] + dep_paths), "--ref-ld-chr", LD, "--w-ld-chr", W, "--out", o_af], check=True)
    sub_af = parse_summary_table(o_af + ".log")
    sub_af["gcov_int_z"] = sub_af["gcov_int"] / sub_af["gcov_int_se"]
    af_batches.append(sub_af)
df_af_res = pd.concat(af_batches, ignore_index=True)
df_af_res.to_csv(f"{OUT}/finngen_dAF0.10_rg_sensitivity.tsv", sep="\t", index=False)
print("=== |dAF| <= 0.10 Sensitivity ===")
print(df_af_res.to_string())
