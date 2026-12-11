"""
Simulate a sorghum breeding panel for genomic selection (GS).

- 300 inbred lines from 3 subpopulations, 10 chromosomes, ~3,000 SNPs (after a MAF filter)
- Haplotype blocks, so markers are in LD with the genes they track
- Two traits with different genetic architectures:
    grain_yield_t_ha : highly polygenic (500 small-effect loci)
    anthracnose_score: two major QTL + 300 small-effect loci
- Fixed cross-validation folds (5 folds x 5 repetitions), so the R and Python
  pipelines are tested on exactly the same splits

All data are SIMULATED for teaching. True breeding values are saved so the
real accuracy of each model can be checked.

Run from the project folder:  python python/simulate_gs_data.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

rng = np.random.default_rng(20261211)
Path("data").mkdir(exist_ok=True)

# ---- Panel and genome --------------------------------------------------------
subpop_sizes = {"SubpopA": 120, "SubpopB": 100, "SubpopC": 80}
n = sum(subpop_sizes.values())
subpop = np.repeat(list(subpop_sizes), list(subpop_sizes.values()))
lines = [f"L{i:03d}" for i in range(1, n + 1)]
chrom_len_mb = [80.9, 77.7, 74.4, 68.0, 71.9, 61.3, 65.5, 62.7, 59.4, 61.2]
snps_per_chr = 360
Fst, block_mb = 0.15, 1.0

chrom, pos = [], []
for c, L in enumerate(chrom_len_mb, start=1):
    chrom += [c] * snps_per_chr
    pos += list(np.sort(rng.choice(int(L * 1e6), snps_per_chr, replace=False)) + 1)
chrom, pos = np.array(chrom), np.array(pos)
m = len(pos)

# ---- Haplotype-block genotypes (inbred lines: 0 or 2) ---------------------------
G = np.zeros((n, m))
for c in range(1, 11):
    idx = np.where(chrom == c)[0]
    L = chrom_len_mb[c - 1] * 1e6
    block = np.searchsorted(np.sort(rng.uniform(0, L, rng.poisson(L / (block_mb * 1e6)))), pos[idx])
    for b in np.unique(block):
        snps = idx[block == b]
        H = rng.integers(3, 7)
        alleles = np.zeros((H, len(snps)))
        for j in range(len(snps)):
            alleles[rng.choice(H, rng.integers(1, H), replace=False), j] = 2
        f_global = rng.dirichlet(np.ones(H))
        for sp in subpop_sizes:
            rows = np.where(subpop == sp)[0]
            hap = rng.choice(H, len(rows), p=rng.dirichlet(f_global * (1 - Fst) / Fst + 1e-3))
            G[np.ix_(rows, snps)] = alleles[hap]
flip = rng.random(G.shape) < 0.01
G[flip] = 2 - G[flip]

# Keep common SNPs only (QC was covered in the gwas-pipeline project)
p = G.mean(0) / 2
keep = np.minimum(p, 1 - p) >= 0.05
G, chrom, pos = G[:, keep], chrom[keep], pos[keep]
m = G.shape[1]
snp_id = [f"S{c}_{p}" for c, p in zip(chrom, pos)]

# ---- Traits ---------------------------------------------------------------------------
def scaled(x, share):
    x = (x - x.mean()) / x.std()
    return x * np.sqrt(share)

def polygenic(n_loci, share):
    loci = rng.choice(m, n_loci, replace=False)
    return scaled(G[:, loci] @ rng.standard_normal(n_loci), share)

sub_code = np.array([{"SubpopA": 0.0, "SubpopB": 1.0, "SubpopC": -0.8}[s] for s in subpop])

# Grain yield: many small effects, h2 ~ 0.55
tbv_yield = polygenic(500, 0.50) + scaled(sub_code, 0.05)
yield_ = tbv_yield + rng.standard_normal(n) * np.sqrt(0.45)

# Anthracnose: two major QTL + polygenic background, h2 ~ 0.60
maf = np.minimum(G.mean(0) / 2, 1 - G.mean(0) / 2)
truth = []
tbv_anth = np.zeros(n)
for c, share in [(3, 0.20), (8, 0.10)]:
    cand = np.where((chrom == c) & (maf > 0.3))[0]
    j = rng.choice(cand[40:-40])
    tbv_anth += scaled(G[:, j], share)
    truth.append({"trait": "anthracnose_score", "snp_id": snp_id[j], "chr": chrom[j],
                  "pos": pos[j], "variance_explained": share})
tbv_anth += polygenic(300, 0.25) + scaled(sub_code, 0.05)
anth = tbv_anth + rng.standard_normal(n) * np.sqrt(0.40)

def to_scale(v, mean, sd):
    return mean + sd * (v - v.mean()) / v.std()

# Phenotypes are line means; true breeding values (TBV) use the same scale factor
sd_y, sd_a = 0.9 / yield_.std(), 1.3 / anth.std()
pheno = pd.DataFrame({
    "line": lines, "subpopulation": subpop,
    "grain_yield_t_ha": to_scale(yield_, 6.0, 0.9).round(3),
    "anthracnose_score": np.clip(to_scale(anth, 4.5, 1.3), 1, 9).round(3),
})
tbv = pd.DataFrame({"line": lines,
                    "tbv_grain_yield_t_ha": (tbv_yield * sd_y).round(4),
                    "tbv_anthracnose_score": (tbv_anth * sd_a).round(4)})

# ---- Cross-validation folds (5 folds x 5 repetitions) ------------------------------------
folds = pd.DataFrame({"line": lines})
for r in range(1, 6):
    folds[f"rep{r}"] = rng.permutation(np.arange(n) % 5 + 1)

# ---- Write files -------------------------------------------------------------------------
geno = pd.DataFrame(G.T.astype(int), columns=lines)
geno.insert(0, "pos", pos); geno.insert(0, "chr", chrom); geno.insert(0, "snp_id", snp_id)
geno.to_csv("data/genotypes.csv", index=False)
pheno.to_csv("data/phenotypes.csv", index=False)
tbv.to_csv("data/true_breeding_values.csv", index=False)
folds.to_csv("data/cv_folds.csv", index=False)
pd.DataFrame(truth).to_csv("data/simulation_truth.csv", index=False)
print(f"Wrote data/: {n} lines x {m} SNPs, 2 traits, 5x5 CV folds")
print(pd.DataFrame(truth))
