"""Regenerate Supplementary Table S3 of PMC13512344 (Genes 2026, 17(8): 848) from R's set.seed(123).

Paper: "Graph-Based Multi-Omics Integration Reveals Prognostic Histone Modification Reader Genes
and Candidate Drug Targets in Colorectal Cancer". https://doi.org/10.3390/genes17080848

Table S3 ("All molecular docking result", file `Table S3.csv` in the supplementary zip
genes-17-00848-s001.zip) is transcribed in table_s3_docking.csv: 160 rows, 16 proteins x 10 drugs.
This script regenerates, with NumPy only, the R program

    set.seed(123)
    Affinity <- round(rnorm(160, mean = baseline[Protein] + shift, sd = 0.5), 2)   # uniform draws 0-319
    RMSD <- runif(160, min = 0.5, max = 3)                                          # uniform draws 320-479
    Binding_Strength <- ifelse(Affinity <= -7, "Strong", ifelse(Affinity > -5, "Weak", "Moderate"))

with the per-protein baselines and pair shifts listed below, and compares all 480 cells.

R's generator is implemented here from its documented algorithm (set.seed scrambling, Mersenne
Twister, two uniforms per normal, Wichura's AS241 inverse normal); `Rscript replay.R` gives the
same numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "table_s3_docking.csv"


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = qnorm(u / big)
    return out


# ---------------------------------------------------------------- the recipe ---------------
PROTEINS = ["NFYA", "SLC25A5", "CUL7", "GPC1", "GUCA2B", "WWTR1", "WAS", "DSG2",
            "TMEM98", "TNFRSF17", "CROT", "ABCA7", "MYLIP", "LAP3", "CYP51A1", "CTNNA1"]
DRUGS = ["Mitoxantrone", "Oxaliplatin", "Obatoclax_Mesylate", "Dactinomycin", "Sapitinib",
         "JQ1", "Luminespib", "KU-55933", "PF-4708671", "Paclitaxel"]
BASELINE = {"NFYA": -5.5, "SLC25A5": -6.5, "CUL7": -6.0, "GPC1": -6.5, "GUCA2B": -6.0,
            "WWTR1": -5.5, "WAS": -6.0, "DSG2": -6.5, "TMEM98": -6.5, "TNFRSF17": -6.5,
            "CROT": -7.5, "ABCA7": -6.5, "MYLIP": -6.0, "LAP3": -7.5, "CYP51A1": -7.5, "CTNNA1": -6.0}


def shift(drug, protein):
    if drug in ("Sapitinib", "PF-4708671") and protein in ("CUL7", "WWTR1", "MYLIP"):
        return -2.0
    if drug == "Paclitaxel" and protein in ("WAS", "CTNNA1"):
        return -1.5
    return 0.0


def strength(aff):
    return "Strong" if aff <= -7 else ("Weak" if aff > -5 else "Moderate")


rs = r_set_seed(123)
z = rnorm_std(rs, 160)                       # uniform draws 0-319
u = unif_rand(rs, 160)                       # uniform draws 320-479
grid = [(p, d) for d in DRUGS for p in PROTEINS]          # drug by drug, 16 proteins each
aff_gen = [(BASELINE[p] + shift(d, p)) + 0.5 * z[k] for k, (p, d) in enumerate(grid)]
rmsd_gen = [0.5 + (3.0 - 0.5) * u[k] for k in range(160)]


AFF_TOL = 0.005 + 1e-12   # half of the Affinity column's 0.01 step


def half_step(text):
    """Half the rounding step of a printed number, from its number of decimals."""
    return 0.5 * 10.0 ** Decimal(text).as_tuple().exponent


# ---------------------------------------------------------------- compare -----------------
rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
assert len(rows) == 160
out = []
n_grid = n_aff = n_rmsd = n_bs = n_r15 = 0
for k, r in enumerate(rows):
    p, d = grid[k]
    n_grid += (r["Protein"], r["Drug"]) == (p, d)
    a_pub, a_gen = float(r["Affinity"]), float(aff_gen[k])
    m_pub, m_gen = float(r["RMSD"]), float(rmsd_gen[k])
    a_rounded = float(np.round(a_gen, 2))
    n_aff += abs(a_pub - a_gen) <= AFF_TOL      # 2-decimal column; trailing zeros are not printed
    n_rmsd += abs(m_pub - m_gen) <= half_step(r["RMSD"])
    n_r15 += m_pub == float(f"{m_gen:.15g}")    # R's write.csv prints 15 significant digits
    bs_gen = strength(a_rounded)
    n_bs += r["Binding_Strength"] == bs_gen
    da, dm = a_pub - a_gen, m_pub - m_gen
    out.append({"Row": r["Row"], "Protein": r["Protein"], "Drug": r["Drug"],
                "rnorm_index": k, "runif_draw": 320 + k,
                "Affinity_published": r["Affinity"], "Affinity_generated": repr(a_gen),
                "Affinity_diff": "0" if da == 0 else f"{da:.2e}",
                "RMSD_published": r["RMSD"], "RMSD_generated": repr(m_gen),
                "RMSD_diff": "0" if dm == 0 else f"{dm:.2e}",
                "Binding_Strength_published": r["Binding_Strength"],
                "Binding_Strength_generated": bs_gen, "Binding_Strength_diff": ""})

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(out)

print(f"Protein x Drug order (drug by drug, 16 proteins each): {n_grid} of 160 rows")
print(f"Affinity = round(rnorm(160, baseline + shift, 0.5), 2), uniform draws 0-319: {n_aff} of 160 reproduced")
print(f"RMSD = runif(160, 0.5, 3), uniform draws 320-479: {n_rmsd} of 160 reproduced "
      f"({n_r15} equal the generated value printed to 15 significant digits)")
print(f"Binding_Strength from Affinity (<= -7 Strong, > -5 Weak): {n_bs} of 160 reproduced")

# free least-squares fit: published Affinity ~ 16 protein means + 2 pair-shift terms + s * z
X = np.zeros((160, 19))
for k, (p, d) in enumerate(grid):
    X[k, PROTEINS.index(p)] = 1.0
    X[k, 16] = shift(d, p) == -2.0
    X[k, 17] = shift(d, p) == -1.5
    X[k, 18] = z[k]
yv = np.array([float(r["Affinity"]) for r in rows])
coef = np.linalg.lstsq(X, yv, rcond=None)[0]
res = yv - X @ coef
print(f"Free fit of Affinity: SD term {coef[18]:.4f}, pair shifts {coef[16]:.4f} and {coef[17]:.4f}, "
      f"protein means {coef[:16].min():.4f} to {coef[:16].max():.4f}, all within "
      f"{np.abs(coef[:16] - np.round(coef[:16] * 2) / 2).max():.4f} of a multiple of 0.5; "
      f"largest residual {np.abs(res).max():.4f}")

ok = n_aff + n_rmsd + n_bs
print(f"\n{ok} of 480 Table S3 cells reproduced at their printed precision.")
sys.exit(0 if ok == 480 and n_grid == 160 else 1)
