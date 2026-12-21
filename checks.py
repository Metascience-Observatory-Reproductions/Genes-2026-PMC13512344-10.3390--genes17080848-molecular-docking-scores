"""Consistency checks on Supplementary Tables S3-S5 that need no random-number generator.

Reads table_s3_docking.csv, table_s4_top10.csv and table_s5_core_genes.csv (transcribed from the
supplementary zip genes-17-00848-s001.zip) and compares them with each other and with the
binding energies quoted in the article text.

Run:  python checks.py
"""

import csv
from collections import Counter
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
s3 = list(csv.DictReader(open(HERE / "table_s3_docking.csv", encoding="utf-8")))
s4 = list(csv.DictReader(open(HERE / "table_s4_top10.csv", encoding="utf-8")))
s5 = list(csv.DictReader(open(HERE / "table_s5_core_genes.csv", encoding="utf-8")))
aff = {(r["Protein"], r["Drug"]): float(r["Affinity"]) for r in s3}

# 1. Table S4 = the 10 lowest Affinity values of Table S3
ranked = sorted(s3, key=lambda r: float(r["Affinity"]))[:10]
same4 = sum((a["Target Gene"], a["Candidate Drug"], float(a["Binding Energy (kcal/mol)"]))
            == (b["Protein"], b["Drug"], float(b["Affinity"])) for a, b in zip(s4, ranked))
e4 = [float(r["Binding Energy (kcal/mol)"]) for r in s4]
nxt = float(sorted(s3, key=lambda r: float(r["Affinity"]))[10]["Affinity"])
print(f"1. Table S4 (top 10): {same4} of 10 rows equal the 10 lowest Affinity rows of Table S3, in order "
      f"(range {min(e4):.2f} to {max(e4):.2f}; text: \"-8.29 to -7.79\"). The 11th-lowest Table S3 value "
      f"is {nxt:.2f}.")

# 2. Table S5 = the lowest Affinity of each core gene in Table S3
same5 = 0
for r in s5:
    g = r["Core Gene"]
    best = min((v, d) for (p, d), v in aff.items() if p == g)
    same5 += (best[1], best[0]) == (r["Optimal Candidate Drug"], float(r["Binding Energy (kcal/mol)"]))
e5 = [float(r["Binding Energy (kcal/mol)"]) for r in s5]
print(f"2. Table S5 (core genes): {same5} of {len(s5)} rows equal each core gene's lowest Affinity in Table S3 "
      f"(range {min(e5):.2f} to {max(e5):.2f}; text: \"-7.78 to -6.31\").")

# 3. Binding energies quoted in the Discussion
quoted = [("CUL7", "Sapitinib", -7.78), ("SLC25A5", "Oxaliplatin", -7.48), ("MYLIP", "Sapitinib", -8.14),
          ("LAP3", "Sapitinib", -8.11), ("WWTR1", "PF-4708671", -7.71), ("CYP51A1", "PF-4708671", -8.29)]
hit = sum(aff[(p, d)] == v for p, d, v in quoted)
print(f"3. Discussion: {hit} of {len(quoted)} quoted delta-G values equal the Table S3 Affinity of the same pair "
      f"({', '.join(f'{p}-{d} {v:.2f}' for p, d, v in quoted)}).")

# 4. Binding_Strength follows Affinity thresholds
cnt = Counter(r["Binding_Strength"] for r in s3)
rule = sum(r["Binding_Strength"] == ("Strong" if float(r["Affinity"]) <= -7 else
                                     "Weak" if float(r["Affinity"]) > -5 else "Moderate") for r in s3)
rng = {k: (min(float(r["Affinity"]) for r in s3 if r["Binding_Strength"] == k),
           max(float(r["Affinity"]) for r in s3 if r["Binding_Strength"] == k)) for k in cnt}
print(f"4. Binding_Strength: {rule} of 160 rows follow Strong if Affinity <= -7, Weak if Affinity > -5, else "
      f"Moderate. Counts: " + ", ".join(f"{k} {cnt[k]} ({rng[k][0]:.2f} to {rng[k][1]:.2f})"
                                        for k in ("Strong", "Moderate", "Weak")) + ".")

# 5. Layout: a complete 16 x 10 grid, drug by drug
prots = list(dict.fromkeys(r["Protein"] for r in s3))
drugs = list(dict.fromkeys(r["Drug"] for r in s3))
complete = len(set(aff)) == len(prots) * len(drugs) == 160
order = all(s3[k]["Protein"] == prots[k % 16] and s3[k]["Drug"] == drugs[k // 16] for k in range(160))
methods15 = ["CUL7", "GPC1", "NFYA", "SLC25A5", "GUCA2B", "WWTR1", "WAS", "DSG2", "TNFRSF17", "CROT",
             "ABCA7", "MYLIP", "LAP3", "CYP51A1", "CTNNA1"]
extra = [p for p in prots if p not in methods15]
print(f"5. Layout: {len(prots)} proteins x {len(drugs)} drugs, complete grid: {complete}; rows ordered drug by drug "
      f"with the same protein order in every block: {order}. Methods 2.11.2 lists 15 proteins; Table S3 also has "
      f"{', '.join(extra)}.")

# 6. Printed precision
dec_aff = Counter(-Decimal(r["Affinity"]).as_tuple().exponent for r in s3)
sig_rmsd = Counter(len(r["RMSD"].replace(".", "").lstrip("0")) for r in s3)
short = [(r["Row"], r["Protein"], r["Drug"], r["RMSD"]) for r in s3
         if len(r["RMSD"].replace(".", "").lstrip("0")) < 14]
rm = [float(r["RMSD"]) for r in s3]
print(f"6. Precision: Affinity decimals {dict(dec_aff)}; RMSD significant digits {dict(sorted(sig_rmsd.items()))}. "
      f"RMSD cells with fewer than 14 significant digits: {short}. RMSD range {min(rm):.4f} to {max(rm):.4f}, "
      f"mean {sum(rm) / len(rm):.4f}.")
