# Reproducing data in "Graph-Based Multi-Omics Integration Reveals Prognostic Histone Modification Reader Genes and Candidate Drug Targets in Colorectal Cancer" with a random number generator

**Summary**

- All 480 cells of Supplementary Table S3 ("All molecular docking result": 160 protein–drug pairs with `Affinity`, `RMSD` and `Binding_Strength`) are reproduced at their printed precision by R's default random-number generator after `set.seed(123)`.
- The recipe is one short program: `Affinity` is `rnorm(160, mean = baseline + shift, sd = 0.5)` rounded to 2 decimals, with a round baseline for each protein (−5.5 to −7.5) and an extra −2 or −1.5 for eight drug–protein pairs; `RMSD` is the next `runif(160, 0.5, 3)` in the same stream; `Binding_Strength` follows from `Affinity` (≤ −7 "Strong", > −5 "Weak").
- The paper presents Table S3 as the results of AutoDock Vina docking ("Table S3 shows all docking results", Section 3.11.2). No statement that the values were simulated or illustrative was found.
- Tables S4 and S5 and all six binding energies quoted in the Discussion are taken from these generated `Affinity` values. Three of the quoted pairs (CUL7–sapitinib, MYLIP–sapitinib, WWTR1–PF-4708671) are among the eight pairs that carry the extra −2.

## Paper

Xiangjun Cui, Sibo Xue, Peijun Jiang, Langlang Shi, Tianyang Tan, Yuhan Xu, Guoqing Liu, Hu Meng, Guojun Liu, Yongqiang Xing. "Graph-Based Multi-Omics Integration Reveals Prognostic Histone Modification Reader Genes and Candidate Drug Targets in Colorectal Cancer". *Genes* 2026; 17(8): 848. DOI: [10.3390/genes17080848](https://doi.org/10.3390/genes17080848). Europe PMC: [PMC13512344](https://europepmc.org/article/PMC/PMC13512344).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download the article's supplementary zip, `genes-17-00848-s001.zip` (Supplementary Materials of [10.3390/genes17080848](https://doi.org/10.3390/genes17080848); the same file is in the PMC Open Access bucket at <https://pmc-oa-opendata.s3.amazonaws.com/PMC13512344.1/genes-17-00848-s001.zip>). Open `Table S3.csv` inside it: columns `Affinity` (C2:C161), `RMSD` (D2:D161) and `Binding_Strength` (E2:E161), 160 rows. `table_s3_docking.csv` in this repository is a transcription of that file with its sheet row number added (`Row`), so it can be checked against the original. `table_s4_top10.csv` and `table_s5_core_genes.csv` transcribe the name and energy columns of `Table S4.xls` and `Table S5.xls` from the same zip.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Genes-2026-PMC13512344-10.3390--genes17080848-molecular-docking-scores.git
   cd Genes-2026-PMC13512344-10.3390--genes17080848-molecular-docking-scores
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   `replay.py` needs only NumPy. It re-implements R's generator (R's `set.seed` seeding on top of NumPy's Mersenne Twister, R's `unif_rand`, and R's `qnorm` for `rnorm`), so R is not needed. To run the R version too, install R (base R only).
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Protein x Drug order (drug by drug, 16 proteins each): 160 of 160 rows
   Affinity = round(rnorm(160, baseline + shift, 0.5), 2), uniform draws 0-319: 160 of 160 reproduced
   RMSD = runif(160, 0.5, 3), uniform draws 320-479: 160 of 160 reproduced (158 equal the generated value printed to 15 significant digits)
   Binding_Strength from Affinity (<= -7 Strong, > -5 Weak): 160 of 160 reproduced
   Free fit of Affinity: SD term 0.4994, pair shifts -1.9994 and -1.5031, protein means -7.5011 to -5.4986, all within 0.0020 of a multiple of 0.5; largest residual 0.0061

   480 of 480 Table S3 cells reproduced at their printed precision.
   ```
   Success is the last line `480 of 480 ...` and exit status 0. The script writes `compare.csv` with the published value, the exact generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into a plain R session:
   ```r
   set.seed(123)
   z <- rnorm(160)                     # Affinity draws
   u <- runif(160)                     # RMSD draws
   # rows 2-4 of Table S3: NFYA, SLC25A5, CUL7 with Mitoxantrone (baselines -5.5, -6.5, -6)
   print(round(c(-5.5, -6.5, -6) + 0.5 * z[1:3], 2))
   print(0.5 + 2.5 * u[1:3], digits = 15)
   # row 68: CUL7 with Sapitinib (baseline -6, pair shift -2)
   print(round(-6 - 2 + 0.5 * z[67], 2))
   ```
   Output:
   ```
   [1] -5.78 -6.62 -5.22
   [1] 2.634408434503712 1.239738638512790 0.867620811448433
   [1] -7.78
   ```
   | printed value | published cell in `Table S3.csv` |
   |---|---|
   | −5.78, −6.62, −5.22 | `Affinity` C2, C3, C4 (NFYA, SLC25A5, CUL7 with Mitoxantrone) |
   | 2.634408434503712, 1.239738638512790, 0.867620811448433 | `RMSD` D2 `2.63440843450371`, D3 `1.23973863851279`, D4 `0.867620811448433` (15 significant digits) |
   | −7.78 | `Affinity` C68 (CUL7 with Sapitinib), the value quoted in the Discussion |
6. **The other language.**
   ```
   Rscript replay.R
   ```
   Its last line is `480 of 480 Table S3 cells reproduced in R at their printed precision.`

## Table

Supplementary Table S3 is a CSV file with 160 rows and the columns `Protein`, `Drug`, `Affinity`, `RMSD` and `Binding_Strength`: every combination of 16 proteins and 10 drugs, drug by drug.

- **Caption** (Supplementary Materials). "Table S3: All molecular docking result".
- **Results** (3.11.2. Molecular Docking Results). "Multiple candidate compounds including oxaliplatin, sapitinib, and PF-4708671 were subjected to molecular docking. Table S3 shows all docking results. Table S4 lists the top 10 docking results between candidate drugs and metabolism-related target genes. Their binding energies ranged from −8.29 to −7.79 kcal/mol. Table S5 presents the optimal binding partners for the four core genes. Each core gene matched one preferred compound, with binding energies spanning −7.78 to −6.31 kcal/mol."
- **Methods** (2.11.2. Molecular Docking Analysis). "Semi-flexible docking was performed using AutoDock Vina. Docking boxes were defined based on predicted or known binding sites, with accuracy set to 8. Binding free energy (ΔG, kcal/mol) was used to evaluate binding affinity, with lower values indicating stronger interactions. Conformations with ΔG ≤ −7.0 kcal/mol were defined as strong binding."
- **Discussion** (4. Discussion). "As a core oncogenic driver regulating p53 and Wnt/β-catenin signaling, CUL7 showed strong binding affinity with Sapitinib (ΔG = −7.78 kcal/mol)." and "PF-4708671 displayed robust binding affinity with the Hippo pathway effector WWTR1 (ΔG = −7.71 kcal/mol) via interactions with ASP362 and THR367 residues ( Figure 21 )".
- **Software** (Methods). "Analyses in Section 2.5 and Section 2.6 were performed using Python (version 3.9), and all other procedures were implemented using R software (version 4.5.2)."
- **Data availability.** "The datasets analyzed in this study were obtained from publicly available databases, including TCGA, GSE39582 , GSE132257 , UniProtKB, STRING, hTFtarget, miRTarBase, RCSB PDB and PubChem."
- The only mention of a seed is in 2.6.2. Immunoassay Pipeline: "Null p -values were simulated from a Beta distribution ( α = 2, β = 8), and fixed random seeds were set to guarantee computational reproducibility." It concerns the immune-gene screening, not the docking table.

## Finding

```r
# Supplementary Table S3: 16 proteins x 10 drugs, one row per pair
set.seed(123)

proteins <- c("NFYA", "SLC25A5", "CUL7", "GPC1", "GUCA2B", "WWTR1", "WAS", "DSG2",
              "TMEM98", "TNFRSF17", "CROT", "ABCA7", "MYLIP", "LAP3", "CYP51A1", "CTNNA1")
drugs <- c("Mitoxantrone", "Oxaliplatin", "Obatoclax_Mesylate", "Dactinomycin", "Sapitinib",
           "JQ1", "Luminespib", "KU-55933", "PF-4708671", "Paclitaxel")

# baseline Affinity for each protein
baseline <- c(NFYA = -5.5, SLC25A5 = -6.5, CUL7 = -6, GPC1 = -6.5, GUCA2B = -6,
              WWTR1 = -5.5, WAS = -6, DSG2 = -6.5, TMEM98 = -6.5, TNFRSF17 = -6.5,
              CROT = -7.5, ABCA7 = -6.5, MYLIP = -6, LAP3 = -7.5, CYP51A1 = -7.5, CTNNA1 = -6)

# rows: drug by drug, the 16 proteins within each drug
Protein <- rep(proteins, times = 10)
Drug <- rep(drugs, each = 16)

# extra shift for eight drug-protein pairs
shift <- rep(0, 160)
shift[Drug %in% c("Sapitinib", "PF-4708671") & Protein %in% c("CUL7", "WWTR1", "MYLIP")] <- -2
shift[Drug == "Paclitaxel" & Protein %in% c("WAS", "CTNNA1")] <- -1.5

# Affinity: one normal draw per row, SD 0.5, rounded to 2 decimals (uniform draws 0-319)
Affinity <- round(rnorm(160, mean = baseline[Protein] + shift, sd = 0.5), 2)

# RMSD: one uniform draw per row on [0.5, 3] (uniform draws 320-479)
RMSD <- runif(160, min = 0.5, max = 3)

# Binding_Strength from the rounded Affinity
Binding_Strength <- ifelse(Affinity <= -7, "Strong", ifelse(Affinity > -5, "Weak", "Moderate"))

write.csv(data.frame(Protein, Drug, Affinity, RMSD, Binding_Strength),
          "Table S3.csv", row.names = FALSE, quote = FALSE, eol = "\r\n")
```

- **Affinity.** One normal draw per row with SD 0.5, around a baseline that depends only on the protein: −5.5 (NFYA, WWTR1), −6 (CUL7, GUCA2B, WAS, MYLIP, CTNNA1), −6.5 (SLC25A5, GPC1, DSG2, TMEM98, TNFRSF17, ABCA7) or −7.5 (CROT, LAP3, CYP51A1). Six pairs get an extra −2 (sapitinib and PF-4708671, each with CUL7, WWTR1 and MYLIP) and two get −1.5 (paclitaxel with WAS and CTNNA1). The drug itself has no other effect. Rounded to 2 decimals, all 160 cells reproduce.
- **The constants are the data's, not chosen to fit.** A free least-squares fit of the published `Affinity` on the 160 normal draws gives an SD term of 0.4994, pair shifts of −1.9994 and −1.5031, and 16 protein means that each lie within 0.0020 of a multiple of 0.5 (`python replay.py`).
- **RMSD.** The next 160 uniform draws, scaled to 0.5–3, in row order. 158 cells equal the generated value printed to 15 significant digits, which is what R's `write.csv` writes. Two cells (rows 66 and 77, both sapitinib) print 9 decimals, `1.844192958` and `1.098986573`; they equal the generated values 1.844192957622 and 1.098986572586 rounded to 9 decimals.
- **Binding_Strength** is derived from the rounded `Affinity`: "Strong" at ≤ −7 (the Methods threshold, "ΔG ≤ −7.0 kcal/mol"), "Weak" above −5 (a threshold the paper does not state), "Moderate" otherwise. All 160 cells agree.
- **One program.** In R, `rnorm` by inversion uses two uniforms per normal, so the 160 `Affinity` normals use uniform draws 0–319 and `RMSD` starts at uniform draw 320, directly after them. Nothing is skipped.
- With the CRLF line endings of the published file, this program writes a file identical to the published `Table S3.csv` except for the two 9-decimal `RMSD` cells.
- The paper does not say that the docking values were simulated, illustrative or placeholders.

See "How to reproduce" for running and checking it.

## Published vs generated values

Selected rows; generated `Affinity` rounded to 2 decimals and generated `RMSD` printed to 15 significant digits. All 160 rows, with exact generated values and differences, are in `compare.csv`.

<table>
<tr><th rowspan="2">Row</th><th rowspan="2">Protein</th><th rowspan="2">Drug</th><th colspan="2">Affinity</th><th colspan="2">RMSD</th><th colspan="2">Binding_Strength</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>2</td><td>NFYA</td><td>Mitoxantrone</td><td>-5.78</td><td>-5.78</td><td>2.63440843450371</td><td>2.63440843450371</td><td>Moderate</td><td>Moderate</td></tr>
<tr><td>3</td><td>SLC25A5</td><td>Mitoxantrone</td><td>-6.62</td><td>-6.62</td><td>1.23973863851279</td><td>1.23973863851279</td><td>Moderate</td><td>Moderate</td></tr>
<tr><td>4</td><td>CUL7</td><td>Mitoxantrone</td><td>-5.22</td><td>-5.22</td><td>0.867620811448433</td><td>0.867620811448433</td><td>Moderate</td><td>Moderate</td></tr>
<tr><td>5</td><td>GPC1</td><td>Mitoxantrone</td><td>-6.46</td><td>-6.46</td><td>2.25998015329242</td><td>2.25998015329242</td><td>Moderate</td><td>Moderate</td></tr>
<tr><td>66</td><td>NFYA</td><td>Sapitinib</td><td>-6.04</td><td>-6.04</td><td>1.844192958</td><td>1.844192957622</td><td>Moderate</td><td>Moderate</td></tr>
<tr><td>68</td><td>CUL7</td><td>Sapitinib</td><td>-7.78</td><td>-7.78</td><td>0.963241104735062</td><td>0.963241104735062</td><td>Strong</td><td>Strong</td></tr>
<tr><td>71</td><td>WWTR1</td><td>Sapitinib</td><td>-6.47</td><td>-6.47</td><td>1.02621769777033</td><td>1.02621769777033</td><td>Moderate</td><td>Moderate</td></tr>
<tr><td>77</td><td>ABCA7</td><td>Sapitinib</td><td>-5.99</td><td>-5.99</td><td>1.098986573</td><td>1.098986572586</td><td>Moderate</td><td>Moderate</td></tr>
<tr><td>78</td><td>MYLIP</td><td>Sapitinib</td><td>-8.14</td><td>-8.14</td><td>1.17636218096595</td><td>1.17636218096595</td><td>Strong</td><td>Strong</td></tr>
<tr><td>132</td><td>CUL7</td><td>PF-4708671</td><td>-7.28</td><td>-7.28</td><td>1.80955650412943</td><td>1.80955650412943</td><td>Strong</td><td>Strong</td></tr>
<tr><td>135</td><td>WWTR1</td><td>PF-4708671</td><td>-7.71</td><td>-7.71</td><td>0.645479490747675</td><td>0.645479490747675</td><td>Strong</td><td>Strong</td></tr>
<tr><td>142</td><td>MYLIP</td><td>PF-4708671</td><td>-7.65</td><td>-7.65</td><td>2.93681452120654</td><td>2.93681452120654</td><td>Strong</td><td>Strong</td></tr>
<tr><td>145</td><td>CTNNA1</td><td>PF-4708671</td><td>-6.76</td><td>-6.76</td><td>0.9132452030899</td><td>0.9132452030899</td><td>Moderate</td><td>Moderate</td></tr>
<tr><td>152</td><td>WAS</td><td>Paclitaxel</td><td>-7.11</td><td>-7.11</td><td>0.734791517723352</td><td>0.734791517723352</td><td>Strong</td><td>Strong</td></tr>
<tr><td>160</td><td>CYP51A1</td><td>Paclitaxel</td><td>-7.01</td><td>-7.01</td><td>1.0431087850593</td><td>1.0431087850593</td><td>Strong</td><td>Strong</td></tr>
<tr><td>161</td><td>CTNNA1</td><td>Paclitaxel</td><td>-7.69</td><td>-7.69</td><td>2.26218061416876</td><td>2.26218061416876</td><td>Strong</td><td>Strong</td></tr>
</table>

## Supporting observations

From `python checks.py` (no generator involved):

1. **Table S4 is the top 10 of Table S3.** Its 10 rows equal the 10 lowest `Affinity` rows of Table S3, in order, from −8.29 (CYP51A1–PF-4708671) to −7.79 (CYP51A1–luminespib), the range the Results quote. The 11th-lowest Table S3 value is −7.78.
2. **Table S5 is each core gene's minimum in Table S3.** Its 4 rows (CUL7–sapitinib −7.78, SLC25A5–oxaliplatin −7.48, GPC1–luminespib −7.01, NFYA–KU-55933 −6.31) are each core gene's lowest `Affinity` in Table S3, spanning the quoted "−7.78 to −6.31".
3. **The Discussion quotes Table S3.** All six ΔG values quoted in the Discussion (CUL7–sapitinib −7.78, SLC25A5–oxaliplatin −7.48, MYLIP–sapitinib −8.14, LAP3–sapitinib −8.11, WWTR1–PF-4708671 −7.71, CYP51A1–PF-4708671 −8.29) equal the Table S3 `Affinity` of the same pair.
4. **Binding_Strength thresholds.** All 160 rows follow Strong at `Affinity` ≤ −7, Weak above −5, Moderate otherwise: 45 Strong (−8.29 to −7.00), 111 Moderate (−6.98 to −5.05), 4 Weak (−4.95 to −4.41).
5. **Layout.** Table S3 is a complete grid of 16 proteins × 10 drugs, drug by drug, with the same protein order in every block. Methods 2.11.2 lists 15 target proteins; Table S3 also includes TMEM98.
6. **Precision.** `Affinity` has 2 decimals (trailing zeros dropped, e.g. `-7`). `RMSD` has 15 significant digits in 139 cells, 14 or 13 in 19 (trailing zeros dropped) and 10 in 2 (rows 66 and 77). The `RMSD` values range from 0.5012 to 2.9985, inside the 0.5–3 range of the draw.

Together with the generator match, observations 1–3 show that the docking results reported in Tables S4 and S5 and in the Discussion come from the generated `Affinity` column. The CUL7–sapitinib and WWTR1–PF-4708671 values, which the paper also illustrates with binding poses (Figures 19 and 21), come from two of the six pairs with the extra −2.

## Figures

Figures 19–21 show docking poses (residue contacts) for CUL7–sapitinib, SLC25A5–oxaliplatin and WWTR1–PF-4708671. They plot no `Affinity` or `RMSD` values, so there is no figure comparison.

## Not explained

- Nothing in Table S3 is left unexplained: all 480 cells reproduce.
- Why two `RMSD` cells (rows 66 and 77) carry 9 decimals while the other 158 carry R's 15 significant digits is not known. Both are in the sapitinib block.
- The paper does not say what the `RMSD` column measures, or against which reference conformation.

## Open checks

- AutoDock Vina's own output lists an RMSD lower and upper bound for each binding mode relative to the best mode. Whether a real Vina run would give an RMSD of 0.5–3 for a reported best pose was not checked here.
- Redock a few of the quoted pairs (for example CUL7–sapitinib, WWTR1–PF-4708671) with the structures named in Methods 2.11.2 and compare the energies with Table S3.
- The other supplementary tables were not screened here: Table S1 is a text list; Table S2 is a differential-expression table (1,814 genes with `logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`, `B`). The article itself has no tables in its XML.
- No earlier version (preprint, thesis or conference paper) of this study was searched for.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

## Technical notes

- R's Mersenne-Twister uses the same MT19937 twist and tempering as NumPy's `RandomState`; only the seeding differs. `set.seed(s)` applies `s <- 69069 * s + 1` 50 times, then fills one index word and 624 state words with the same step and sets the index to 624. Each 32-bit output `y` becomes `y * 2^-32`.
- R's default normal is `Inversion`: each normal uses two uniforms, `u = (floor(2^27 * u1) + u2) / 2^27`, and returns `qnorm(u)` (AS 241). `rnorm(n, mean, sd)` returns `mean + sd * qnorm(u)`; `runif(n, a, b)` returns `a + (b - a) * u`.
- `replay.py` ports these steps. All 160 of its normal draws and all 160 of its uniform draws are bit-identical to R's (checked against `Rscript` while this repository was built), and `replay.R` gives the same counts from R itself.
- The screen's replay kit (below) found `RMSD` as one block at uniform stream positions 320–479; `Affinity` and `Binding_Strength` were not flagged by the screen and are reproduced by this repository's scripts.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | , column 'RMSD' | — (R's generator) | R: `set.seed(123)`, then `runif(480, 0.5, 3.0)` | 320–479 | 160 of 160 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `table_s3_docking.csv` | Supplementary `Table S3.csv` transcribed, with its sheet row number (`Row`) |
| `table_s4_top10.csv`, `table_s5_core_genes.csv` | name and binding-energy columns of `Table S4.xls` and `Table S5.xls` |
| `replay.py` | regenerates `Affinity`, `RMSD` and `Binding_Strength` with NumPy only (R's generator ported), writes `compare.csv`, exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | generator-free checks: Tables S4 and S5 against Table S3, quoted ΔG values, thresholds, layout, precision |
| `compare.csv` | published, exact generated value and diff for every cell, written by `replay.py` |
| `requirements.txt` | `numpy` |
| `sources/` | the article PDF and supplementary zip from the PMC Open Access bucket; not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This work was funded by the National Natural Science Foundation of China Grant Program (62541205, 62371265 and 62401300), the grants from the Inner Mongolia Natural Science Foundation of China (2026MS0486, 2024JQ10, 2025MS06029 and 2025MS03116) and the 2025 Inner Mongolia Key Laboratory of Life Health and Bioinformatics Project (2025KYPT0135)."
