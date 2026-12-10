> Secondary material: the small-molecule support layer for the guide model. See ../README.md for the main artifact.

# PTPσ two-technique artifact (AAI 6600)
Technique 1 (machine learning): random-forest classifier on Morgan fingerprints predicts PTPσ (PTPRS) activity.
Technique 2: ranking step that reads ONLY results/scores.csv (the handoff file) and writes the ranked list and top-10 shortlist.

Reproduce (about 1 minute):
1. `pip install -r requirements.txt`
2. Keep `data/ptprs_raw.json` (ChEMBL target CHEMBL2396508, 113 activity rows, pulled Dec 9 2026).
3. `python run_pipeline.py`
4. Read the printed label count, cross-validated AUCs, and the five cases; files appear in `results/`.
Seed is fixed at 42. Label rule: IC50 '=' and <= 10,000 nM = active; IC50 '>' or > 10,000 nM = inactive; % inhibition at 100 uM >= 50 = active, else inactive. 60 molecules (28 active, 32 inactive).
Baseline (stated before modeling): maximum Tanimoto similarity to the training actives, no learning.
Handoff: results/scores.csv -> technique 2 -> results/ranked_all.csv, results/shortlist_top10.csv. Five cases: results/five_cases.csv.
Not done: the diffusion generator (stretch goal). No wet-lab validation.


## Update: Technique 3 (generator) - added Dec 9
`python generator.py` trains a small classifier-guided diffusion model in an 8-dimensional PCA latent space of the Morgan fingerprints
(denoiser: MLP epsilon-predictor trained on the actives of the training fold; guidance: logistic-regression gradient on the same latent).
It generates **fingerprint-space candidates, not molecules**. Evaluation (5-fold x 3 repeats, 15 folds): does guidance move samples toward
held-out actives the generator never saw? Results are in `results/generator_eval.csv`.

| generator | mean max-Tanimoto to held-out actives (95% range over folds) |
|---|---|
| random bits (same density) | 0.025 (0.022-0.027) |
| unguided diffusion | 0.463 (0.364-0.572) |
| guided, scale 1 | 0.506 (0.371-0.638) |
| guided, scale 2 | 0.521 (0.297-0.696) |
| guided, scale 4 | 0.505 (0.232-0.713) |
| copy a training active (no generation) | 0.511 (0.388-0.628) |

Honest reading: the diffusion model learns the active chemotype (about 18x random bits), but guidance adds little (+0.04 at scale 4, better in 9 of 15 folds,
ranges overlap) and nothing beats simply copying a known active. Samples are also close to training actives (mean max-Tanimoto 0.71-0.76), so they are not novel.
Not a molecule generator: no decoding to valid structures. The full PTP-sigma Design Studio on the site is the larger guided-diffusion engine this course artifact is a small, auditable slice of.
