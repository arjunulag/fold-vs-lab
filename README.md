# Fold vs lab

I checked three quick predictors against 1,917 BRCA1 missense variants whose effect was measured in the lab, to see which ones actually spot the variants that break the gene.

## Why I built this

My research has mostly been about homologous recombination deficiency (HRD): finding tumours that lost a DNA repair pathway, often because BRCA1 or BRCA2 stopped working. That work starts after the damage is done, from mutation patterns in the tumour. I wanted to look one step earlier. If you see a single amino-acid change in BRCA1, can a model tell you whether it broke the protein? There are now lots of structure and variant-effect models, and I wanted to know how much each one is worth on a gene where we have real answers.

## What it does

It takes every single-letter BRCA1 change that Findlay et al. (Nature, 2018) edited into human cells, keeps the ones that swap one amino acid (missense), and asks how well three predictors rank the lab-broken ones above the working ones:

- **AlphaFold confidence (pLDDT):** how sure AlphaFold is about the structure at that residue. The idea is that confident, well-folded spots are more fragile.
- **AlphaMissense:** a model built to score missense variants.
- **BLOSUM62:** a 1992 table of how often one amino acid swaps for another in nature. This is the cheap baseline.

## How it works

1. `fetch.py` downloads four public files (about 2.5 MB): the lab scores, the BRCA1 coding sequence, the AlphaFold model and the AlphaMissense table.
2. `run.py` translates each DNA change into its amino-acid change, checking the reference base against the coding sequence.
3. It labels each variant with the published cutoffs: working (score above -0.748), broken (below -1.328), and drops the in-between ones.
4. It scores each predictor with AUROC (1.0 = perfect ranking, 0.5 = coin flip) and a 95% bootstrap interval, overall and per domain.
5. It looks at the broken variants AlphaMissense calls benign, and checks their RNA levels from the same experiment.

## Results

From `results/summary.json`:

| Variants | n (broken) | pLDDT | AlphaMissense | BLOSUM62 |
|---|---|---|---|---|
| All missense | 1,917 (441) | 0.690 | 0.900 | 0.701 |
| RING domain (1-109) | 585 (147) | 0.634 | 0.887 | 0.753 |
| BRCT domains (1642-1855) | 1,265 (294) | 0.757 | 0.907 | 0.676 |
| All, low-RNA broken variants removed | 1,827 (351) | 0.714 | 0.935 | 0.719 |

- AlphaFold confidence alone is about as good as the 1992 substitution table. Almost everything the lab tested sits in confident structure anyway (97% of broken and 87% of working variants have pLDDT above 70), so it can't separate them well.
- AlphaMissense is much better (0.900).
- **The surprise:** AlphaMissense calls 35 of the 441 broken variants "likely benign". 27 of those 35 also cut BRCA1's RNA to under half of normal, compared with 90 of all 441 broken variants. Many sit right at exon edges (for example c.5467G>A, the last base of an exon). They probably break splicing, not the protein, so a model that only reads the protein sequence can't see them. Taking the low-RNA variants out raises AlphaMissense to 0.935.
- It also flags 322 of 1,476 working variants as "likely pathogenic", so it is not a replacement for the lab data.

![Lab scores with AlphaFold confidence](results/domains.png)

## Limitations

- One gene, and only the regions the lab tested (mostly the RING and BRCT domains, 326 residues). BRCA1's long disordered middle isn't covered.
- "Low RNA" (log2 RNA score below -1) is my rough cutoff for "probably splicing", not a measured splicing result.
- I only used precomputed AlphaFold and AlphaMissense scores. I didn't run any structure model myself, or anything that models the mutant structure.
- AlphaMissense wasn't trained on this lab data, but some indirect overlap through population data or past BRCA1 work is possible.
- Everything ran on my laptop.

## How to run it

```bash
pip install -r requirements.txt
python fetch.py
python -m pytest -q
python run.py
```

`run.py` writes `results/summary.json`, `results/variants.csv`, `results/domains.png` and a static page in `site/`.

## Data and privacy

All inputs are public and contain no patient data.

- BRCA1 saturation genome editing scores: Findlay et al. 2018, MaveDB `urn:mavedb:00000097-0-2` (CC0). Cutoffs from https://sge.gs.washington.edu/BRCA1/.
- AlphaFold model AF-P38398-F1 (v6) and AlphaMissense scores from AlphaFold DB. Check their licenses before reusing `results/variants.csv`, which includes AlphaMissense scores.
- BRCA1 coding sequence: RefSeq NM_007294.3 from NCBI.
- Domain boundaries: UniProt P38398.
