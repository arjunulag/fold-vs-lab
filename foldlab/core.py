"""Small, dependency-light helpers: variant parsing, translation, scoring, AUROC."""
import re

import numpy as np

CODON_TABLE = {}
_bases = "TCAG"
_aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for _a in _bases:
    for _b in _bases:
        for _c in _bases:
            CODON_TABLE[_a + _b + _c] = _aas[_i]
            _i += 1

THREE = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
    "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
    "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter",
}

# BLOSUM62, the standard amino-acid substitution matrix (Henikoff & Henikoff 1992).
_B62_ORDER = "ARNDCQEGHILKMFPSTWYV"
_B62_ROWS = """
4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4
"""
BLOSUM62 = {}
for _r, _line in zip(_B62_ORDER, _B62_ROWS.strip().splitlines()):
    for _c, _v in zip(_B62_ORDER, _line.split()):
        BLOSUM62[(_r, _c)] = int(_v)

# Function classes from the published SGE scores (Findlay et al. 2018,
# https://sge.gs.washington.edu/BRCA1/): FUNC > -0.748, LOF < -1.328, INT in between.
FUNC_CUT = -0.748
LOF_CUT = -1.328

_CDNA = re.compile(r"c\.(\d+)([ACGT])>([ACGT])$")


def sge_class(score):
    if score > FUNC_CUT:
        return "FUNC"
    if score < LOF_CUT:
        return "LOF"
    return "INT"


def read_fasta(path):
    with open(path) as f:
        return "".join(l.strip() for l in f if not l.startswith(">")).upper()


def translate(seq):
    return "".join(CODON_TABLE[seq[i:i + 3]] for i in range(0, len(seq) - 2, 3))


def coding_effect(hgvs_nt, cds):
    """Return (kind, residue, ref_aa, alt_aa) for a coding SNV, or None for intronic/UTR.

    kind is 'missense', 'synonymous' or 'nonsense'. Raises if the reference base
    in the HGVS string doesn't match the CDS (catches transcript mix-ups).
    """
    m = _CDNA.search(hgvs_nt)
    if not m:
        return None
    pos, ref, alt = int(m.group(1)), m.group(2), m.group(3)
    if pos < 1 or pos > len(cds):
        return None
    if cds[pos - 1] != ref:
        raise ValueError(f"reference mismatch at c.{pos}: CDS has {cds[pos - 1]}, HGVS says {ref}")
    codon_start = (pos - 1) // 3 * 3
    codon = cds[codon_start:codon_start + 3]
    mut = list(codon)
    mut[(pos - 1) % 3] = alt
    ref_aa, alt_aa = CODON_TABLE[codon], CODON_TABLE["".join(mut)]
    residue = codon_start // 3 + 1
    if ref_aa == alt_aa:
        kind = "synonymous"
    elif alt_aa == "*":
        kind = "nonsense"
    else:
        kind = "missense"
    return kind, residue, ref_aa, alt_aa


def read_plddt(pdb_path):
    """Per-residue pLDDT from an AlphaFold PDB (stored in the B-factor column of CA atoms)."""
    out = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                out[int(line[22:26])] = float(line[60:66])
    return out


def auroc(scores, labels):
    """Area under the ROC curve via the rank-sum formula, with tie handling.

    labels: 1 = positive (broken), 0 = negative. Higher score should mean 'more likely broken'.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=int)
    n_pos, n_neg = labels.sum(), (1 - labels).sum()
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(scores, kind="mergesort")
    ranks = np.empty(len(scores))
    s = scores[order]
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2 + 1
        i = j + 1
    return float((ranks[labels == 1].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def bootstrap_ci(scores, labels, n=2000, seed=0):
    rng = np.random.default_rng(seed)
    scores, labels = np.asarray(scores, float), np.asarray(labels, int)
    vals = []
    for _ in range(n):
        idx = rng.integers(0, len(scores), len(scores))
        v = auroc(scores[idx], labels[idx])
        if not np.isnan(v):
            vals.append(v)
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))
