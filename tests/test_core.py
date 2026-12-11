import math

import numpy as np
import pytest

from foldlab.core import (BLOSUM62, auroc, bootstrap_ci, coding_effect, sge_class,
                          translate)

# A toy CDS: ATG GAT TTA TGG TAA  ->  M D L W *
CDS = "ATGGATTTATGGTAA"


def test_translate():
    assert translate(CDS) == "MDLW*"


def test_missense():
    # c.4G>C turns GAT (Asp) into CAT (His) at residue 2
    assert coding_effect("NM_x:c.4G>C", CDS) == ("missense", 2, "D", "H")


def test_synonymous():
    # c.6T>C: GAT -> GAC, both Asp
    assert coding_effect("NM_x:c.6T>C", CDS)[0] == "synonymous"


def test_nonsense():
    # c.12G>A: TGG (Trp) -> TGA (stop)
    assert coding_effect("NM_x:c.12G>A", CDS) == ("nonsense", 4, "W", "*")


def test_intronic_is_skipped():
    assert coding_effect("NM_x:c.5467+20C>A", CDS) is None
    assert coding_effect("NM_x:c.-5A>G", CDS) is None


def test_reference_mismatch_raises():
    with pytest.raises(ValueError):
        coding_effect("NM_x:c.1G>A", CDS)


def test_sge_class_cutoffs():
    assert sge_class(0.0) == "FUNC"
    assert sge_class(-1.0) == "INT"
    assert sge_class(-2.0) == "LOF"


def test_blosum_symmetric_and_known_values():
    assert BLOSUM62[("W", "W")] == 11
    assert BLOSUM62[("A", "R")] == -1
    assert all(BLOSUM62[(a, b)] == BLOSUM62[(b, a)] for a, b in BLOSUM62)


def test_auroc_perfect_random_and_ties():
    assert auroc([0.1, 0.2, 0.8, 0.9], [0, 0, 1, 1]) == 1.0
    assert auroc([0.9, 0.8, 0.2, 0.1], [0, 0, 1, 1]) == 0.0
    assert auroc([0.5, 0.5, 0.5, 0.5], [0, 1, 0, 1]) == 0.5
    assert math.isnan(auroc([1, 2], [1, 1]))


def test_auroc_matches_brute_force():
    rng = np.random.default_rng(1)
    s = rng.integers(0, 5, 60).astype(float)
    y = rng.integers(0, 2, 60)
    pos, neg = s[y == 1], s[y == 0]
    brute = np.mean([(p > n) + 0.5 * (p == n) for p in pos for n in neg])
    assert auroc(s, y) == pytest.approx(brute)


def test_bootstrap_ci_brackets_estimate():
    rng = np.random.default_rng(2)
    y = rng.integers(0, 2, 200)
    s = y + rng.normal(0, 1, 200)
    lo, hi = bootstrap_ci(s, y, n=300)
    assert lo < auroc(s, y) < hi
