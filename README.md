# Hamiltonian Row Cycles in Almost Every Random Latin Square

**Author:** Linh V. H. Le (ORCID: [0009-0009-4743-5806](https://orcid.org/0009-0009-4743-5806))  
**Zenodo Archive (Concept DOI):** [https://doi.org/10.5281/zenodo.25033786](https://doi.org/10.5281/zenodo.25033786)  
**Source Problem:** [arXiv:2402.06205](https://arxiv.org/abs/2402.06205)  
**Read:** [Overview](OVERVIEW.pdf) · [Research Note](RESEARCH_NOTE.pdf)

## Quick Idea (Overview)

[![Research Overview](OVERVIEW.png)](OVERVIEW.pdf)

**Download:** [Overview PDF](https://github.com/linh-math-proofs/gill-mammoliti-2402-06205-cd0d7bfff/raw/main/OVERVIEW.pdf) · [Research Note PDF](https://github.com/linh-math-proofs/gill-mammoliti-2402-06205-cd0d7bfff/raw/main/RESEARCH_NOTE.pdf) · [Preview PDFs on Zenodo](https://doi.org/10.5281/zenodo.25033786)

We prove Conjecture 3 of Gill, Mammoliti, and Wanless (Random Structures & Algorithms 66 (2025); arXiv:2402.06205): asymptotically almost all Latin squares of order n contain a row cycle of length n. More sharply, if H(L) counts the unordered pairs of distinct rows of a uniformly random order-n Latin square L that form a single n-cycle, then E[H(L)] = (1 + O(n^-c log^2 n)) e n / 2 and Var(H(L)) = O(n^(2-c) log^2 n) for an absolute constant c > 0, so P[H(L) = 0] = O(n^-c log^2 n) and H(L) is concentrated around e n / 2. We also show that conditionally on the first pair of rows forming an n-cycle, the cycle-length partition of a second pair of rows (either disjoint or overlapping) is within O(n^-c log^2 n) in total variation of a uniform derangement, giving joint probability (1 + O(n^-c log^2 n))(e/n)^2 in both cases. Building on the two-row theory of Kopfová, Kwan, Montgomery, and Petrova (arXiv:2611.24564), the proof replaces isotopy-based non-degeneracy by pointwise typicality to condition on three or four full rows, and compares cycle types along a largest-part merge switching walk while controlling merged-side conflicts by reversing the order of conditioning.

## Verification status

| check | result |
|---|---|
| Companion computational sanity check | PASS — [`scripts/verify_alt.py`](scripts/verify_alt.py) (finite/numerical checks accompanying the paper proof, not a formal proof; requires `pip install sympy`). |

## How to verify

**Prerequisites:**
- **Python 3.10+:** Install required packages: `pip install sympy`.

```bash
git clone https://github.com/linh-math-proofs/gill-mammoliti-2402-06205-cd0d7bfff
cd gill-mammoliti-2402-06205-cd0d7bfff
python3 -m pip install sympy
python3 scripts/verify_alt.py
```

## Repository layout

| path | what |
|---|---|
| [`OVERVIEW.pdf`](OVERVIEW.pdf) | Short standalone Overview of the result, obstruction, and proof mechanism |
| [`RESEARCH_NOTE.pdf`](RESEARCH_NOTE.pdf) / [`RESEARCH_NOTE.tex`](RESEARCH_NOTE.tex) | Complete self-contained Research Note (PDF and LaTeX source) |
| [`scripts/verify_alt.py`](scripts/verify_alt.py) | Independent standalone verification script(s) |
| [`CITATION.cff`](CITATION.cff), [`LICENSE`](LICENSE) | Citation metadata and Apache-2.0 license |

## Notes

- **AI assistance.** The proof search, computational verification, and exposition were developed with extensive assistance from AI language models. AI systems are not authors; the author takes full responsibility for the released work.

## License

This repository is licensed under the Apache License, Version 2.0 (SPDX: `Apache-2.0`); see [`LICENSE`](LICENSE).

## Citation

Citation metadata is also provided in [`CITATION.cff`](CITATION.cff):

```bibtex
@misc{le_2026_gill_mammoliti_2402_06205_cd0d7bfff,
  author       = {Linh V. H. Le},
  title        = {Hamiltonian Row Cycles in Almost Every Random Latin Square},
  year         = {2026},
  doi          = {10.5281/zenodo.25033786},
  url          = {https://doi.org/10.5281/zenodo.25033786}
}
```
