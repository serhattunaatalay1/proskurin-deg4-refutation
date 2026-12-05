<div align="center">

# 📐 Exact Upper Bounds on Sensitivity for Low-Degree Boolean Functions

### Refutation of Proskurin's (2021) Open Question: $\max_{\deg(f) \le 4} s(f) = \max_{\deg(f) \le 4} \mathrm{bs}(f) = 9$

[![License: MIT](https://img.shields.io/badge/License-MIT-emerald.svg)](LICENSE)
[![Python 3](https://img.shields.io/badge/Python-3.8%2B-3776ab.svg)](verify_proof.py)
[![Dependencies: Zero](https://img.shields.io/badge/Dependencies-Zero-10b981.svg)](verify_proof.py)
[![Paper: LaTeX](https://img.shields.io/badge/Paper-LaTeX-6366f1.svg)](paper.tex)

</div>

---

## Main Theorems (100% Exact, Machine-Verified in < 1 Second)

### Theorem 1 — Exact Degree-4 Bound (Refutation of Proskurin, *arXiv:2101.08600*, Sec. 5)
$$\max_{\deg(f) \le 4} s(f) = \max_{\deg(f) \le 4} \mathrm{bs}(f) = 9.$$
- **Tightness witness:** $\mathrm{NAE}_3 \circ \mathrm{NAE}_3$ ($n=9$, $\deg=4$, $s=\mathrm{bs}=9$).
- **Impossibility for $n \ge 11$:** Exact rational Farkas certificate (`RHS = -22/349 < 0`) proves no real degree-$\le 4$ symmetrization polynomial exists.
- **Impossibility for $n = 10$ (Elementary Mod-3 Contradiction):**
  1. Exhaustive integer profile enumeration leaves a **unique** candidate weight profile `[0, 10, 45, 70, 35, 0, 35, 70, 45, 10, 0]`, forcing $f(x)=1$ for $|x| \in \{1,2,8\}$ and $f(x)=0$ for $|x|=5$.
  2. For any restriction $g : \{0,1\}^8 \to \{0,1\}$ obtained by fixing two variables to $0$, every polynomial of degree $\le 4$ satisfies the exact identity:
     $$4 g(1^8) - \sum_{|F|=5} g(1_F) + 6 \sum_{|T|=3} g(1_T) = 200.$$
  3. Substituting $g(1^8) = 1$ and $g(1_F) = 0$ yields $4 + 6t = 200 \implies 3t = 98$, impossible for $t \in \mathbb{Z}$ since $3 \nmid 98$. $\blacksquare$

### Theorem 2 — New Exact Upper Bound for Degree 5
$$\max_{\deg(f) \le 5} s(f) \le \max_{\deg(f) \le 5} \mathrm{bs}(f) \le 14.$$
- $n \ge 16$ is eliminated via an exact rational Farkas certificate (`RHS = -63/2251 < 0`).
- All 8 integer weight profiles for $(d=5, n=15)$ are independently eliminated via recursive restriction-cone cascades (depths 1, 2, and 4).

---

## Independent Verification (< 1 Second, Zero Dependencies)

```bash
git clone https://github.com/serhattunaatalay1/proskurin-deg4-refutation.git
cd proskurin-deg4-refutation
python3 verify_proof.py
```

Expected output:
```text
ALL VERIFICATIONS PASSED 100% EXACTLY!
```

## Citation
```bibtex
@misc{atalay2026proskurinrefutation,
  author       = {Serhat Tuna Atalay},
  title        = {Exact Upper Bounds on Sensitivity for Degree-4 and Degree-5 Boolean Functions: Refuting Proskurin's (2021) n=10 Candidate},
  year         = {2026},
  howpublished = {\url{https://github.com/serhattunaatalay1/proskurin-deg4-refutation}}
}
```
