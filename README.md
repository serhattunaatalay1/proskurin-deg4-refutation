# proskurin-deg4-refutation

Machine-verified proof of exact upper bounds on sensitivity and block sensitivity for degree-4 and degree-5 Boolean functions, tightening the LP upper bounds $B_4 \le 10$ and $B_5 \le 15$ of J. Wellens (*Discrete Analysis* 2022:19, *arXiv:2005.00566*, Table 1) and resolving the open question in N. V. Proskurin (*arXiv:2101.08600*, Section 5, 2021).

## Results

1. **Degree 4 (Exact):**
   $$\max_{\deg(f) \le 4} s(f) = \max_{\deg(f) \le 4} \mathrm{bs}(f) = 9.$$
   - Tightness is witnessed by $\mathrm{NAE}_3 \circ \mathrm{NAE}_3$ ($n=9$, $\deg=4$, $s=\mathrm{bs}=9$).
   - For $n \ge 11$, an exact rational Farkas certificate (`RHS = -22/349 < 0`) rules out any degree-$\le 4$ symmetrization polynomial.
   - For $n = 10$, exhaustive integer profile enumeration leaves a unique candidate weight profile `[0, 10, 45, 70, 35, 0, 35, 70, 45, 10, 0]`, forcing $f(x)=1$ for $|x| \in \{1,2,8\}$ and $f(x)=0$ for $|x|=5$. Restricting two variables to $0$ yields $g:\{0,1\}^8\to\{0,1\}$ satisfying the degree-$\le 4$ identity
     $$4 g(1^8) - \sum_{|F|=5} g(1_F) + 6 \sum_{|T|=3} g(1_T) = 200,$$
     which reduces to $4 + 6t = 200 \implies 3t = 98$, impossible for $t \in \mathbb{Z}$.

2. **Degree 5:**
   $$\max_{\deg(f) \le 5} s(f) \le \max_{\deg(f) \le 5} \mathrm{bs}(f) \le 14.$$
   - For $n \ge 16$, an exact rational Farkas certificate (`RHS = -63/2251 < 0`) rules out symmetrization.
   - For $n = 15$, all 8 feasible integer weight profiles are eliminated via exact rational restriction-cone cascades at depths 1, 2, and 4.

## Verification

Zero external dependencies (Python 3 standard library, exact rational arithmetic via `fractions.Fraction`). Runs in under 1 second:

```bash
python3 verify_proof.py
```

LaTeX write-up: [paper.tex](paper.tex).

## License

MIT. See [LICENSE](LICENSE).
