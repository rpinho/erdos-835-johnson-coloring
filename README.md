# Erdős Problem #835: Three New Upper Bounds on Johnson Graph Chromatic Numbers

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25679188.svg)](https://doi.org/10.5281/zenodo.25679188)

![Erdos #835 Social Preview](assets/social_preview.png)

## Headline Results

We establish three explicit, zero-conflict proper colorings of Johnson graphs $J(n, w)$ (equivalently, partitions of all binary weight-$w$ vectors of length $n$ into distance-4 constant-weight codes), strictly improving three open upper bounds in Andries E. Brouwer's canonical table ([aeb.win.tue.nl/graphs/Johnson.html](https://aeb.win.tue.nl/graphs/Johnson.html); Brouwer and Etzion 2011, Table 4):

| Johnson Graph | Vertices $\binom{n}{w}$ | Undirected Edges | Prior Brouwer Table | New Bound | Group / Construction |
|---|---:|---:|---:|---:|---|
| **$J(14, 7)$** | 3,432 | 84,084 | $10 \le \chi \le 14$ | **$\chi \le 13$** | $\mathbb{Z}_7$ (two 7-cycles, 492 orbits) |
| **$J(15, 7)$** | 6,435 | 180,180 | $10 \le \chi \le 15$ | **$\chi \le 14$** | Exact point-15 restriction of $J(16, 8)$ |
| **$J(16, 8)$** | 12,870 | 411,840 | $10 \le \chi \le 15$ | **$\chi \le 14$** | $\mathbb{Z}_2^4$ XOR translations (870 orbits) |

### Scope and Relation to Erdős Problem #835

**Erdős Problem #835** ([erdosproblems.com/835](https://www.erdosproblems.com/835), Erdős and Rosenfeld 1974) asks whether there exists $k > 2$ such that $\chi(J(2k, k)) = k + 1$. It is already known that $\chi(J(2k, k)) > k + 1$ for $3 \le k \le 8$, so the finite upper bounds reported here do **not** resolve Problem #835. Rather, they tighten three open finite entries in the Johnson graph chromatic-number table directly linked from Problem #835:

- **$\chi(J(14, 7)) \le 13$:** Improves the trivial upper bound $\chi(J(14, 7)) \le 14$. Brouwer's 2009 preprint noted "no doubt" $\chi(J(14, 7)) \le 13$ without exhibiting an explicit coloring; we provide an explicit $\mathbb{Z}_7$-invariant 13-coloring.
- **$\chi(J(16, 8)) \le 14$:** Improves the published upper bound $15$ to $14$ via an explicit $\mathbb{Z}_2^4$-invariant 14-coloring.
- **$\chi(J(15, 7)) \le 14$:** Improves the published upper bound $15$ to $14$, obtained directly by restricting the $J(16, 8)$ 14-coloring to all 8-subsets containing coordinate 15 and removing coordinate 15.

Note on prior informal listings: the Lean repository `rjwalters/lean-genius` lists unproved axioms for $J(14, 7)$ and $J(16, 8)$ alongside an inconsistent value of 11 for $J(12, 6)$ (contradicting the known bound $\chi(J(12, 6)) \le 9$); no verified explicit colorings for $\chi(J(14, 7)) \le 13$, $\chi(J(15, 7)) \le 14$, or $\chi(J(16, 8)) \le 14$ appear in Brouwer's table or Brouwer and Etzion (2011).

## Method: Group-Orbit Quotient TabuCol

For a subgroup $G \le S_n$ acting on the $w$-subsets of $\{0, \dots, n-1\}$, if no $G$-orbit contains two $w$-subsets at Johnson distance 1 (symmetric difference size 2), then any proper $K$-coloring of the $G$-orbit quotient graph lifts to a $G$-invariant proper $K$-coloring of $J(n, w)$:

1. **$\mathbb{Z}_7$ on $J(14, 7)$:** Two disjoint 7-cycles on $\{0..6\}$ and $\{7..13\}$ partition the 3,432 vertices into 492 independent orbits.
2. **$\mathbb{Z}_2^4$ on $J(16, 8)$:** Coordinatewise XOR translations on $\{0..15\}$ swap disjoint pairs; since $w = 8$ is even, every nonzero translation splits an even number of pairs, so no orbit has an internal Johnson edge. The 12,870 vertices collapse into 870 independent orbits.

Each quotient graph was colored to zero conflicts using multi-threaded TabuCol (`src/johnson_orbit_tabu.cpp`).

## Color Class Sizes (Constant-Weight Codes $A(n, 4, w)$)

Each color class is an independent set of $J(n, w)$, equivalently a binary constant-weight code of length $n$, weight $w$, and minimum Hamming distance at least 4:

- **$J(14, 7)$ (13 classes, sum = 3,432):** `[217, 224, 245, 259, 266, 266, 266, 273, 280, 280, 280, 288, 288]`
- **$J(15, 7)$ (14 classes, sum = 6,435):** `[409, 414, 420, 420, 461, 463, 468, 468, 472, 477, 482, 486, 496, 499]`
- **$J(16, 8)$ (14 classes, sum = 12,870):** `[818, 828, 840, 840, 922, 926, 936, 936, 944, 954, 964, 972, 992, 998]`

## Independent Verification

Run the standalone zero-shared-code pure-Python verifier (zero `assert` statements; safe under `-O`):

```bash
python3 -O VERIFY.py
```

`VERIFY.py` independently validates vertex counts, bitmask weights, color ranges, every single undirected edge in all three Johnson graphs (676,104 edges total), $\mathbb{Z}_7$ and $\mathbb{Z}_2^4$ orbit invariance, the exact point-15 restriction from $J(16, 8)$ to $J(15, 7)$, and a negative-control tamper test.

## Repository Layout

- `VERIFY.py`: Standalone zero-shared-code pure-Python verifier (`ast.Assert == 0`).
- `data/J_14_7_13.txt`: Explicit 13-coloring of $J(14, 7)$ (3,432 vertices).
- `data/J_15_7_14.txt`: Explicit 14-coloring of $J(15, 7)$ (6,435 vertices).
- `data/J_16_8_14.txt`: Explicit 14-coloring of $J(16, 8)$ (12,870 vertices).
- `src/johnson_orbit_tabu.cpp`: Portable C++20 group-orbit TabuCol search (`clang++ -O3 -std=c++20 -Wall -Wextra -Werror -march=native -pthread`).
- `assets/social_preview.png`: 1280x640 summary banner.
- `LICENSE`: CC-BY-4.0.

## References

- P. Erdős and M. Rosenfeld (1974), Erdős Problem #835, [erdosproblems.com/835](https://www.erdosproblems.com/835).
- A. E. Brouwer, *Johnson graphs*, [aeb.win.tue.nl/graphs/Johnson.html](https://aeb.win.tue.nl/graphs/Johnson.html).
- A. E. Brouwer and T. Etzion (2011), *Some new distance-4 constant weight codes*, Advances in Mathematics of Communications 5(3), 417-424.
- T. Etzion and S. Bitan (1996), *On the chromatic number, colorings, and codes of the Johnson graph*, Discrete Applied Mathematics 70, 163-175.

## Citation and AI Disclosure

Author: Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599)).
AI assistance (LLM-guided group-orbit search design, C++20 TabuCol implementation, and independent verification scripting) was used during discovery and packaging; all three colorings are exhaustively verified by deterministic code (`VERIFY.py`).
