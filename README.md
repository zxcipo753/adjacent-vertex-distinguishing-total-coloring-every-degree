# Adjacent-vertex-distinguishing total coloring in every degree

Peiwei Wu ([ORCID 0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)) and Qian Peng ([ORCID 0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)). Qian Peng is the corresponding author. [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)

Version 1.0.0 · 2026-12-09 · MSC 2020 05C15

[Read the paper (PDF)](paper/avd_total_every_degree.pdf) · [LaTeX source](paper/avd_total_every_degree.tex) · [Python verifier](verify_avd_tcc.py)

## Main results

In a proper total coloring, the palette at a vertex consists of the vertex color and the colors of its incident edges. Let $\chi''_a(G)$ be the minimum number of colors that distinguish these palettes across every edge of a finite simple graph $G$, and put $d=\Delta(G)$. For every $d\ge0$ the paper proves $\chi''_a(G)\le d+22$. At $d\ge2^{57}$, any ordinary proper total coloring can be converted using five fresh colors, giving $\chi''_a(G)\le\chi''(G)+5$.

Each row gives upper bounds valid from its stated degree onward. Class 1 means $\chi'(G)=d$. The last column applies to any ordinary seed with at most $d+4$ colors. Lemma 3 supplies one when $d\ge128$ and $k-2\le 1/2+\sqrt{d/(32\log d)}$, where $k=\max(3,\chi(G))$ and the logarithm is natural.

| Threshold for $d=\Delta(G)$ | All simple graphs | Class 1 | $d+4$ seed |
| ---: | ---: | ---: | ---: |
| 0 | $d+22$ | $d+21$ | $d+20$ |
| 11,655 | $d+21$ | $d+20$ | $d+19$ |
| 12,557 | $d+20$ | $d+19$ | $d+18$ |
| 14,958 | $d+19$ | $d+18$ | $d+17$ |
| 23,567 | $d+18$ | $d+17$ | $d+16$ |
| 341,626 | $d+17$ | $d+16$ | $d+15$ |
| 4,191,050 | $d+16$ | $d+15$ | $d+14$ |
| 96,775,830 | $d+15$ | $d+14$ | $d+13$ |
| 6,474,525,340 | $d+14$ | $d+13$ | $d+12$ |
| 6,880,606,970,309 | $d+13$ | $d+12$ | $d+11$ |
| $2^{50}$ | $d+12$ | $d+11$ | $d+10$ |
| $2^{57}$ | $d+11$ | $d+10$ | $d+9$ |

An augmenting-path construction supplies the general and Class 1 ordinary seeds. The all-degree conversion uses exclusive-or edge selection and random partial erasure at overloaded vertices. Two outgoing edges per high vertex, chosen by matching from block lists, give the middle rows. At larger degrees the proof excludes three- and four-edge configurations from a sampled bipartite support before rounding its vertex degrees. On regular graphs three fresh colors suffice from $d=2^{50}$, giving $d+9$, $d+8$ and $d+7$ under the three respective seed hypotheses. A separate two-bit marked-matching construction gives $d+22$ from $d=156{,}055$.

## Reproduce the finite checks

Use Python 3.8 or later with assertions enabled. The program uses only the standard library. The complete run passed on Python 3.8.10 and 3.12.14.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify_avd_tcc.py
~~~

| Paper | Program entry points | Coverage |
| --- | --- | --- |
| Section 2, Lemmas 1 and 2 | `cleanup`, `total_seed`, `end_to_end`, `two_pivot_tree` | 31 complete coloring runs. The suite records 124 single-pivot moves. A separate tree on 36 vertices forces a two-pivot augmentation. The additional small-chromatic example starts with a seed already in budget. |
| Section 3, inequality (1) | `finite_ratio`, `certificates`, `fixed_pool_interval`, `fixed_pool_comparison`, `replay_stress` | 5,937 degree/seed certificates, ordered-slot bounds at 2,000 and 845, rational bounds for the fixed-pool comparison, and 8,262 parity records. |
| Sections 4 and 5, Lemma 4 and inequalities (2)–(3) | `forbidden_patterns`, `pattern_checks`, `double_star_patterns`, `bank_threshold`, `bank_replay` | 655 eligible deletion subsets, 40 collisions at $a=0$, and additional positive examples at $a=1,2$. All nine list thresholds, 5,631 list records, and six completed capacitated matchings. |
| Section 6, Lemma 5 and Corollary 1 | `sparse_certificate`, `round_bipartite`, `pattern_checks` | Rational dyadic endpoint and monotonicity checks for all four color budgets, 80 fractional rounding instances, and a separate integral support on a bipartite cover. |
| Section 7, inequality (4) | `jl_certificate`, `jl_direct_thresholds`, `jl_replay`, `marker_paths` | Padded threshold in augmented degree and seven direct thresholds. The 2,600 base records use full clique neighborhoods and full admissible lists. One further cyclic $K_{17}$ example gives 16 accepted records and a collision with bits $(1,1)$. |
| Sections 8 and 9 | `strict_trap`, `near_factor`, `boundary_examples` | 15 strict-descent trees and their escapes, four blown-up cycles, small-degree and odd-clique examples, and subdivided matchings joining pairs of cliques. |

The fixed-parameter thresholds for the list and marked-matching inequalities are checked at the passing integer and its predecessor. The finite constructions exercise the decoders, colorings and rounding procedure. The general augmentation, record injections, structural counts, local-lemma arguments and infinite degree ranges are proved in the manuscript.

## Build and license

From the repository root, compile with Tectonic.

~~~sh
tectonic -X compile paper/avd_total_every_degree.tex
~~~

The manuscript and documentation are licensed under CC BY 4.0. The verifier is licensed under MIT. [License terms](LICENSE) · [Citation metadata](CITATION.cff)
