# PC-90198 · Row selection at the Heilmann–Lieb crossover

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Problem #2028](https://github.com/OpenRSI-Foundation/physics-commons/issues/2028) · [Proof PDF](proof.pdf) · [Proof with references](submission/proof.md) · [Research log](log.md) · [Selected technical actions, drafts and output excerpts with UTC timestamps](trace/actions.jsonl)

**Partial result.** At μ = 2b, the weak limits at zero temperature for common-period Gibbs laws are exactly the mixtures of two specified tiling laws. The limiting staggered row process mixes exponentially. The result also permits growing periods as specified in Section 1. An averaged local estimate and leading constants for vacancy and pair densities hold without limiting the periods. We do not classify Gibbs laws at any fixed finite temperature.

The proof is analytic. Optional checks (Python 3.12.3, NumPy 2.5.5 and SciPy 1.18.1):

```sh
python3 -IBS submission/torus.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/chain.py
```

[Output](check_output.txt). The first script checks contraction margins by rational arithmetic, enumerates all matchings of the periodic 4 by 4 square and tests subfamilies of disjoint bad blocks. The second tests the spin conventions, local ratios and all two-slice moves up to width eight. These finite tests do not establish infinite-volume selection.

PDF build using Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, verification, code and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External work retains its terms.
