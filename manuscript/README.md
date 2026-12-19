# Sharp Stiefel curvature bounds for Zimmermann and Stoye's Euclidean conjecture

Build `note.tex` with Tectonic 0.17.0:

```sh
tectonic note.tex
```

Alternatively use `pdflatex note.tex` twice with Latin Modern, AMS-LaTeX,
`geometry`, `hyperref`, `xurl`, `booktabs`, and `array` installed. The
bibliography is in `note.tex`; BibTeX is not needed. Both builds produce
`note.pdf`.

The note proves the sharp range bounds for the Euclidean sectional curvature
of the real Stiefel manifold `St(n,n-1)` for every `n ≥ 4`. The pinned Lean
declaration `ZimmermannStoyeCodimensionOneCurvature.result`, linked in the note,
proves both bounds and attainment for the matrix formula on orthonormal tangent
blocks. Section 1 gives the geometric interpretation and base-point argument.
The written proofs also characterize the Euclidean extremal planes, give the
full curvature range for weights β ≥ 1 and yield injectivity radius π for
1 ≤ β ≤ 2.

`python3 check_blocks.py` checks 720 Gauss-formula comparisons, 720
row-expansion and inequality comparisons, and 12 endpoint evaluations in exact
arithmetic for tangent block sizes `p = 3` through `8`. It also compares 1,344
weighted row expansions with the curvature formula and checks 224 values along
the interpolating family in block sizes `p = 2` through `8`.

The note is licensed under Creative Commons Attribution 4.0 International
(CC BY 4.0).
