# Balanced rolling loops

See [the note](proof.pdf) for the model and proposed results. A programmed planar path is closed and has zero signed area. At the nominal radius it must give rotation angle π. That angle must be insensitive to radius error at first order. The axis may change. The question asks if an optimal loop with a point symmetry exists.

## Reproduction

Run `sh run.sh` in this directory and compare with [output.txt](output.txt). Tested using Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0, NumPy, SciPy and mpmath. Last digits in diagnostic calculations can vary. Use `python3 -B figure.py` with Matplotlib to redraw [the figure](tracks.png). Use pdfLaTeX with newtx and the included PNG for proof.tex.

## Symmetric polygon test

Use `python3 -B track.py trials.json`. The file is a nonempty array of records, as in [tracks.json](tracks.json). Each record has these four keys.

- `vectors` gives a nonempty initial list of planar displacements, each a pair of rational strings. Decimal strings denote exact rationals. A fixed right-angle rotation converts them to physical displacements. Append minus twice the sum of the vectors, then the initial list in reverse order without sign changes. This enforces closure and zero signed area for all choices.
- `adjust` contains two distinct zero-based integer coordinate indices in the flattened initial list. The two coordinates can move independently.
- `radius` is the positive rational half-width of the square in those coordinates. This is a search box, separate from the radius of the sphere.
- `upper` is a positive strict upper bound on length, in units of the nominal sphere radius.

The adjusted polygon need not pass through the exact center of the box. The test proves existence of a root of both scalar equations via an interval inclusion. Every segment, including the central one, must stay nondegenerate in the box. Success proves an upper bound for the symmetric minimum. This alone cannot decide the proposed equality. A failed test may need different parameter choices, smaller boxes or more precision.

## Other checks

- bounds.py encloses the elliptic constants, the ordinary half-turn length and the robust lower bound by Arb ball arithmetic and validated integration.
- paired.py checks algebraic identities from the turning lemma and independently integrates the transformed and original expressions.
- controls.py challenges the inclusion using invalid data, overly narrow bounds and coordinate perturbations.
- direct.py uses full Hamilton products at high precision and integrates the original real rotation equation for the figure eight.
- audit.md, log.md and actions.jsonl give scope and selected development history.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
