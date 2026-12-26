# Is reversal the only ambiguity in two-flavor matter tomography?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as proposers, 50% each. 26 December 2026.

[Question and proofs](proof.pdf) · [Source](proof.tex) · [Checks](check_output.txt) · [Audit](audit.md) · [Research log](log.md) · [18 selected technical excerpts](actions.jsonl)

For the two-flavor evolution specified in the paper, suppose one knows the exact transition probability over an inverse-energy interval on a single baseline. Can two different density profiles have the very same spectrum without being reversals? The normalized potentials here have values in [1,2] and total variation at most one.

Our proposed finite-layer result gives uniqueness up to reversal for any two finite stacks of positive layers. The question for general bounded variation remains open in this work. We give finite separation tests equivalent to the proposed uniqueness, as well as examples that rule out a power-law inverse estimate.

![Two symmetric profiles and their tiny probability differences](matter.png)

## Run the checks

Run `sh run.sh`. We used Python 3.12.3 with assertions on and python-flint 0.9.0. The output should agree with [the saved run](check_output.txt).

- [physical.py](physical.py) verifies local exclusions on the actual energy band. [controls.py](controls.py) checks the two asymptotic formulas under 15 different material deletions, checks reversal, tries malformed data and verifies the explicit example.
- [words.py](words.py) uses integer arithmetic and free phases on up to ten equal cells of four possible heights. [direct.py](direct.py) instead exponentiates complex matrices directly for up to eight cells at a physical inverse energy. These are finite diagnostics for a proof that also allows unequal and irrational layer lengths.
- [band.py](band.py) and [taylor.py](taylor.py) independently enclose the discrepancy over the whole band for [two symmetric stacks](pair.txt). They use different arithmetic precision, products, interpolation methods and remainder bounds. The near agreement is not an exact ambiguity.

Rebuild the paper with `latexmk -pdf proof.tex` using newtx and Helvetica. Rebuild the [illustration](figure.py) with NumPy, Matplotlib and python-flint. The graph uses sampled values. The rigorous enclosures do not depend on the plot. The optional `python3 -B design.py 20 678` with mpmath 1.3.0 regenerates the numerical search file ex20_678.txt. The printed rationals in pair.txt alone are used by the proof checks.

## Test a local exclusion

Use `python3 -B physical.py sample.json` or give a path to another file of the [same format](sample.json). Each of left and right is a list of [length,height] pairs in propagation order. Lengths are strictly positive and sum to one. Give all lengths, heights, the parameter t and the common radius as quoted rational numbers. Bits is an integer of at least 96 setting the enclosure precision.

A positive exclusion means that any two admissible potentials within the stated L1 distances of the respective stacks have different spectra. A failed exclusion can result from low precision, a large radius or small separation at the chosen point. It cannot certify equality.

For a symmetric near-coincidence test use `python3 -B band.py pair.txt`. Each line lists one half-profile of equal cells from the center towards the end. The other half is its mirror image. Write each height as one rational number, without spaces inside it. This test reports an upper bound and a separate point comparison. It requires the same cell count in each input row.

OpenAI Codex (gpt-6.3-astra high) assisted with screening, mathematical work, verification, code and writing. Original text and data CC BY 4.0. Original code Apache-2.0. External works retain their own terms.
