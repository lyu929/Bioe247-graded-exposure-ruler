# Graded exposure ruler: how wide is a toggle-based rung?

Haolin Lyu, BioE 247, Fall 2026. M3 package.

A graded exposure ruler is a panel of bistable memory strains whose commit
thresholds are staggered across a signal range, so that the pattern of
committed strains localises the peak signal instead of merely reporting that it
occurred. M2 named one quantity that has to come out right: `w`, the
multiplicative width of a rung's population commit curve, which has to reach
`w <= 4.0`. This package computes it.

## What this reproduces

Every number in the M3 write-up, and both of its figures.

| In the write-up | Here |
|---|---|
| Figure 1, commit thresholds available from the parts library | `outputs/rungs.png` |
| Figure 2, rung width and rung survival against cell-to-cell variation | `outputs/width.png` |
| Section 1, the enumeration: 20 gates, 12 families, 36 bistable pairs, `K_avail` = 6 | `numbers.json: enumeration` |
| Section 2, the result against `w <= 4.0` at the M2 nominal parameters | `numbers.json: m2_nominal` |
| Section 3, the leak and span sweeps | `numbers.json: sweep_sigma`, `sweep_span` |
| Section 4, noise amplification at the saddle-node | `numbers.json: root_cause_noise_amplification` |

## How to run

```
python run.py      # regenerates everything in outputs/
python check.py    # the autograder's mechanical checks, run locally
```

NumPy and matplotlib only. The maximum matching is implemented in `run.py`
rather than taken from a graph library, so the package needs nothing outside
the course environment. Runs in about 10 s on one CPU, no GPU, no network.

## Contents

| File | What it is |
|---|---|
| `run.py` | The one entry point. Reads `parameters.csv` and `data/`, writes `outputs/` |
| `parameters.csv` | Every scalar parameter: symbol, value, units, source, note |
| `outputs.txt` | The files `run.py` must create |
| `data/` | The Cello 2.0 UCF as deposited, with a README giving its provenance |
| `outputs/` | Generated. Nothing in here is edited by hand |
| `check.py` | Mechanical checks, from the course template. Not edited |

The model is in three functions in `run.py`. `gate` is the measured Cello
response. `commit_threshold_rpu` locates the saddle-node of a repressor pair,
which is that rung's commit threshold in sensor output units.
`commit_distribution` draws cell-to-cell variation and returns one commit
threshold per cell, with zero for a cell that commits with no signal and
infinity for a cell that never commits. Both of those stay in the denominator
when `rung_width` forms `w`: they are cells, not failed computations, and
dropping them was the first thing that made the answer look better than it is.

## Parameters and provenance

The table is `parameters.csv`, and `run.py` reads it, so the numbers in the
table are the numbers in the model. Each row carries its source: a named figure
or table in a named paper, or the word `assumption`. Twelve of the eighteen are
assumptions, which is honest for a design that has not been built.

The gate response parameters are not in that table. There are 20 gates with
four parameters each, and they are read directly from the deposited UCF in
`data/` so that no number is retyped. Their provenance is in `data/README.md`.

The result is most sensitive to two parameters, and both are assumptions.
`f_0`, the promoter leak, decides how many pairs are usable at all: at the M2
nominal 0.05 RPU it sits above the commit threshold of 22 of the 36 bistable
pairs, so those rungs are committed before any signal arrives. `sigma`, the
cell-to-cell variation, decides how wide the surviving rungs are, and the
ladder loses rungs between `sigma` = 0.05 and 0.10. Neither value is measured
here; both are swept, and the sweeps are the result rather than a robustness
check appended to it. `K_S` and `h` are better constrained, because `K_S` was
chosen so the composed threshold lands inside the measured EC50 interval, but
that interval constrains the composition and not `K_S` alone, which is the
point M1 made about the reported EC50.

## Methods note: AI use

Claude was used to locate figure and parameter values in the source papers, to
write and debug the code in `run.py`, to check algebra and units, and to draft
prose. The model structure, the choice of `w` as the deciding quantity, and the
reading of the result are mine, and I have checked every figure number, every
quoted value and every equation against the original papers. Replace this
paragraph with your own account before submitting if your use differed.

## FAIR self-assessment

**Findable.** It is not. This is a course package with no DOI, no persistent
identifier and no entry in any registry; it exists as a folder. What it would
take is a deposit with a landing page and a resolvable identifier, which for a
package this small means something like a Zenodo record minted from a tagged
release. The inputs it depends on are findable even though the package is not:
the Cello UCF has a DOI, and the Riglar figures are in a published paper.

**Accessible.** Partly. Everything needed to rerun it is in the folder and
nothing is fetched at runtime, so there is no link that can rot and no service
that can go down. But access to the folder is access to the course submission,
which is not open, and there is no protocol by which anyone else could retrieve
it. Depositing it would fix this at the same stroke as findability.

**Interoperable.** Mostly yes, and deliberately. Parameters are CSV with
explicit units, outputs are PNG and JSON rather than a pickled object or a
notebook, and the gate data is the UCF as deposited rather than a hand-copied
subset, so it can be diffed against the original. The weak point is that
concentrations are in micromolar and promoter activity in Cello RPU with the
conversion living inside the sensor function, so a reader who wants to swap in
a different sensor has to read the code to find where the units meet.

**Reusable.** This is where the package is strongest, because the question M3
asks is a sensitivity question and the package is built to be re-run with
different assumptions. Changing one assumption means editing one row of
`parameters.csv`; `run.py` reads the table rather than hard-coding values, so a
reader can set the leak to their own measured value and rerun in ten seconds.
The licence is not stated, which is a real gap for reuse by anyone outside the
course. The limits are documented rather than hidden: the two rungs that are
never readable appear in `numbers.json` as nulls rather than being dropped, and
the commit distribution keeps the cells that never switch.
