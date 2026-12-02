# What caps the resolution of a memory ladder?

Haolin Lyu, BioE 247, Fall 2026.

A graded exposure ruler is a panel of memory strains whose commit thresholds are
staggered across a signal range, so that the pattern of committed strains
localises the peak signal instead of merely reporting that it occurred. M2 named
one quantity that has to come out right: `w`, the multiplicative width of a
rung's population commit curve, required to reach `w <= 4.0`. M3 computed it and
it did not come out.

This package now asks the wider question M3 exposed. A ladder's rung count is
capped from three directions at once, and the three ceilings can be put in the
same units and compared. They are not close: parts allow 6 rungs, the sampling
depth allows 10, and the sensor's measured cooperativity allows 3. Parts were
never scarce. Precision was.

## What this reproduces

Every number and figure in the M3 write-up, and the three results added since.

| In the write-up | Here |
|---|---|
| Figure 1, commit thresholds available from the parts library | `outputs/rungs.png` |
| Figure 2, rung width and rung survival against cell-to-cell variation | `outputs/width.png` |
| Open-loop fit sensitivity in `n_X` | `outputs/nsens.png` |
| The three ceilings on `K`, in the same units | `outputs/ceilings.png`, `numbers.json: ceilings` |
| Threshold at a saddle-node against threshold at an expression level | `outputs/arch.png`, `numbers.json: architecture` |
| The leak, measured rather than assumed | `numbers.json: leak` |
| The enumeration: 20 gates, 12 families, 36 bistable pairs, `K_avail` = 6 | `numbers.json: enumeration` |
| The result against `w <= 4.0` at the M2 nominal parameters | `numbers.json: m2_nominal` |
| The leak and span sweeps | `numbers.json: sweep_sigma`, `sweep_span` |
| Noise amplification at the saddle-node | `numbers.json: root_cause_noise_amplification` |

The M3 submission is tagged `m3-submission`, so the numbers the M3 PDF cites
stay reproducible at that tag even as this branch moves on.

### The three results added since M3

**The span ceiling.** The sensor's usable band, taken as the 10 to 90 percent
range of its dose response, spans `9^(2/h)` in signal. With the measured
`h = 1.5 +/- 0.1` that is 19-fold (16 to 23), which holds `K = 3.1` rungs at
`w = 4`. The figure does not depend on the parts library, the leak, or the
cell-to-cell variation. The design asked for three decades, so it is short by a
factor of 53.

**The leak is measured, not assumed.** M3 relaxed the leak tenfold, to 0.005
RPU, to make anything readable at all, and every sweep after that used the
relaxed value. That value implies a 1000-fold sensor. The measured best across
every RBS, promoter truncation, copy number and growth condition variant in the
source is 84-fold, which puts the leak at 0.060 RPU, and the source states that
this fold change carries no autofluorescence subtraction. It reports no
autofluorescence value anywhere, so a correction cannot be read off it. What
can be read off it is a bound: the lowest OFF reported for this sensor in any
condition is 23 MEFL, so autofluorescence is at most 23, and correcting the
anaerobic pair on that bound reaches 92-fold at the very most. The requirement
is 11 to 12 times beyond what the sensor does.

One caveat belongs with that bound. The paper's Materials section says all
aerobic TtrSR values are autofluorescence-subtracted, while its Results say
S. baltica TtrSR data are not subtracted, and it does not resolve the two. If
the 23 MEFL figure is already subtracted it bounds nothing, and then the only
defensible number is the uncorrected 84-fold, which is the worse case for the
design and the one the headline uses.

**The threshold mechanism is what costs the precision.** A comparator commits
when an expression level crosses a reference, so variation reaches the threshold
unamplified. A toggle commits at a saddle-node, where the same variation is
amplified by the tangency. Run on one rung, at one target signal, through one
sensor: the saddle-node rung stops being readable at `sigma = 0.10`, while the
expression-level rung is still readable at 0.30 and crosses `w = 4` near 0.28.
Both are capped above by the same 19-fold span, which is why the published
integrase comparator ladder also stopped at three.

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

The result is most sensitive to two parameters, and since M3 both have been
replaced by measured values from the paper that characterises this sensor.

`h`, the Hill coefficient, was an assumption in M2 and M3 with the note that two
component systems are typically 1 to 2. It is measured at `1.5 +/- 0.1`. The
guess was right, and the measurement now carries an error bar that propagates
into the span ceiling, which is where it matters: `K` stays at 3 across the
whole of that error bar.

`f_0`, the promoter leak, was assumed at 0.05 RPU. It is measured at 0.060 RPU,
obtained as `f_max` divided by the sensor's measured 84-fold dynamic range. M2's
assumption was 19 percent optimistic, which is close. The relaxed 0.005 RPU that
M3 fell back on is not close: it is 12-fold beyond the measured best, and
nothing in the source reaches it. Both values are kept in the table, as `f_0`
and `f_0_m2`, so the comparison can be rerun.

`K_S` remains an assumption, but it is no longer unanchored. The sensor alone is
measured at 50 uM aerobic and reported about 17-fold more sensitive anaerobic,
so roughly 3 uM, while the composed circuit in vivo sits at 0.38 to 0.85 uM.
The composition therefore shifts the apparent threshold down by a factor of
several, which is exactly the point M1 made about reading `K_S` off the reported
EC50.

Eleven of the twenty-six parameters are still labelled `assumption`, which is
honest for a design that has not been built, and one fewer than M3 had out of
eighteen.

## Methods note: AI use

Claude was used to check my reasoning, to write the code in `run.py`. I have checked every quoted value and every equation against the source papers.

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
