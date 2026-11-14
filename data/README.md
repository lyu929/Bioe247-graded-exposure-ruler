# Input data and where it came from

## `Eco1C1G1T1.UCF.json`

The Cello 2.0 user constraint file for the *E. coli* gate library, as
deposited, not edited. Twenty NOT gates built from twelve orthogonal repressor
families, each with a measured response function parameterised by `ymax`,
`ymin`, `K` and `n` in relative promoter units.

- Obtained from <https://github.com/CIDARLAB/Cello-UCF>, path
  `files/v2/ucf/Eco/Eco1C1G1T1.UCF.json`.
- Archived release: Zenodo 10.5281/zenodo.4676314.
- Method paper: Jones, T. S., Oliveira, S. M. D., Myers, C. J., Voigt, C. A. &
  Densmore, D. Genetic circuit design automation with Cello 2.0.
  *Nature Protocols* **17**, 1097–1113 (2022).

`run.py` reads the gate parameters out of this file at run time. They are not
copied into `parameters.csv`, so there is no retyped number to drift.

## Not included here

The quantities taken from Riglar, D. T. *et al.*, *Nature Biotechnology*
**35**, 653–658 (2017) are single values read off named figures, so they are
rows in `parameters.csv` with the figure named in the source column rather than
files in this folder. They are the EC50 interval (Fig. 1c), the generation time
behind the dilution rate (Fig. 3a), the colonies scored per sample (Methods)
and the span the ladder is asked to cover (Fig. 2i and the accompanying text).
