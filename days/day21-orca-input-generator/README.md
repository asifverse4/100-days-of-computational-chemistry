# Day 21: ORCA input generator

**What:** Writes ORCA input files (`.inp`) for DFT jobs from XYZ geometries: single points, geometry optimizations, frequencies, optimization plus frequencies, and TDDFT excited states, with an optional implicit solvent. Before it writes anything it checks the things that waste cluster time when they are wrong: the spin state against the number of electrons, whether the basis set and the dispersion correction exist for every element, whether the solvent is available in the chosen model, whether a 3c method was given a second basis set, and whether atoms sit on top of each other.
**Why:** Phase 3 of the roadmap is DFT and xTB workflows, and it starts with getting a clean input. A typo in a keyword or a wrong multiplicity is found only after the job has waited in a queue. This makes the inputs consistent across a set of molecules, and finds the avoidable mistakes at your desk.

**I could not run ORCA here.** The tool writes inputs and checks them; nothing was run through ORCA. The keywords were taken from the ORCA manual (see "What I checked in the manual" below), but run any new kind of input once on a small molecule before you submit a batch.

## Install
No packages are needed beyond Python 3.10 or newer.

## Usage
Start from an XYZ geometry (for example one written by Day 2). A preset sets the method, basis set and job together:
```bash
python tool.py example/ethanol.xyz --preset opt-freq --solvent water -o ethanol.inp
```
```
# structure: ethanol from ethanol.xyz, 9 atoms, 26 electrons
# charge 0, multiplicity 1 (the lowest one consistent with the number of electrons: check the spin state)
! B3LYP def2-SVP D3BJ TightSCF Opt Freq CPCM(water)
%pal nprocs 4 end
%maxcore 2000
* xyz 0 1
C     -0.88831100     0.16700300    -0.02731600
C      0.46575300    -0.51155900    -0.03679500
...
```
The `!` line is the ORCA simple input: B3LYP with the D3BJ dispersion correction, the def2-SVP basis set, tight SCF convergence, a geometry optimization followed by a frequency calculation, and the C-PCM water model. The coordinates come from the Day 2 RDKit geometry.

TDDFT (UV-vis excited states) with a different solvent:
```bash
python tool.py example/benzene.xyz --preset tddft --solvent acetonitrile --nprocs 8 --maxcore 3000 -o benzene_tddft.inp
```
```
! CAM-B3LYP def2-TZVP TightSCF CPCM(acetonitrile)
%pal nprocs 8 end
%maxcore 3000
%tddft
  nroots 10
end
```
A composite 3c method has its own basis set and corrections, so none is written:
```bash
python tool.py example/aspirin.xyz --preset 3c-opt-freq -o aspirin_3c.inp
```
```
! R2SCAN-3C TightSCF Opt Freq
%pal nprocs 4 end
%maxcore 2000
```
A folder or a multi-structure XYZ file gives one input per structure, and `--table` sets the charge and multiplicity of those that differ (a CSV with the columns `name`, `charge` and `mult`):
```bash
python tool.py example/ions.xyz --preset sp-tzvp --table example/charges.csv --outdir jobs --run-script
```
The first structure is the OH radical (9 electrons, a doublet, so `UKS` is added):
```
# charge 0, multiplicity 2
! B3LYP def2-TZVP D3BJ UKS
%pal nprocs 4 end
%maxcore 2000
* xyz 0 2
```
For the hydroxide anion, the tool warns that anions usually need diffuse functions and that none of the basis sets offered here has them. `--run-script` also writes `run_all.sh`, which runs every input with ORCA (set `ORCA=/full/path/to/orca`, because ORCA must be called by its full path for parallel jobs).

The example outputs are in `example/output/`. The geometries in `example/` are the Day 2 RDKit geometries, plus two **illustrative, not optimized** OH geometries in `ions.xyz`.

## Options
| Option | Meaning |
|---|---|
| `--preset` | `opt-freq` (B3LYP, def2-SVP, optimization and frequencies), `sp-tzvp` (B3LYP, def2-TZVP, single point), `tddft` (CAM-B3LYP, def2-TZVP, 10 states), `3c-opt-freq` (r2SCAN-3c). These are common starting points, not recommendations for your system |
| `--method`, `--basis`, `--job` | override or replace the preset. Methods: `--list-methods`. Basis sets: def2-SVP, def2-TZVP, def2-TZVPP, def2-QZVP. Jobs: `sp`, `opt`, `freq`, `opt-freq`, `tddft` |
| `--charge`, `--mult`, `--table` | the charge (default 0) and spin multiplicity (default: the lowest one consistent with the electrons, and the file says so). Flags win over the table |
| `--solvent`, `--solvent-model` | an implicit solvent by the names of the ORCA manual (`--list-solvents`), with `cpcm` (default) or `smd` (ORCA 6) |
| `--dispersion` | `auto` (D3BJ for B3LYP, PBE0, PBE, TPSS, BP86; none otherwise), `d3bj`, `d3zero`, `d4` or `none` |
| `--grid`, `--scf`, `--opt-level` | the integration grid (`auto` gives DefGrid3 for M062X), SCF convergence (`auto`: normal for single points, tight for the other jobs) and optimization tightness (`normal`, `tight`, `verytight`) |
| `--nroots`, `--no-tda`, `--triplets` | TDDFT: number of states (default 10), switch off the Tamm-Dancoff approximation, singlet-to-triplet states (closed-shell only) |
| `--nprocs`, `--maxcore` | cores (default 4) and memory per core in MB (default 2000) |
| `--orca-version` | 6 (default) or 5. SMD is only offered for 6 |
| `--extra-keywords` | words added to the `!` line unchanged. You are responsible for them |
| `--reference-xyz` | write `* xyzfile` and a separate `.xyz` instead of embedding the coordinates |
| `-o`, `--outdir`, `--run-script` | one output file, an output folder (default `orca_inputs`), and the script that runs them all |

## What it checks
It skips a structure with an error (the others are still written, and the exit code is 1) when:
- the multiplicity is impossible for the number of electrons, with the fix in the message (for example "26 electrons (even) cannot have multiplicity 2: the multiplicity must be odd")
- two atoms are closer than 0.5 A (and warns below 0.7 A)
- an element is outside what the method covers: the def2 basis sets run from H to Rn, the D3 correction up to Pu, D4 up to Lr, B97-3c and PBEh-3c up to Pu, r2SCAN-3c up to Lr
- the settings are inconsistent: a 3c method with a basis set, dispersion or grid; a functional that already contains its dispersion (WB97X-D3, WB97X-D4) with another correction; D3BJ for M062X; a basis set that is not offered; TDDFT with a 3c method; `--triplets` for an open-shell system; a solvent that is not in the chosen model (ammonia, phenol and the conductor model are C-PCM only); SMD with ORCA 5

A functional given without a basis set is rejected, because ORCA would silently fall back to def2-SVP. Every file it writes is also run through a syntax check (a first `!` line, blocks closed with `end`, a well-formed coordinates block). If that check ever fails, the file is not written and the tool says so.

## What I checked in the manual
The input syntax and the data tables were checked against the ORCA 6.0 and 6.1 manuals and tutorials (FACCTS and MPI Muelheim sites) and, for the grid advice, the ORCA input library:

| Verified | Source |
|---|---|
| input structure: `!` line, `%pal nprocs N end`, `%maxcore`, `* xyz charge mult`, `* xyzfile`, comment lines starting with `#` | manual, general structure of the input file |
| the functional keywords (B3LYP, PBE0, PBE, TPSS, BP86, M062X, CAM-B3LYP, WB97X-D3, WB97X-D4) and the 3c methods (R2SCAN-3C, B97-3C, PBEH-3C), and that a functional alone defaults to a small basis set | manual, density functional theory and composite methods |
| the element limits of the 3c methods (up to Pu, r2SCAN-3c up to Lr) | manual, composite methods and change log |
| `D3BJ`, `D3ZERO`, `D4`; D3 up to Z = 94 and D4 up to Z = 103; "not all methods are parametrized for all damping options"; no dispersion keyword with VV10 functionals | manual, dispersion corrections |
| RI and RIJCOSX are on by default in the simple input for DFT, so none are written | manual, DFT and RI |
| `DefGrid1/2/3`, with a finer grid advised for Minnesota functionals | manual and input library |
| `CPCM(solvent)` and `SMD(solvent)` and the solvent names | manual, solvation models (the table is the source of `--list-solvents`) |
| the `%tddft nroots N end` block, TDA on by default, `tda false`, `triplets` | manual and tutorial, excited states and UV-vis |
| `TightSCF`, `TightOpt` | examples in the manual |

The solvent table is copied from the ORCA 6.0 manual. The manual says the SMD library has 179 solvents, and the copy in the tool has exactly 179 SMD rows, which a test checks. Solvents whose names contain spaces and have no alias are left out, because I could not confirm how to write them in the input.

**Not verified** (I list them so you know where to look first if ORCA complains):
- the names `def2-TZVPP` and `def2-QZVP` (standard, but not looked up), and whether `UKS` is required for open-shell DFT (it is a valid keyword and harmless)
- in which ORCA 5 release each 3c method first appeared. I only checked ORCA 6
- whether ORCA has D3ZERO parameters for M062X (the manual says that M06 has zero damping only). The tool allows `--dispersion d3zero` for M062X and ORCA will stop with a clear message if it does not
- the SMD syntax for ORCA 5 (a `%cpcm` block, which I did not verify), so SMD is only offered for ORCA 6
- whether the def2 basis sets cover the lanthanides in your ORCA version (the tool warns for Ce to Lu)

## Test
```bash
pytest days/day21-orca-input-generator
```
The tests check the element and solvent tables (including the 179 count), the spin-state rules against hand-worked electron counts, every compatibility rule, the keyword line and a complete input against exact text, the syntax checker (including a bug it caught in itself, where `%maxcore` was wrongly treated as a block), a sweep over every method, job, solvent and spin state that checks every accepted combination produces a clean input with no repeated keyword, the readers, and every command line error.

## Limitations
- **Nothing was run through ORCA.** The syntax check only knows the rules in this tool. It cannot tell you that a keyword is wrong for your ORCA version.
- It offers a short list of functionals, four def2 basis sets and the solvents in the manual's table. Use `--extra-keywords` for anything else, at your own risk.
- No constraints, scans, transition-state searches, ECP choices, auxiliary basis sets, frozen core or multi-job inputs.
- No diffuse functions, which anions and excited states often need. The tool warns about anions but not about excited states.
- The default `auto` dispersion is D3BJ for five common functionals and none for the others. Whether a dispersion correction is right for your system is your decision.
- ORCA 6.1 changes and new keywords may appear after this was written. Check the manual of the version you run.
- Parallel jobs need more cores than `--nprocs` is allowed to use on some clusters: use the value your scheduler gives you.

## Next
Day 22: Psi4 input generator.
