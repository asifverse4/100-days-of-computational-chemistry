"""Day 21: ORCA input generator.

Write ORCA input files (.inp) for DFT jobs from XYZ geometries, with the checks that catch the mistakes that
waste cluster time: wrong spin state for the number of electrons, a basis set or dispersion correction the elements
do not have, a solvent the chosen model does not support, a 3c method given a second basis set, atoms on top of
each other. Single points, optimizations, frequencies and TDDFT, with an optional implicit solvent.

The keywords follow the ORCA 6 manual (ORCA 5 is also accepted). This tool does not run ORCA.

Usage:
    python tool.py example/ethanol.xyz --preset opt-freq -o ethanol.inp
    python tool.py example/ --preset tddft --solvent acetonitrile --outdir jobs --run-script
    python tool.py example/ --method M062X --basis def2-TZVP --job sp --solvent water --solvent-model smd
    python tool.py ions.xyz --preset sp-tzvp --table example/charges.csv --outdir jobs
"""
import argparse
import csv
import math
import re
import stat
import sys
from dataclasses import dataclass
from pathlib import Path

ELEMENTS = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K",
    "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb",
    "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs",
    "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta",
    "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa",
    "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr",
]
ATOMIC_NUMBER = {symbol: z for z, symbol in enumerate(ELEMENTS, 1)}

# Limits from the ORCA 6 manual: D3 corrections cover elements up to Pu, D4 up to Lr.
D3_MAX_Z, D4_MAX_Z = 94, 103
DEF2_MAX_Z = 86  # the def2 basis sets run from H to Rn
MIN_DISTANCE_ERROR, MIN_DISTANCE_WARNING = 0.5, 0.7  # angstrom

# Implicit solvents: columns C-PCM and SMD of "table:list-solvents" in the ORCA 6.0 manual (the other solvation
# models in that table are not used here). Each row is: names separated by " / " | C-PCM | SMD.
# The manual says the SMD library has 179 solvents, and tests count the SMD column against that number.
SOLVENT_TABLE = """
1,1,1-trichloroethane | X | X
1,1,2-trichloroethane | X | X
1,2,4-trimethylbenzene | X | X
1,2-dibromoethane | X | X
1,2-dichloroethane | X | X
1,2-ethanediol | X | X
1,4-dioxane / dioxane | X | X
1-bromo-2-methylpropane | X | X
1-bromooctane / bromooctane | X | X
1-bromopentane | X | X
1-bromopropane | X | X
1-butanol / butanol | X | X
1-chlorohexane / chlorohexane | X | X
1-chloropentane | X | X
1-chloropropane | X | X
1-decanol / decanol | X | X
1-fluorooctane | X | X
1-heptanol / heptanol | X | X
1-hexanol / hexanol | X | X
1-hexene | X | X
1-hexyne | X | X
1-iodobutane | X | X
1-iodohexadecane / hexadecyliodide | X | X
1-iodopentane | X | X
1-iodopropane | X | X
1-nitropropane | X | X
1-nonanol / nonanol | X | X
1-octanol / octanol | X | X
1-pentanol / pentanol | X | X
1-pentene | X | X
1-propanol / propanol | X | X
2,2,2-trifluoroethanol | X | X
2,2,4-trimethylpentane / isooctane | X | X
2,4-dimethylpentane | X | X
2,4-dimethylpyridine | X | X
2,6-dimethylpyridine | X | X
2-bromopropane | X | X
2-butanol / secbutanol | X | X
2-chlorobutane | X | X
2-heptanone | X | X
2-hexanone | X | X
2-methoxyethanol / methoxyethanol | X | X
2-methyl-1-propanol / isobutanol | X | X
2-methyl-2-propanol | X | X
2-methylpentane | X | X
2-methylpyridine / 2methylpyridine | X | X
2-nitropropane | X | X
2-octanone | X | X
2-pentanone | X | X
2-propanol / isopropanol | X | X
2-propen-1-ol | X | X
e-2-pentene | X | X
3-methylpyridine | X | X
3-pentanone | X | X
4-heptanone | X | X
4-methyl-2-pentanone / 4methyl2pentanone | X | X
4-methylpyridine | X | X
5-nonanone | X | X
acetic acid / aceticacid | X | X
acetone | X | X
acetonitrile / mecn / ch3cn | X | X
acetophenone | X | X
ammonia | X |
aniline | X | X
anisole | X | X
benzaldehyde | X | X
benzene | X | X
benzonitrile | X | X
benzyl alcohol / benzylalcohol | X | X
bromobenzene | X | X
bromoethane | X | X
bromoform | X | X
butanal | X | X
butanoic acid | X | X
butanone | X | X
butanonitrile | X | X
butyl ethanoate / butyl acetate / butylacetate | X | X
butylamine | X | X
n-butylbenzene / butylbenzene | X | X
sec-butylbenzene / secbutylbenzene | X | X
tert-butylbenzene / tbutylbenzene | X | X
carbon disulfide / carbondisulfide / cs2 | X | X
carbon tetrachloride / ccl4 | X | X
chlorobenzene | X | X
chloroform / chcl3 | X | X
a-chlorotoluene | X | X
o-chlorotoluene | X | X
conductor | X |
m-cresol / mcresol | X | X
o-cresol | X | X
cyclohexane | X | X
cyclohexanone | X | X
cyclopentane | X | X
cyclopentanol | X | X
cyclopentanone | X | X
decalin | X | X
cis-decalin | X | X
n-decane / decane | X | X
dibromomethane | X | X
dibutylether | X | X
o-dichlorobenzene / odichlorobenzene | X | X
e-1,2-dichloroethene | X | X
z-1,2-dichloroethene | X | X
dichloromethane / ch2cl2 / dcm | X | X
diethyl ether / diethylether | X | X
diethyl sulfide | X | X
diethylamine | X | X
diiodomethane | X | X
diisopropyl ether / diisopropylether | X | X
cis-1,2-dimethylcyclohexane | X | X
dimethyl disulfide | X | X
n,n-dimethylacetamide / dimethylacetamide | X | X
n,n-dimethylformamide / dimethylformamide / dmf | X | X
dimethylsulfoxide / dmso | X | X
diphenylether | X | X
dipropylamine | X | X
n-dodecane / dodecane | X | X
ethanethiol | X | X
ethanol | X | X
ethyl acetate / ethylacetate / ethanoate | X | X
ethyl methanoate | X | X
ethyl phenyl ether / ethoxybenzene | X | X
ethylbenzene | X | X
fluorobenzene | X | X
formamide | X | X
formic acid | X | X
furan / furane | |
n-heptane / heptane | X | X
n-hexadecane / hexadecane | X | X
n-hexane / hexane | X | X
hexanoic acid | X | X
iodobenzene | X | X
iodoethane | X | X
iodomethane | X | X
isopropylbenzene | X | X
p-isopropyltoluene / isopropyltoluene | X | X
mesitylene | X | X
methanol | X | X
methyl benzoate | X | X
methyl butanoate | X | X
methyl ethanoate | X | X
methyl methanoate | X | X
methyl propanoate | X | X
n-methylaniline | X | X
methylcyclohexane | X | X
n-methylformamide / methylformamide | X | X
nitrobenzene / phno2 | X | X
nitroethane | X | X
nitromethane / meno2 | X | X
o-nitrotoluene / onitrotoluene | X | X
n-nonane / nonane | X | X
n-octane / octane | X | X
n-pentadecane / pentadecane | X | X
octanol(wet) / wetoctanol / woctanol | |
pentanal | X | X
n-pentane / pentane | X | X
pentanoic acid | X | X
pentyl ethanoate | X | X
pentylamine | X | X
perfluorobenzene / hexafluorobenzene | X | X
phenol | X |
propanal | X | X
propanoic acid | X | X
propanonitrile | X | X
propyl ethanoate | X | X
propylamine | X | X
pyridine | X | X
tetrachloroethene / c2cl4 | X | X
tetrahydrofuran / thf | X | X
tetrahydrothiophene-s,s-dioxide / tetrahydrothiophenedioxide / sulfolane | X | X
tetralin | X | X
thiophene | X | X
thiophenol | X | X
toluene | X | X
trans-decalin | X | X
tributylphosphate | X | X
trichloroethene | X | X
triethylamine | X | X
n-undecane / undecane | X | X
water / h2o | X | X
xylene | X | X
m-xylene | X | X
o-xylene | X | X
p-xylene | X | X
"""


def parse_solvents(table: str = SOLVENT_TABLE) -> list[tuple[tuple[str, ...], bool, bool]]:
    """Rows of (names, supported by C-PCM, supported by SMD)."""
    rows = []
    for line in table.strip().splitlines():
        names, cpcm, smd = (part.strip() for part in line.split("|"))
        rows.append((tuple(n.strip() for n in names.split(" / ")), cpcm == "X", smd == "X"))
    return rows


def solvent_lookup() -> dict[str, tuple[str, bool, bool]]:
    """Every name that can be typed without spaces, mapped to (the name to write, C-PCM ok, SMD ok)."""
    lookup: dict[str, tuple[str, bool, bool]] = {}
    for names, cpcm, smd in parse_solvents():
        usable = [n for n in names if " " not in n]
        if not usable:
            continue  # a name with spaces and no alias: not offered, because the input syntax for it is unverified
        for name in usable:
            lookup[name.lower()] = (usable[0], cpcm, smd)
    return lookup


@dataclass(frozen=True)
class Method:
    key: str
    orca: str  # the keyword as written in the ORCA manual
    kind: str  # "dft" or "composite"
    dispersions: tuple[str, ...]  # corrections that may be requested: d3bj, d3zero, d4, none
    auto_dispersion: str
    auto_grid: str | None = None
    max_z: int | None = None  # element limit of a composite method
    builtin_dispersion: bool = False
    note: str = ""


METHODS = (
    Method("b3lyp", "B3LYP", "dft", ("d3bj", "d4", "none"), "d3bj"),
    Method("pbe0", "PBE0", "dft", ("d3bj", "d4", "none"), "d3bj"),
    Method("pbe", "PBE", "dft", ("d3bj", "d4", "none"), "d3bj"),
    Method("tpss", "TPSS", "dft", ("d3bj", "d4", "none"), "d3bj"),
    Method("bp86", "BP86", "dft", ("d3bj", "d4", "none"), "d3bj"),
    Method("m062x", "M062X", "dft", ("d3zero", "d4", "none"), "none", auto_grid="defgrid3",
           note="Minnesota functional: D3 with zero damping (the manual says M06 has no BJ parameters), finer grid"),
    Method("cam-b3lyp", "CAM-B3LYP", "dft", ("none",), "none", note="range-separated hybrid, common for TDDFT"),
    Method("wb97x-d3", "WB97X-D3", "dft", ("none",), "none", builtin_dispersion=True),
    Method("wb97x-d4", "WB97X-D4", "dft", ("none",), "none", builtin_dispersion=True),
    Method("r2scan-3c", "R2SCAN-3C", "composite", ("none",), "none", max_z=103,
           note="composite method: own basis set and corrections"),
    Method("b97-3c", "B97-3C", "composite", ("none",), "none", max_z=94, note="composite method"),
    Method("pbeh-3c", "PBEH-3C", "composite", ("none",), "none", max_z=94, note="composite method"),
)
METHOD_BY_KEY = {m.key: m for m in METHODS}

BASES = {"def2-svp": "def2-SVP", "def2-tzvp": "def2-TZVP", "def2-tzvpp": "def2-TZVPP", "def2-qzvp": "def2-QZVP"}
DISPERSION_KEYWORD = {"d3bj": "D3BJ", "d3zero": "D3ZERO", "d4": "D4"}
GRIDS = {"defgrid1": "DefGrid1", "defgrid2": "DefGrid2", "defgrid3": "DefGrid3"}
OPT_KEYWORD = {"normal": "Opt", "tight": "TightOpt", "verytight": "VeryTightOpt"}
SCF_KEYWORD = {"normal": None, "tight": "TightSCF", "verytight": "VeryTightSCF"}
JOBS = ("sp", "opt", "freq", "opt-freq", "tddft")
SINGLE_LINE_DIRECTIVES = {"%maxcore"}  # settings that are one line and have no 'end' (all the others are blocks)

PRESETS = {
    "opt-freq": {"method": "b3lyp", "basis": "def2-svp", "job": "opt-freq"},
    "sp-tzvp": {"method": "b3lyp", "basis": "def2-tzvp", "job": "sp"},
    "tddft": {"method": "cam-b3lyp", "basis": "def2-tzvp", "job": "tddft"},
    "3c-opt-freq": {"method": "r2scan-3c", "basis": None, "job": "opt-freq"},
}


@dataclass
class Settings:
    method: Method
    basis: str | None
    job: str
    charge: int | None = None
    mult: int | None = None
    solvent: str | None = None
    solvent_model: str = "cpcm"
    dispersion: str = "auto"
    grid: str = "auto"
    scf: str = "auto"
    opt_level: str = "normal"
    nroots: int = 10
    tda: bool = True
    triplets: bool = False
    nprocs: int = 4
    maxcore: int = 2000
    orca_version: int = 6
    extra_keywords: str = ""
    reference_xyz: bool = False


@dataclass
class Structure:
    name: str
    symbols: list[str]
    coords: list[tuple[float, float, float]]
    comment: str = ""
    source: str = ""


# ---------- reading geometries ----------
def norm_symbol(token: str) -> str:
    if not re.fullmatch(r"[A-Za-z]{1,2}", token):
        raise ValueError(f"not an element symbol: {token!r}")
    return token[0].upper() + token[1:].lower()


def parse_xyz(text: str, source: str = "") -> list[tuple[list[str], list[tuple[float, float, float]], str]]:
    """Every structure in an XYZ file (one or several frames): (symbols, coordinates, comment line)."""
    lines, i, frames = text.splitlines(), 0, []
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        try:
            n = int(lines[i].split()[0])
        except ValueError:
            raise ValueError(f"{source}: line {i + 1}: expected an atom count, got {lines[i].strip()!r}") from None
        if n <= 0 or i + 2 + n > len(lines):
            raise ValueError(f"{source}: line {i + 1}: the frame declares {n} atoms but the file does not have them")
        symbols, coords = [], []
        for j in range(n):
            parts = lines[i + 2 + j].split()
            if len(parts) < 4:
                raise ValueError(f"{source}: line {i + 3 + j}: expected 'symbol x y z'")
            try:
                symbols.append(norm_symbol(parts[0]))
                coords.append((float(parts[1]), float(parts[2]), float(parts[3])))
            except ValueError as err:
                raise ValueError(f"{source}: line {i + 3 + j}: {err}") from None
        frames.append((symbols, coords, lines[i + 1].strip()))
        i += 2 + n
    if not frames:
        raise ValueError(f"{source}: no structures found")
    return frames


def safe_name(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.+-]", "_", name).strip("._") or "molecule"


def read_structures(inputs: list[str]) -> list[Structure]:
    """Structures from XYZ files and folders of XYZ files. Several frames in one file get _001, _002, ... names."""
    files: list[Path] = []
    for arg in inputs:
        p = Path(arg)
        if p.is_dir():
            found = sorted(p.glob("*.xyz"))
            if not found:
                raise ValueError(f"no .xyz files in {p}")
            files += found
        elif p.is_file():
            files.append(p)
        else:
            raise ValueError(f"not found: {arg}")
    structures, used = [], set()
    for path in files:
        try:
            frames = parse_xyz(path.read_text(), path.name)
        except OSError as err:
            raise ValueError(f"cannot read {path}: {err.strerror}") from None
        for k, (symbols, coords, comment) in enumerate(frames, 1):
            base = safe_name(path.stem) + (f"_{k:03d}" if len(frames) > 1 else "")
            name, n = base, 2
            while name in used:
                name, n = f"{base}_{n}", n + 1
            used.add(name)
            source = path.name + (f" (frame {k})" if len(frames) > 1 else "")
            structures.append(Structure(name, symbols, coords, comment, source))
    return structures


def read_table(path: Path) -> dict[str, tuple[int | None, int | None]]:
    """name -> (charge, multiplicity) from a CSV with columns name, charge and optionally mult."""
    try:
        rows = list(csv.DictReader(path.read_text().splitlines()))
    except OSError as err:
        raise ValueError(f"cannot read {path}: {err.strerror}") from None
    if not rows or "name" not in {k.strip().lower() for k in rows[0]}:
        raise ValueError(f"{path}: expected a CSV with a 'name' column and 'charge' and/or 'mult' columns")
    table: dict[str, tuple[int | None, int | None]] = {}
    for n, raw in enumerate(rows, 2):
        row = {k.strip().lower(): (v or "").strip() for k, v in raw.items() if k}
        try:
            charge = int(row["charge"]) if row.get("charge") else None
            mult = int(row["mult"]) if row.get("mult") else None
        except ValueError:
            raise ValueError(f"{path}: line {n}: charge and mult must be whole numbers") from None
        if row["name"] in table:
            raise ValueError(f"{path}: line {n}: {row['name']!r} appears twice")
        table[row["name"]] = (charge, mult)
    return table


# ---------- checks on a structure ----------
def electron_count(symbols: list[str], charge: int) -> int:
    return sum(ATOMIC_NUMBER[s] for s in symbols) - charge


def lowest_multiplicity(n_electrons: int) -> int:
    return 1 if n_electrons % 2 == 0 else 2


def spin_problem(n_electrons: int, mult: int) -> str | None:
    """Why this multiplicity is impossible for this number of electrons, or None."""
    if mult < 1:
        return f"multiplicity must be at least 1, got {mult}"
    unpaired = mult - 1
    if n_electrons < 0:
        return "the charge takes away more electrons than the molecule has"
    if unpaired > n_electrons:
        return f"{unpaired} unpaired electrons are more than the {n_electrons} electrons there are"
    if (n_electrons - unpaired) % 2:
        parity = "even" if n_electrons % 2 == 0 else "odd"
        needed = "odd (1, 3, 5, ...)" if n_electrons % 2 == 0 else "even (2, 4, 6, ...)"
        return f"{n_electrons} electrons ({parity}) cannot have multiplicity {mult}: the multiplicity must be {needed}"
    return None


def min_distance(coords: list[tuple[float, float, float]]) -> tuple[float, int, int] | None:
    best = None
    for i in range(len(coords)):
        for j in range(i + 1, len(coords)):
            d = math.dist(coords[i], coords[j])
            if best is None or d < best[0]:
                best = (d, i, j)
    return best


def resolve_dispersion(settings: Settings) -> str:
    """The dispersion correction that will be written: d3bj, d3zero, d4 or none."""
    if settings.dispersion == "auto":
        return settings.method.auto_dispersion
    return settings.dispersion


def validate(structure: Structure, settings: Settings, charge: int, mult: int) -> tuple[list[str], list[str]]:
    """(errors, warnings) for one structure under these settings."""
    errors, warnings = [], []
    method, symbols = settings.method, structure.symbols
    unknown = sorted({s for s in symbols if s not in ATOMIC_NUMBER})
    if unknown:
        return [f"unknown element symbol(s): {', '.join(unknown)}"], []
    max_z = max(ATOMIC_NUMBER[s] for s in symbols)
    problem = spin_problem(electron_count(symbols, charge), mult)
    if problem:
        errors.append(problem)
    close = min_distance(structure.coords)
    if close and close[0] < MIN_DISTANCE_ERROR:
        errors.append(f"atoms {close[1] + 1} ({symbols[close[1]]}) and {close[2] + 1} ({symbols[close[2]]}) are only "
                      f"{close[0]:.3f} A apart: the geometry is broken or has duplicate atoms")
    elif close and close[0] < MIN_DISTANCE_WARNING:
        warnings.append(f"atoms {close[1] + 1} and {close[2] + 1} are only {close[0]:.3f} A apart: check the geometry")
    if method.kind == "composite":
        if max_z > (method.max_z or 0):
            errors.append(f"{method.orca} is not available beyond element {method.max_z} (this structure has Z up to {max_z})")
    elif settings.basis and settings.basis.lower().startswith("def2"):
        if max_z > DEF2_MAX_Z:
            errors.append(f"the def2 basis sets run from H to Rn (Z = {DEF2_MAX_Z}), this structure has Z up to {max_z}")
        elif any(58 <= ATOMIC_NUMBER[s] <= 71 for s in symbols):
            warnings.append("lanthanides (Ce to Lu): check that your ORCA version provides the def2 basis set for them")
    dispersion = resolve_dispersion(settings)
    limit = {"d3bj": D3_MAX_Z, "d3zero": D3_MAX_Z, "d4": D4_MAX_Z}.get(dispersion)
    if limit and max_z > limit:
        errors.append(f"the {DISPERSION_KEYWORD[dispersion]} correction covers elements up to Z = {limit}, "
                      f"this structure has Z up to {max_z}")
    if charge < 0 and method.kind == "dft":
        warnings.append("negatively charged system: anions usually need diffuse functions, and none of the basis sets "
                        "offered here has them")
    if settings.job == "tddft" and settings.triplets and mult != 1:
        errors.append("--triplets is only for closed-shell (multiplicity 1) systems")
    if settings.solvent and settings.solvent_model == "smd" and settings.orca_version < 6:
        errors.append("SMD is offered for ORCA 6 only (its simple-input syntax SMD(solvent)); use CPCM or --orca-version 6")
    return errors, warnings


def check_settings(settings: Settings) -> list[str]:
    """Problems with the settings themselves, before any structure is looked at."""
    errors, method = [], settings.method
    if settings.job not in JOBS:
        errors.append(f"unknown job {settings.job!r}")
    if method.kind == "composite":
        if settings.basis:
            errors.append(f"{method.orca} defines its own basis set: do not give --basis")
        if settings.dispersion not in ("auto", "none"):
            errors.append(f"{method.orca} includes its own dispersion correction: do not give --dispersion")
        if settings.grid != "auto":
            errors.append(f"{method.orca} sets its own integration grid: do not give --grid")
        if settings.job == "tddft":
            errors.append("TDDFT with a composite 3c method is not offered here: use a hybrid functional such as CAM-B3LYP")
    else:
        if not settings.basis:
            errors.append(f"{method.orca} needs a basis set: give --basis (without one ORCA would silently use def2-SVP)")
        elif settings.basis.lower() not in BASES:
            errors.append(f"unknown basis set {settings.basis!r}. Choose from: {', '.join(BASES.values())}")
        if settings.dispersion not in ("auto", *method.dispersions):
            if method.builtin_dispersion:
                errors.append(f"{method.orca} already contains its dispersion correction: do not add another")
            else:
                errors.append(f"--dispersion {settings.dispersion} is not offered for {method.orca} "
                              f"(choose from: {', '.join(method.dispersions)})")
        if settings.grid not in ("auto", *GRIDS):
            errors.append(f"unknown grid {settings.grid!r}. Choose from: {', '.join(GRIDS)}")
    if settings.solvent:
        entry = solvent_lookup().get(settings.solvent.lower().replace(" ", ""))
        if entry is None:
            errors.append(f"unknown solvent {settings.solvent!r}. See --list-solvents (the names of the ORCA manual)")
        elif settings.solvent_model == "smd" and not entry[2]:
            errors.append(f"{entry[0]} is not in the SMD library: use --solvent-model cpcm")
        elif settings.solvent_model == "cpcm" and not entry[1]:
            errors.append(f"{entry[0]} is not available for C-PCM")
    if settings.nprocs < 1:
        errors.append("--nprocs must be at least 1")
    if settings.maxcore < 100:
        errors.append("--maxcore must be at least 100 (MB per core)")
    if settings.nroots < 1:
        errors.append("--nroots must be at least 1")
    if settings.orca_version not in (5, 6):
        errors.append("--orca-version must be 5 or 6")
    return errors


# ---------- writing the input ----------
def keyword_tokens(settings: Settings, mult: int) -> list[str]:
    """The words of the '!' line."""
    method = settings.method
    tokens = [method.orca]
    if method.kind == "dft":
        tokens.append(BASES[settings.basis.lower()])
        dispersion = resolve_dispersion(settings)
        if dispersion != "none":
            tokens.append(DISPERSION_KEYWORD[dispersion])
        grid = method.auto_grid if settings.grid == "auto" else settings.grid
        if grid:
            tokens.append(GRIDS[grid])
    if mult > 1:
        tokens.append("UKS")
    scf = settings.scf
    if scf == "auto":
        scf = "normal" if settings.job == "sp" else "tight"
    if SCF_KEYWORD[scf]:
        tokens.append(SCF_KEYWORD[scf])
    if settings.job in ("opt", "opt-freq"):
        tokens.append(OPT_KEYWORD[settings.opt_level])
    if settings.job in ("freq", "opt-freq"):
        tokens.append("Freq")
    if settings.solvent:
        name = solvent_lookup()[settings.solvent.lower().replace(" ", "")][0]
        tokens.append(f"{'SMD' if settings.solvent_model == 'smd' else 'CPCM'}({name})")
    tokens += settings.extra_keywords.split()
    return tokens


def xyz_lines(structure: Structure) -> list[str]:
    return [f"{s:<2} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(structure.symbols, structure.coords)]


def build_input(structure: Structure, settings: Settings, charge: int, mult: int, mult_chosen: bool = False,
                xyz_name: str | None = None) -> str:
    """The text of the ORCA input file."""
    n_elec = electron_count(structure.symbols, charge)
    spin_note = " (the lowest one consistent with the number of electrons: check the spin state)" if mult_chosen else ""
    lines = [
        "# Generated by Day 21 of 100 Days of Computational Chemistry (ORCA input generator). Check before you run.",
        f"# structure: {structure.name} from {structure.source or 'input'}, {len(structure.symbols)} atoms, {n_elec} electrons",
        f"# charge {charge}, multiplicity {mult}{spin_note}",
        "! " + " ".join(keyword_tokens(settings, mult)),
        f"%pal nprocs {settings.nprocs} end",
        f"%maxcore {settings.maxcore}",
    ]
    if settings.job == "tddft":
        lines += ["%tddft", f"  nroots {settings.nroots}"]
        if not settings.tda:
            lines.append("  tda false")
        if settings.triplets:
            lines.append("  triplets true")
        lines.append("end")
    if xyz_name:
        lines.append(f"* xyzfile {charge} {mult} {xyz_name}")
    else:
        lines += [f"* xyz {charge} {mult}", *xyz_lines(structure), "*"]
    return "\n".join(lines) + "\n"


def check_input(text: str) -> list[str]:
    """A syntax check of an input this tool wrote (it does not replace running ORCA). Returns the problems found."""
    problems = []
    lines = [ln.rstrip() for ln in text.splitlines()]
    body = [ln for ln in lines if ln.strip() and not ln.lstrip().startswith("#")]
    if not body or not body[0].startswith("!"):
        problems.append("the first line after the comments must start with '!'")
    if sum(1 for ln in body if ln.startswith("!")) != 1:
        problems.append("there must be exactly one '!' line")
    open_block = None
    for ln in body:
        words = ln.split()
        if ln.startswith("*"):
            break
        if open_block:
            if words[0].lower() == "end":
                open_block = None
        elif words[0].lower() == "end":
            problems.append("an 'end' line without a block to close")
        elif ln.startswith("%") and words[0].lower() not in SINGLE_LINE_DIRECTIVES and words[-1].lower() != "end":
            open_block = words[0]
    if open_block:
        problems.append(f"the block {open_block} is never closed with 'end'")
    star = [i for i, ln in enumerate(body) if ln.startswith("*")]
    if not star:
        problems.append("no coordinates block ('* xyz charge mult' or '* xyzfile charge mult file')")
        return problems
    head = body[star[0]].split()
    header_ok = len(head) >= 4 and head[1] in ("xyz", "xyzfile") and re.fullmatch(r"-?\d+", head[2]) and re.fullmatch(r"\d+", head[3])
    if not header_ok:
        problems.append(f"bad coordinates header: {body[star[0]]!r}")
    elif head[1] == "xyz":
        if len(star) != 2 or body[star[1]].strip() != "*":
            problems.append("the '* xyz' block must end with a line that holds only '*'")
        else:
            for ln in body[star[0] + 1:star[1]]:
                parts = ln.split()
                try:
                    ok = len(parts) == 4 and parts[0] in ATOMIC_NUMBER and all(math.isfinite(float(v)) for v in parts[1:])
                except ValueError:
                    ok = False
                if not ok:
                    problems.append(f"bad atom line: {ln!r}")
    elif len(head) != 5:
        problems.append("'* xyzfile' needs a charge, a multiplicity and a file name")
    return problems


def describe(settings: Settings, mult: int) -> str:
    return " ".join(keyword_tokens(settings, mult))


# ---------- the command line ----------
def build_settings(args) -> Settings:
    preset = PRESETS[args.preset] if args.preset else {}
    method_key = (args.method or preset.get("method") or "").lower()
    if not method_key:
        raise ValueError("give --preset or --method")
    if method_key not in METHOD_BY_KEY:
        raise ValueError(f"unknown method {args.method!r}. Choose from: {', '.join(m.orca for m in METHODS)}")
    basis = args.basis if args.basis is not None else preset.get("basis")
    job = args.job or preset.get("job") or "sp"
    return Settings(METHOD_BY_KEY[method_key], basis, job, args.charge, args.mult, args.solvent, args.solvent_model,
                    args.dispersion, args.grid, args.scf, args.opt_level, args.nroots, not args.no_tda, args.triplets,
                    args.nprocs, args.maxcore, args.orca_version, args.extra_keywords or "", args.reference_xyz)


def list_methods() -> str:
    lines = []
    for m in METHODS:
        extra = f"dispersion: {', '.join(m.dispersions)} (default {m.auto_dispersion})" if m.kind == "dft" else f"up to Z = {m.max_z}"
        lines.append(f"{m.orca:<10} {m.kind:<9} {extra}" + (f"   {m.note}" if m.note else ""))
    return "\n".join(lines)


def list_solvents() -> str:
    rows = sorted({(v[0], v[1], v[2]) for v in solvent_lookup().values()})
    return "\n".join(f"{name:<45} C-PCM {'yes' if c else 'no':<3}  SMD {'yes' if s else 'no'}" for name, c, s in rows)


def write_run_script(outdir: Path, written: list[Path]) -> Path:
    script = outdir / "run_all.sh"
    body = ["#!/bin/bash", "# Runs every input with ORCA. ORCA must be called with its full path for parallel jobs.",
            'ORCA="${ORCA:-$(which orca)}"', 'if [ -z "$ORCA" ]; then echo "set ORCA=/full/path/to/orca" >&2; exit 2; fi',
            'cd "$(dirname "$0")" || exit 2']
    body += [f'"$ORCA" {p.name} > {p.stem}.out' for p in written]
    script.write_text("\n".join(body) + "\n", newline="\n")
    script.chmod(script.stat().st_mode | stat.S_IXUSR)
    return script


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="*", help="XYZ files or folders of XYZ files (a file may hold several structures)")
    ap.add_argument("--preset", choices=sorted(PRESETS), help="a starting point: method, basis set and job together")
    ap.add_argument("--method", help="functional or composite method (see --list-methods)")
    ap.add_argument("--basis", help=f"basis set: {', '.join(BASES.values())} (not for 3c methods)")
    ap.add_argument("--job", choices=JOBS, help="sp, opt, freq, opt-freq or tddft")
    ap.add_argument("--charge", type=int, help="total charge (default 0, or from --table)")
    ap.add_argument("--mult", type=int, help="spin multiplicity (default: the lowest consistent with the electrons)")
    ap.add_argument("--table", help="CSV with columns name, charge and mult, for structures that differ")
    ap.add_argument("--solvent", help="implicit solvent, by the names of the ORCA manual (see --list-solvents)")
    ap.add_argument("--solvent-model", choices=["cpcm", "smd"], default="cpcm", help="cpcm (default) or smd (ORCA 6)")
    ap.add_argument("--dispersion", choices=["auto", "d3bj", "d3zero", "d4", "none"], default="auto")
    ap.add_argument("--grid", choices=["auto", *GRIDS], default="auto", help="DFT integration grid (auto: DefGrid3 for M062X)")
    ap.add_argument("--scf", choices=["auto", "normal", "tight", "verytight"], default="auto",
                    help="SCF convergence (auto: normal for sp, tight otherwise)")
    ap.add_argument("--opt-level", choices=sorted(OPT_KEYWORD), default="normal", help="geometry optimization tightness")
    ap.add_argument("--nroots", type=int, default=10, help="TDDFT excited states (default 10)")
    ap.add_argument("--no-tda", action="store_true", help="TDDFT without the Tamm-Dancoff approximation")
    ap.add_argument("--triplets", action="store_true", help="TDDFT triplet states (closed-shell systems)")
    ap.add_argument("--nprocs", type=int, default=4, help="processor cores (default 4)")
    ap.add_argument("--maxcore", type=int, default=2000, help="memory per core in MB (default 2000)")
    ap.add_argument("--orca-version", type=int, default=6, help="5 or 6 (default 6)")
    ap.add_argument("--extra-keywords", help="words added to the '!' line as they are (you are responsible for them)")
    ap.add_argument("--reference-xyz", action="store_true",
                    help="write '* xyzfile' and a separate .xyz instead of embedding the coordinates")
    ap.add_argument("-o", "--output", help="output file when there is exactly one structure")
    ap.add_argument("--outdir", default="orca_inputs", help="output folder (default orca_inputs)")
    ap.add_argument("--run-script", action="store_true", help="also write run_all.sh, which runs every input with ORCA")
    ap.add_argument("--list-methods", action="store_true")
    ap.add_argument("--list-solvents", action="store_true")
    ap.add_argument("--list-presets", action="store_true")
    args = ap.parse_args()

    if args.list_methods:
        print(list_methods())
        return 0
    if args.list_solvents:
        print(list_solvents())
        return 0
    if args.list_presets:
        print("\n".join(" ".join(filter(None, (f"{k:<12}", v["method"], v["basis"], v["job"]))) for k, v in PRESETS.items()))
        return 0
    try:
        if not args.inputs:
            raise ValueError("give at least one XYZ file or folder")
        settings = build_settings(args)
        problems = check_settings(settings)
        if problems:
            raise ValueError("; ".join(problems))
        structures = read_structures(args.inputs)
        table = read_table(Path(args.table)) if args.table else {}
        if args.output and len(structures) != 1:
            raise ValueError(f"-o needs exactly one structure, found {len(structures)}: use --outdir")
        unknown = sorted(set(table) - {s.name for s in structures})
    except ValueError as err:
        print(f"error: {err}", file=sys.stderr)
        return 2
    if unknown:
        print(f"[warn] --table has names that match no structure: {', '.join(unknown)}", file=sys.stderr)

    outdir = Path(args.outdir)
    written, skipped = [], 0
    for s in structures:
        t_charge, t_mult = table.get(s.name, (None, None))
        charge = args.charge if args.charge is not None else (t_charge if t_charge is not None else 0)
        mult = args.mult if args.mult is not None else t_mult
        chosen = mult is None
        if chosen:
            mult = 1 if any(sym not in ATOMIC_NUMBER for sym in s.symbols) else lowest_multiplicity(electron_count(s.symbols, charge))
        errors, warnings = validate(s, settings, charge, mult)
        for w in warnings:
            print(f"[warn] {s.name}: {w}", file=sys.stderr)
        if errors:
            print(f"[skip] {s.name}: {'; '.join(errors)}", file=sys.stderr)
            skipped += 1
            continue
        path = Path(args.output) if args.output else outdir / f"{s.name}.inp"
        xyz_name = f"{s.name}.xyz" if settings.reference_xyz else None
        text = build_input(s, settings, charge, mult, chosen, xyz_name)
        broken = check_input(text)
        if broken:  # a bug in this tool, never the user's fault
            print(f"[skip] {s.name}: internal syntax check failed: {'; '.join(broken)}", file=sys.stderr)
            skipped += 1
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, newline="\n")
        if xyz_name:
            (path.parent / xyz_name).write_text("\n".join([str(len(s.symbols)), s.name, *xyz_lines(s)]) + "\n", newline="\n")
        written.append(path)
        print(f"[ok] {s.name} -> {path} ({describe(settings, mult)}; charge {charge}, multiplicity {mult})")
    if args.run_script and written:
        print(f"Wrote {write_run_script(outdir, written)}")
    print(f"{len(written)} inputs written, {skipped} skipped")
    return 1 if skipped else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BrokenPipeError:  # e.g. piping into `head`
        sys.exit(0)
