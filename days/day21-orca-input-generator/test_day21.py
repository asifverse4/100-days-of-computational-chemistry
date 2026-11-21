import csv
import itertools
import math
import os
import stat
from pathlib import Path

import pytest
import tool

EXAMPLE = Path(__file__).parent / "example"
WATER = tool.Structure("water", ["O", "H", "H"], [(0.0, 0.0, 0.1173), (0.0, 0.7572, -0.4692), (0.0, -0.7572, -0.4692)],
                       source="water.xyz")


def settings(method="b3lyp", basis="def2-svp", job="sp", **kw):
    return tool.Settings(tool.METHOD_BY_KEY[method], basis, job, **kw)


def structure(symbols, coords=None):
    coords = coords or [(3.0 * k, 0.0, 0.0) for k in range(len(symbols))]
    return tool.Structure("s", symbols, coords)


def run(monkeypatch, *argv):
    monkeypatch.setattr("sys.argv", ["tool.py", *map(str, argv)])
    return tool.main()


# ---------- the reference data ----------
def test_element_table():
    assert len(tool.ELEMENTS) == 103 and len(set(tool.ELEMENTS)) == 103
    for symbol, z in {"H": 1, "C": 6, "Fe": 26, "Rn": 86, "Pu": 94, "Lr": 103}.items():
        assert tool.ATOMIC_NUMBER[symbol] == z


def test_solvent_table_matches_the_manual_counts():
    rows = tool.parse_solvents()
    assert sum(1 for _, _, smd in rows if smd) == 179  # "the SMD library has 179 solvents" (ORCA 6.0 manual)
    assert sum(1 for _, cpcm, _ in rows if cpcm) == 182
    assert sorted(n[0] for n, cpcm, smd in rows if cpcm and not smd) == ["ammonia", "conductor", "phenol"]
    assert sorted(n[0] for n, cpcm, smd in rows if not cpcm and not smd) == ["furan", "octanol(wet)"]


@pytest.mark.parametrize("typed, written", [("water", "water"), ("H2O", "water"), ("MeCN", "acetonitrile"),
                                            ("dmso", "dimethylsulfoxide"), ("DMF", "n,n-dimethylformamide"),
                                            ("THF", "tetrahydrofuran"), ("acetic acid", "aceticacid"),
                                            ("CH2Cl2", "dichloromethane"), ("hexane", "n-hexane")])
def test_solvent_aliases_resolve_to_the_name_written(typed, written):
    assert tool.solvent_lookup()[typed.lower().replace(" ", "")][0] == written


def test_names_with_spaces_and_no_alias_are_not_offered():
    lookup = tool.solvent_lookup()
    assert "butanoic acid" not in lookup and "butanoicacid" not in lookup and "formicacid" not in lookup


def test_methods_are_consistent():
    keys = [m.key for m in tool.METHODS]
    assert len(keys) == len(set(keys))
    for m in tool.METHODS:
        assert m.orca.upper() == m.orca  # written as in the manual
        if m.kind == "composite":
            assert m.max_z and m.dispersions == ("none",)
        if m.builtin_dispersion:
            assert m.dispersions == ("none",)
        assert m.auto_dispersion in m.dispersions
    assert tool.METHOD_BY_KEY["m062x"].dispersions == ("d3zero", "d4", "none")
    assert tool.METHOD_BY_KEY["m062x"].auto_grid == "defgrid3"
    assert (tool.METHOD_BY_KEY["r2scan-3c"].max_z, tool.METHOD_BY_KEY["b97-3c"].max_z) == (103, 94)


# ---------- spin state and geometry ----------
@pytest.mark.parametrize("n_electrons, mult, ok", [
    (10, 1, True), (10, 3, True), (10, 2, False), (9, 2, True), (9, 1, False), (9, 4, True), (16, 3, True),
    (1, 2, True), (1, 4, False), (0, 1, True), (-1, 1, False),
])
def test_spin_problem(n_electrons, mult, ok):
    assert (tool.spin_problem(n_electrons, mult) is None) == ok


def test_spin_messages():
    assert "must be odd (1, 3, 5, ...)" in tool.spin_problem(10, 2)
    assert "must be even (2, 4, 6, ...)" in tool.spin_problem(9, 1)
    assert "more than the 2 electrons" in tool.spin_problem(2, 6)
    assert "multiplicity must be at least 1" in tool.spin_problem(4, 0)
    assert "takes away more electrons" in tool.spin_problem(-2, 1)


def test_electron_count_and_default_multiplicity():
    assert tool.electron_count(WATER.symbols, 0) == 10 and tool.electron_count(WATER.symbols, 1) == 9
    assert tool.electron_count(["O", "H"], -1) == 10
    assert tool.lowest_multiplicity(10) == 1 and tool.lowest_multiplicity(9) == 2


def test_min_distance():
    d, i, j = tool.min_distance(WATER.coords)
    assert (i, j) == (0, 1) and d == pytest.approx(math.hypot(0.7572, 0.1173 + 0.4692))  # the O-H distance, 0.958 A
    assert tool.min_distance([(0, 0, 0)]) is None
    assert tool.min_distance([(0, 0, 0), (3, 4, 0)])[0] == 5.0


def test_validate_geometry_thresholds():
    assert tool.validate(structure(["H", "H"], [(0, 0, 0), (0.74, 0, 0)]), settings(), 0, 1)[0] == []
    errors, _ = tool.validate(structure(["H", "H"], [(0, 0, 0), (0.3, 0, 0)]), settings(), 0, 1)
    assert any("only 0.300 A apart" in e for e in errors)
    errors, warnings = tool.validate(structure(["C", "C"], [(0, 0, 0), (0.6, 0, 0)]), settings(), 0, 1)
    assert errors == [] and any("0.600 A apart" in w for w in warnings)


def test_validate_spin():
    assert any("must be odd" in e for e in tool.validate(WATER, settings(), 0, 2)[0])
    assert tool.validate(WATER, settings(), 1, 2)[0] == []  # H2O+ : 9 electrons, doublet
    assert tool.validate(WATER, settings(), 0, 3)[0] == []


def test_validate_element_limits():
    errors, _ = tool.validate(structure(["Am"]), settings(), 0, 6)  # 95 electrons: odd, so a sextet fits
    assert any("def2 basis sets run from H to Rn" in e for e in errors)
    assert any("D3BJ correction covers elements up to Z = 94" in e for e in errors)
    assert tool.validate(structure(["Rn"]), settings(), 0, 1)[0] == []
    errors, _ = tool.validate(structure(["Am"]), settings("b97-3c", None), 0, 6)
    assert any("not available beyond element 94" in e for e in errors)
    assert tool.validate(structure(["Am"]), settings("r2scan-3c", None), 0, 6)[0] == []
    assert tool.validate(structure(["Lr"]), settings("r2scan-3c", None), 0, 2)[0] == []
    assert any("lanthanides" in w for w in tool.validate(structure(["Ce"]), settings(), 0, 2)[1])
    assert tool.validate(structure(["Xx"]), settings(), 0, 1)[0] == ["unknown element symbol(s): Xx"]


def test_validate_charge_triplets_and_smd():
    anion = structure(["O", "H"], [(0, 0, 0), (0, 0, 0.96)])
    assert any("diffuse functions" in w for w in tool.validate(anion, settings(), -1, 1)[1])
    td = settings("cam-b3lyp", "def2-tzvp", "tddft", triplets=True)
    assert any("--triplets" in e for e in tool.validate(WATER, td, 1, 2)[0])
    assert tool.validate(WATER, td, 0, 1)[0] == []
    smd5 = settings(solvent="water", solvent_model="smd", orca_version=5)
    assert any("SMD is offered for ORCA 6 only" in e for e in tool.validate(WATER, smd5, 0, 1)[0])


# ---------- checks on the settings ----------
@pytest.mark.parametrize("kwargs, fragment", [
    ({"method": "r2scan-3c", "basis": "def2-svp"}, "defines its own basis set"),
    ({"method": "r2scan-3c", "basis": None, "dispersion": "d3bj"}, "includes its own dispersion"),
    ({"method": "r2scan-3c", "basis": None, "grid": "defgrid3"}, "sets its own integration grid"),
    ({"method": "r2scan-3c", "basis": None, "job": "tddft"}, "TDDFT with a composite 3c method"),
    ({"basis": None}, "needs a basis set"),
    ({"basis": "6-31g"}, "unknown basis set"),
    ({"method": "wb97x-d3", "dispersion": "d3bj"}, "already contains its dispersion"),
    ({"method": "m062x", "dispersion": "d3bj"}, "not offered for M062X"),
    ({"grid": "defgrid9"}, "unknown grid"),
    ({"solvent": "unobtainium"}, "unknown solvent"),
    ({"solvent": "ammonia", "solvent_model": "smd"}, "not in the SMD library"),
    ({"solvent": "furan"}, "not available for C-PCM"),
    ({"nprocs": 0}, "--nprocs must be at least 1"),
    ({"maxcore": 50}, "--maxcore must be at least 100"),
    ({"nroots": 0}, "--nroots must be at least 1"),
    ({"orca_version": 4}, "--orca-version must be 5 or 6"),
    ({"job": "scan"}, "unknown job"),
])
def test_settings_problems(kwargs, fragment):
    problems = tool.check_settings(settings(**kwargs))
    assert any(fragment in p for p in problems), problems


def test_settings_that_are_fine():
    assert tool.check_settings(settings()) == []
    assert tool.check_settings(settings("r2scan-3c", None, "opt-freq")) == []
    assert tool.check_settings(settings(solvent="ammonia")) == []  # C-PCM only is allowed with C-PCM
    assert tool.check_settings(settings(solvent="dmso", solvent_model="smd")) == []
    assert tool.check_settings(settings("m062x", "def2-tzvp", dispersion="d3zero")) == []


# ---------- the keyword line ----------
def words(**kw):
    method = kw.pop("method", "b3lyp")
    basis = kw.pop("basis", "def2-svp" if tool.METHOD_BY_KEY[method].kind == "dft" else None)
    return tool.keyword_tokens(settings(method, basis, kw.pop("job", "sp"), **kw), 1)


def test_keyword_tokens_golden():
    assert words() == ["B3LYP", "def2-SVP", "D3BJ"]  # a single point keeps the default SCF convergence
    assert words(job="opt-freq", solvent="water") == ["B3LYP", "def2-SVP", "D3BJ", "TightSCF", "Opt", "Freq", "CPCM(water)"]
    assert words(method="m062x", basis="def2-tzvp") == ["M062X", "def2-TZVP", "DefGrid3"]
    assert words(method="m062x", basis="def2-tzvp", dispersion="d3zero") == ["M062X", "def2-TZVP", "D3ZERO", "DefGrid3"]
    assert words(method="b3lyp", dispersion="d4") == ["B3LYP", "def2-SVP", "D4"]
    assert words(method="wb97x-d3", basis="def2-tzvp") == ["WB97X-D3", "def2-TZVP"]  # its dispersion is part of the name
    assert words(method="r2scan-3c", job="opt") == ["R2SCAN-3C", "TightSCF", "Opt"]
    assert words(job="freq", scf="verytight") == ["B3LYP", "def2-SVP", "D3BJ", "VeryTightSCF", "Freq"]
    assert words(job="opt", opt_level="tight") == ["B3LYP", "def2-SVP", "D3BJ", "TightSCF", "TightOpt"]
    assert words(grid="defgrid1", dispersion="none") == ["B3LYP", "def2-SVP", "DefGrid1"]
    assert words(job="tddft", method="cam-b3lyp", basis="def2-tzvp") == ["CAM-B3LYP", "def2-TZVP", "TightSCF"]


def test_keyword_tokens_spin_solvent_and_extras():
    assert tool.keyword_tokens(settings(), 2)[3] == "UKS" and "UKS" not in tool.keyword_tokens(settings(), 1)
    assert words(solvent="water", solvent_model="smd")[-1] == "SMD(water)"
    assert words(solvent="H2O")[-1] == "CPCM(water)"
    assert words(solvent="MeCN")[-1] == "CPCM(acetonitrile)"
    assert words(extra_keywords="NoFrozenCore  LargePrint")[-2:] == ["NoFrozenCore", "LargePrint"]


# ---------- the input file ----------
WATER_SP = """# Generated by Day 21 of 100 Days of Computational Chemistry (ORCA input generator). Check before you run.
# structure: water from water.xyz, 3 atoms, 10 electrons
# charge 0, multiplicity 1
! B3LYP def2-SVP D3BJ
%pal nprocs 4 end
%maxcore 2000
* xyz 0 1
O      0.00000000     0.00000000     0.11730000
H      0.00000000     0.75720000    -0.46920000
H      0.00000000    -0.75720000    -0.46920000
*
"""


def test_water_single_point_exact_text():
    assert tool.build_input(WATER, settings(), 0, 1) == WATER_SP


def test_input_header_and_options():
    text = tool.build_input(WATER, settings(nprocs=16, maxcore=3500), 0, 1, mult_chosen=True)
    assert "%pal nprocs 16 end" in text and "%maxcore 3500" in text
    assert "the lowest one consistent with the number of electrons: check the spin state" in text
    ref = tool.build_input(WATER, settings(), 0, 1, xyz_name="water.xyz")
    assert "* xyzfile 0 1 water.xyz" in ref and "O      0.0" not in ref and ref.rstrip().endswith("water.xyz")


def test_tddft_block():
    s = settings("cam-b3lyp", "def2-tzvp", "tddft", nroots=20, tda=False, triplets=True)
    assert "%tddft\n  nroots 20\n  tda false\n  triplets true\nend\n" in tool.build_input(WATER, s, 0, 1)
    plain = tool.build_input(WATER, settings("cam-b3lyp", "def2-tzvp", "tddft"), 0, 1)
    assert "%tddft\n  nroots 10\nend\n" in plain and "tda" not in plain


def test_output_is_deterministic():
    s = settings(job="opt-freq", solvent="water")
    assert tool.build_input(WATER, s, 0, 1) == tool.build_input(WATER, s, 0, 1)


# ---------- the syntax check ----------
def test_syntax_check_accepts_real_inputs_and_regression_for_maxcore():
    assert tool.check_input(WATER_SP) == []  # %maxcore is a one-line setting, not a block
    assert tool.check_input(tool.build_input(WATER, settings("cam-b3lyp", "def2-tzvp", "tddft"), 0, 1)) == []
    assert tool.check_input(tool.build_input(WATER, settings(), 0, 1, xyz_name="w.xyz")) == []


@pytest.mark.parametrize("edit, fragment", [
    (lambda t: t.replace("! B3LYP def2-SVP D3BJ\n", ""), "must start with '!'"),
    (lambda t: t.replace("%maxcore 2000\n", "%maxcore 2000\n! HF\n"), "exactly one '!' line"),
    (lambda t: t.replace("%pal nprocs 4 end", "%pal nprocs 4"), "never closed"),
    (lambda t: t.replace("%maxcore 2000\n", "%maxcore 2000\nend\n"), "'end' line without a block"),
    (lambda t: t.replace("* xyz 0 1", "* zyx 0 1"), "bad coordinates header"),
    (lambda t: t.replace("* xyz 0 1", "* xyz 0"), "bad coordinates header"),
    (lambda t: t.replace("* xyz 0 1", "* xyz 0 0.5"), "bad coordinates header"),
    (lambda t: t.rstrip().rstrip("*"), "must end with a line"),
    (lambda t: t.replace("O      0.00000000", "Q      0.00000000"), "bad atom line"),
    (lambda t: t.replace("0.75720000", "abc"), "bad atom line"),
    (lambda t: t[: t.index("* xyz")], "no coordinates block"),
])
def test_syntax_check_finds_problems(edit, fragment):
    assert any(fragment in p for p in tool.check_input(edit(WATER_SP))), tool.check_input(edit(WATER_SP))


def test_syntax_check_xyzfile_form():
    assert any("needs a charge" in p for p in tool.check_input("! HF\n* xyzfile 0 1\n"))


def test_every_valid_combination_produces_a_clean_input():
    """Sweep methods, jobs, solvents and spin states: whatever the checks accept must pass the syntax check."""
    count = 0
    for method, job, solvent, model, mult in itertools.product(
            [m.key for m in tool.METHODS], tool.JOBS, [None, "water", "dmso"], ["cpcm", "smd"], [1, 2]):
        if solvent is None and model == "smd":
            continue
        basis = None if tool.METHOD_BY_KEY[method].kind == "composite" else "def2-tzvp"
        s = tool.Settings(tool.METHOD_BY_KEY[method], basis, job, solvent=solvent, solvent_model=model)
        if tool.check_settings(s):
            continue
        struct = structure(["O", "H"], [(0, 0, 0), (0, 0, 0.97)]) if mult == 2 else WATER
        errors, _ = tool.validate(struct, s, 0, mult)
        assert errors == [], (method, job, errors)
        text = tool.build_input(struct, s, 0, mult)
        assert tool.check_input(text) == [], (method, job, solvent, model, tool.check_input(text))
        bang = next(ln for ln in text.splitlines() if ln.startswith("!")).split()[1:]
        assert len(bang) == len({w.lower() for w in bang}), bang  # no keyword twice
        count += 1
    assert count > 150


# ---------- reading geometries and tables ----------
def test_parse_xyz_frames_and_errors():
    frames = tool.parse_xyz("2\nfirst\nO 0 0 0\nh 0 0 0.97\n\n1\nsecond\nHe 1 2 3\n", "f.xyz")
    assert len(frames) == 2 and frames[0][0] == ["O", "H"] and frames[1][2] == "second"
    for text, fragment in [("hello\n", "expected an atom count"), ("3\nc\nO 0 0 0\n", "does not have them"),
                           ("1\nc\nO 0 0\n", "expected 'symbol x y z'"), ("1\nc\nO a b c\n", "line 3"),
                           ("1\nc\nO1 0 0 0\n", "not an element symbol"), ("", "no structures")]:
        with pytest.raises(ValueError, match=fragment):
            tool.parse_xyz(text, "f.xyz")


def test_read_structures_names(tmp_path):
    (tmp_path / "a.xyz").write_text("1\nx\nHe 0 0 0\n")
    (tmp_path / "multi.xyz").write_text("1\nx\nHe 0 0 0\n1\ny\nNe 0 0 0\n")
    (tmp_path / "my mol.xyz").write_text("1\nx\nAr 0 0 0\n")
    assert [s.name for s in tool.read_structures([str(tmp_path)])] == ["a", "multi_001", "multi_002", "my_mol"]
    assert [s.name for s in tool.read_structures([str(tmp_path / "a.xyz"), str(tmp_path / "a.xyz")])] == ["a", "a_2"]
    with pytest.raises(ValueError, match="not found"):
        tool.read_structures([str(tmp_path / "missing.xyz")])
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(ValueError, match="no .xyz files"):
        tool.read_structures([str(empty)])


def test_read_table(tmp_path):
    p = tmp_path / "t.csv"
    p.write_text("name,charge,mult\nA,-1,1\nB,,2\nC,1,\n")
    assert tool.read_table(p) == {"A": (-1, 1), "B": (None, 2), "C": (1, None)}
    p.write_text("name,charge\nA,0\nA,1\n")
    with pytest.raises(ValueError, match="appears twice"):
        tool.read_table(p)
    p.write_text("name,charge\nA,x\n")
    with pytest.raises(ValueError, match="whole numbers"):
        tool.read_table(p)
    p.write_text("molecule,charge\nA,0\n")
    with pytest.raises(ValueError, match="'name' column"):
        tool.read_table(p)
    with pytest.raises(ValueError, match="cannot read"):
        tool.read_table(tmp_path / "missing.csv")


# ---------- the command ----------
def test_cli_single_file(tmp_path, monkeypatch, capsys):
    out = tmp_path / "ethanol.inp"
    assert run(monkeypatch, EXAMPLE / "ethanol.xyz", "--preset", "opt-freq", "--solvent", "water", "-o", out) == 0
    text = out.read_text()
    assert "! B3LYP def2-SVP D3BJ TightSCF Opt Freq CPCM(water)" in text
    assert "ethanol from ethanol.xyz, 9 atoms, 26 electrons" in text
    assert "[ok] ethanol" in capsys.readouterr().out and tool.check_input(text) == [] and "\r" not in text


def test_cli_folder_run_script_and_reference_xyz(tmp_path, monkeypatch):
    assert run(monkeypatch, EXAMPLE, "--preset", "tddft", "--outdir", tmp_path / "jobs", "--run-script",
               "--reference-xyz", "--nprocs", 8) == 0
    jobs = tmp_path / "jobs"
    assert sorted(p.name for p in jobs.glob("*.inp")) == ["aspirin.inp", "benzene.inp", "ethanol.inp", "ions_001.inp",
                                                           "ions_002.inp"]
    assert "* xyzfile 0 2 ions_001.xyz" in (jobs / "ions_001.inp").read_text() and (jobs / "aspirin.xyz").is_file()
    script = (jobs / "run_all.sh").read_text()
    assert script.startswith("#!/bin/bash") and '"$ORCA" aspirin.inp > aspirin.out' in script and "\r" not in script
    if os.name != "nt":
        assert (jobs / "run_all.sh").stat().st_mode & stat.S_IXUSR


def test_cli_table_overrides_and_flag_precedence(tmp_path, monkeypatch, capsys):
    table = EXAMPLE / "charges.csv"
    assert run(monkeypatch, EXAMPLE / "ions.xyz", "--preset", "sp-tzvp", "--table", table, "--outdir", tmp_path) == 0
    radical, anion = (tmp_path / "ions_001.inp").read_text(), (tmp_path / "ions_002.inp").read_text()
    assert "* xyz 0 2" in radical and "UKS" in radical and "* xyz -1 1" in anion and "UKS" not in anion
    assert "(the lowest one" not in radical  # the multiplicity came from the table
    assert "diffuse functions" in capsys.readouterr().err
    # flags beat the table: OH with --charge 1 has 8 electrons, so a singlet is fine for both structures
    assert run(monkeypatch, EXAMPLE / "ions.xyz", "--preset", "sp-tzvp", "--table", table, "--outdir", tmp_path / "b",
               "--charge", 1, "--mult", 1) == 0
    assert "* xyz 1 1" in (tmp_path / "b" / "ions_001.inp").read_text()
    assert "* xyz 1 1" in (tmp_path / "b" / "ions_002.inp").read_text()
    # --mult 1 makes the OH radical (9 electrons, the table says doublet) impossible: skipped, the anion is still written
    capsys.readouterr()
    assert run(monkeypatch, EXAMPLE / "ions.xyz", "--preset", "sp-tzvp", "--table", table, "--outdir", tmp_path / "c",
               "--mult", 1) == 1
    assert (tmp_path / "c" / "ions_002.inp").is_file() and not (tmp_path / "c" / "ions_001.inp").exists()
    assert "[skip] ions_001: 9 electrons (odd) cannot have multiplicity 1" in capsys.readouterr().err


def test_cli_chosen_multiplicity_note_and_unknown_table_names(tmp_path, monkeypatch, capsys):
    (tmp_path / "t.csv").write_text("name,charge,mult\nnothing_like_it,0,1\n")
    assert run(monkeypatch, EXAMPLE / "ethanol.xyz", "--preset", "sp-tzvp", "--table", tmp_path / "t.csv",
               "--outdir", tmp_path) == 0
    assert "match no structure: nothing_like_it" in capsys.readouterr().err
    assert "the lowest one consistent" in (tmp_path / "ethanol.inp").read_text()


def test_cli_skips_bad_structures_but_writes_the_rest(tmp_path, monkeypatch, capsys):
    (tmp_path / "good.xyz").write_text("3\nw\nO 0 0 0.117\nH 0 0.757 -0.469\nH 0 -0.757 -0.469\n")
    (tmp_path / "bad.xyz").write_text("2\nclash\nH 0 0 0\nH 0 0 0.2\n")
    assert run(monkeypatch, tmp_path, "--preset", "sp-tzvp", "--outdir", tmp_path / "out") == 1
    captured = capsys.readouterr()
    assert (tmp_path / "out" / "good.inp").is_file() and not (tmp_path / "out" / "bad.inp").exists()
    assert "[skip] bad: atoms 1 (H) and 2 (H) are only 0.200 A apart" in captured.err
    assert "1 inputs written, 1 skipped" in captured.out


def test_cli_spin_error_is_reported_per_structure(tmp_path, monkeypatch, capsys):
    assert run(monkeypatch, EXAMPLE / "ethanol.xyz", "--preset", "sp-tzvp", "--mult", 2, "--outdir", tmp_path) == 1
    assert "26 electrons (even) cannot have multiplicity 2" in capsys.readouterr().err


def test_cli_3c_and_m062x_examples(tmp_path, monkeypatch):
    assert run(monkeypatch, EXAMPLE / "benzene.xyz", "--preset", "3c-opt-freq", "--solvent", "water",
               "--solvent-model", "smd", "-o", tmp_path / "b.inp") == 0
    assert "! R2SCAN-3C TightSCF Opt Freq SMD(water)" in (tmp_path / "b.inp").read_text()
    assert run(monkeypatch, EXAMPLE / "benzene.xyz", "--method", "M062X", "--basis", "def2-TZVP", "--job", "sp",
               "-o", tmp_path / "m.inp") == 0
    assert "! M062X def2-TZVP DefGrid3" in (tmp_path / "m.inp").read_text()


def test_cli_lists(monkeypatch, capsys):
    assert run(monkeypatch, "--list-methods") == 0
    out = capsys.readouterr().out
    assert "R2SCAN-3C" in out and "up to Z = 103" in out and "M062X" in out
    assert run(monkeypatch, "--list-solvents") == 0
    out = capsys.readouterr().out
    assert "water" in out and "ammonia" in out and "SMD no" in out
    assert run(monkeypatch, "--list-presets") == 0
    assert "opt-freq" in capsys.readouterr().out


def test_cli_errors(tmp_path, monkeypatch, capsys):
    base = [EXAMPLE / "ethanol.xyz"]
    assert run(monkeypatch) == 2  # nothing given
    assert run(monkeypatch, *base) == 2  # no method
    assert run(monkeypatch, *base, "--method", "NOPE", "--basis", "def2-SVP") == 2
    assert run(monkeypatch, *base, "--method", "B3LYP") == 2  # no basis
    assert run(monkeypatch, *base, "--preset", "3c-opt-freq", "--basis", "def2-SVP") == 2
    assert run(monkeypatch, tmp_path / "missing.xyz", "--preset", "sp-tzvp") == 2
    assert run(monkeypatch, EXAMPLE, "--preset", "sp-tzvp", "-o", tmp_path / "x.inp") == 2  # several structures
    assert run(monkeypatch, *base, "--preset", "sp-tzvp", "--table", tmp_path / "missing.csv") == 2
    assert run(monkeypatch, *base, "--preset", "sp-tzvp", "--solvent", "ammonia", "--solvent-model", "smd") == 2
    err = capsys.readouterr().err
    for text in ("give at least one XYZ", "give --preset or --method", "unknown method 'NOPE'", "needs a basis set",
                 "defines its own basis set", "not found", "-o needs exactly one structure", "cannot read",
                 "not in the SMD library"):
        assert text in err, text


def test_examples_in_the_repository_parse():
    for name in ("ethanol", "benzene", "aspirin"):
        (s,) = tool.read_structures([str(EXAMPLE / f"{name}.xyz")])
        assert tool.validate(s, settings(), 0, 1)[0] == []
    names = [s.name for s in tool.read_structures([str(EXAMPLE / "ions.xyz")])]
    assert names == ["ions_001", "ions_002"]
    assert [r["name"] for r in csv.DictReader((EXAMPLE / "charges.csv").open())] == names
