"""
test_08_variogram_warnings.py
=============================
Warnings about variograms that are invalid or can't be confirmed as valid, and
where warnings end up in the log (after input, at the end of a run, on an error).

None of these warnings may stop a run.
"""

import pytest

from .test_01_input_parsing import HSU_DATASET, HSUS, ZONED_GRD


ISO = "1000 1000 0.0"          # Ranges and azimuth used unless a test changes them


def _t2p(variograms, secondaries=(), dim=2, nstruct=1, options="", flow_extra=""):
    """Texture-only input. variograms maps "Coarse", "Coarse:Rho", ... to structure lines."""
    lines = []
    for name, structures in variograms.items():
        lines.append(f"  CLASS {name}")
        if isinstance(structures, str):
            structures = [structures]
        for i, structure in enumerate(structures, start=1):
            nnear = "" if ":" in name or "%" in name else " 8"
            lines.append(f"    {i} {structure}{nnear}")
    covariates = ""
    if secondaries:
        covariates = f"BEGIN COVARIATES\n  Coarse {' '.join(secondaries)}\nEND COVARIATES\n"
    datasets = "".join(
        f"BEGIN DATASET\n  FILE {name}.csv\nEND DATASET\n" for name in ("Coarse", *secondaries)
    )
    return (
        "BEGIN OPTIONS\n"
        f"  MAX_VSTRUCT {nstruct}\n"
        f"  INTERP_DIM {dim}\n"
        "  INFER_LAST_CLASS\n"
        "  ONLY_TEXTURE\n"
        f"  {options}\n"
        "END OPTIONS\n"
        "BEGIN CLASSES\n  Coarse\n  Fine\nEND CLASSES\n"
        f"{covariates}{datasets}"
        "BEGIN FLOW_MODEL\n  TYPE GRID\n  GRID_FILE grid.grd\n"
        f"{flow_extra}"
        "END FLOW_MODEL\n"
        "BEGIN VARIOGRAMS\n" + "\n".join(lines) + "\nEND VARIOGRAMS\n"
    )


def _files(dataset, grd, secondaries=()):
    files = {"Coarse.csv": dataset, "grid.grd": grd}
    for name in secondaries:
        files[f"{name}.csv"] = dataset.replace("Coarse,Fine", f"{name},Unused", 1)
    return files


def _section(log, heading):
    """Lines of a warnings section, or [] if the section is missing."""
    lines = log.splitlines()
    title = f"--- {heading} WARNINGS ---"
    if title not in lines:
        return []
    start = lines.index(title) + 1
    section = []
    for line in lines[start:]:
        if not line.strip():
            break
        section.append(line)
    return section


@pytest.fixture
def run(run_t2p, minimal_dataset, minimal_grd):
    def _run(variograms, secondaries=(), **kwargs):
        return run_t2p(
            _t2p(variograms, secondaries, **kwargs),
            extra_files=_files(minimal_dataset, minimal_grd, secondaries),
        )
    return _run


def _cokriging(coarse, rho, cross):
    return {"Coarse": coarse, "Rho": rho, "Coarse:Rho": cross}


# ---------------------------------------------------------------------------
# 1. Single variograms
# ---------------------------------------------------------------------------

class TestDirectVariograms:

    @pytest.mark.parametrize("vtype, nugget, dim, expected", [
        ("Sph", 0.0, 2, None),
        ("Exp", 0.0, 2, None),
        ("Cir", 0.0, 2, None),
        ("Cir", 0.0, 3, "Cir is only valid in 1D and 2D"),
        ("Hol", 0.1, 2, "Hol is only valid in 1D"),
        ("Gau", 0.0, 2, "Gau with no nugget"),
        ("Gau", 0.1, 2, None),
    ])
    def test_type(self, run, vtype, nugget, dim, expected):
        shape = ISO if dim == 2 else "1000 1000 50 0 0 0"
        r = run({"Coarse": f"{vtype} {nugget} 1.0 {shape}"}, dim=dim)
        assert r.returncode == 0, r.combined
        warnings = _section(r.log, "INPUT")
        if expected is None:
            assert warnings == []
        else:
            assert len(warnings) == 1
            assert expected in warnings[0]
            assert "COARSE" in warnings[0]

    def test_gau_with_another_structure_is_not_flagged(self, run):
        r = run({"Coarse": [f"Gau 0.0 0.5 {ISO}", f"Exp 0.0 0.5 {ISO}"]}, nstruct=2)
        assert r.returncode == 0, r.combined
        assert _section(r.log, "INPUT") == []

    @pytest.mark.parametrize("vtype", ["Lin", "Pow"])
    @pytest.mark.parametrize("a_range, warns", [(60, True), (1000, False)])
    def test_range_against_data_spacing(self, run, vtype, a_range, warns):
        """Wells are 51-100 ft apart. Needs data locations, so it is a run warning."""
        r = run({"Coarse": f"{vtype} 0.1 1.0 {a_range} {a_range} 0.0"})
        assert r.returncode == 0, r.combined
        assert _section(r.log, "INPUT") == []
        warnings = _section(r.log, "RUN")
        assert len(warnings) == (1 if warns else 0)     # Two layers, still one warning
        if warns:
            assert "COARSE" in warnings[0]
            assert "shorter than the distance between points used together" in warnings[0]

    @pytest.mark.parametrize("options, nnear, warns", [
        ("", 3, True),
        ("", 2, False),
        ("MAX_PRIMARY_DIST 55", 3, False),
    ])
    def test_range_only_matters_for_points_used_together(
        self, run_t2p, minimal_dataset, options, nnear, warns
    ):
        """One cell centered on W1. W3 is 51 ft away, W2 is 100 ft away."""
        grd = ("NX 1\nNY 1\nNZ 2\nDX 10000.0\nDY 8000.0\n"
               "TOP constant 100.0\nBOT constant 80.0\nIBOUND constant 1\n")
        t2p = _t2p({"Coarse": "Lin 0.1 1.0 60 60 0.0"}, options=options).replace(" 8\n", f" {nnear}\n")
        r = run_t2p(t2p, extra_files=_files(minimal_dataset, grd))
        assert r.returncode == 0, r.combined
        assert len(_section(r.log, "RUN")) == (1 if warns else 0)

# ---------------------------------------------------------------------------
# 2. Cokriging
# ---------------------------------------------------------------------------

class TestCokriging:

    @pytest.mark.parametrize("cross", [
        f"Sph 0.0 0.5 {ISO}",
        f"Sph 0.1 1.0 {ISO}",                  # At the limit for both nugget and sill
        "Sph 0.0 0.5 1005 1005 0.0",           # Range within 1%
        "Sph 0.0 0.5 1000 1000 45.0",          # Azimuth has no effect with equal ranges
    ])
    def test_valid(self, run, cross):
        r = run(_cokriging(f"Sph 0.1 1.0 {ISO}", f"Sph 0.1 1.0 {ISO}", cross), ["Rho"])
        assert r.returncode == 0, r.combined
        assert _section(r.log, "INPUT") == []

    @pytest.mark.parametrize("cross, expected", [
        (f"Sph 0.0 1.2 {ISO}", ["is not valid: its sill (1.2)", "limit is 1."]),
        (f"Sph 0.2 0.5 {ISO}", ["is not valid: its nugget (0.2)", "limit is 0.1."]),
        (f"Exp 0.0 0.5 {ISO}", ["can't confirm this is valid", "Exp structure", "COARSE or RHO"]),
        ("Sph 0.0 0.5 2000 2000 0.0", ["can't confirm this is valid", "ranges 2000, 2000"]),
    ])
    def test_invalid_cross(self, run, cross, expected):
        r = run(_cokriging(f"Sph 0.1 1.0 {ISO}", f"Sph 0.1 1.0 {ISO}", cross), ["Rho"])
        warnings = _section(r.log, "INPUT")
        assert len(warnings) == 1, r.log
        assert warnings[0].startswith("Cross-variogram COARSE:RHO")
        for text in expected:
            assert text in warnings[0]

    def test_cross_nugget_without_direct_nugget(self, run):
        """Same setup as the SVSim example."""
        shape = "1.5E4 1.5E4 0.0"
        r = run(_cokriging(f"Sph 0.05 0.038 {shape}", f"Sph 0.00 0.075 {shape}",
                           f"Sph 0.026 0.02 {shape}"), ["Rho"])
        assert r.returncode == 0, r.combined
        warnings = _section(r.log, "INPUT")
        assert len(warnings) == 1
        assert "it has a nugget (0.026) but RHO has none" in warnings[0]

    @pytest.mark.parametrize("azimuth, warns", [(30.5, False), (210.0, False), (60.0, True)])
    def test_azimuth(self, run, azimuth, warns):
        direct = "Sph 0.0 1.0 500 1000 30.0"
        r = run(_cokriging(direct, direct, f"Sph 0.0 0.5 500 1000 {azimuth}"), ["Rho"])
        assert r.returncode == 0, r.combined
        assert len(_section(r.log, "INPUT")) == (1 if warns else 0)

    def test_structures_match_by_shape_not_number(self, run):
        short, long = "500 500 0.0", "2000 2000 0.0"
        r = run(_cokriging([f"Sph 0.0 0.5 {short}", f"Exp 0.0 0.5 {long}"],
                           [f"Exp 0.0 0.5 {long}", f"Sph 0.0 0.5 {short}"],
                           f"Exp 0.0 0.4 {long}"), ["Rho"], nstruct=2)
        assert r.returncode == 0, r.combined
        assert _section(r.log, "INPUT") == []

    def test_nested_sill_above_structure_limit(self, run):
        """Total sill is fine, one structure isn't. That is suspicious but not proof."""
        short, long = "500 500 0.0", "2000 2000 0.0"
        direct = [f"Sph 0.0 0.8 {short}", f"Exp 0.0 0.2 {long}"]
        r = run(_cokriging(direct, direct, f"Exp 0.0 0.4 {long}"), ["Rho"], nstruct=2)
        warnings = _section(r.log, "INPUT")
        assert len(warnings) == 1, r.log
        assert "can't confirm this is valid" in warnings[0]
        assert "above the safe limit of 0.2" in warnings[0]

    @pytest.mark.parametrize("rho_sal, warns", [(0.8, False), (0.5, True)])
    def test_three_variables(self, run, rho_sal, warns):
        """Every pair is valid in both cases, the full set only in the first."""
        direct = f"Sph 0.0 1.0 {ISO}"
        r = run({
            "Coarse": direct, "Rho": direct, "Sal": direct,
            "Coarse:Rho": f"Sph 0.0 0.9 {ISO}",
            "Coarse:Sal": f"Sph 0.0 0.9 {ISO}",
            "Rho:Sal": f"Sph 0.0 {rho_sal} {ISO}",
        }, ["Rho", "Sal"])
        warnings = _section(r.log, "INPUT")
        assert len(warnings) == (1 if warns else 0), r.log
        if warns:
            assert "COARSE, RHO, SAL are not valid together" in warnings[0]


class TestCokrigingMeans:
    """CK_MEAN_MODE NONE needs a secondary that is already an estimate of the primary."""

    # One standard deviation of Coarse is sqrt(0.02 + 0.07) = 0.3
    VARIOGRAMS = {
        "Coarse": f"Sph 0.02 0.07 {ISO}",
        "Rho": f"Sph 0.0 0.08 {ISO}",
        "Coarse:Rho": f"Sph 0.0 0.02 {ISO}",
    }

    def _warnings(self, run_t2p, dataset, grd, mode, shift):
        files = _files(dataset, grd, ("Rho",))
        lines = files["Rho.csv"].splitlines()
        column = lines[0].split(",").index("Rho")
        for i, line in enumerate(lines[1:], start=1):
            values = line.split(",")
            if len(values) > column and float(values[column]) > -999:
                values[column] = str(float(values[column]) + shift)
            lines[i] = ",".join(values)
        files["Rho.csv"] = "\n".join(lines) + "\n"
        result = run_t2p(_t2p(self.VARIOGRAMS, ("Rho",), options=f"CK_MEAN_MODE {mode}"),
                         extra_files=files)
        assert result.returncode == 0, result.combined
        return [line for line in result.log.splitlines() if "CK_MEAN_MODE NONE:" in line]

    @pytest.mark.parametrize("mode, shift, warns", [
        ("NONE", 0.0, False),
        ("NONE", 0.2, False),
        ("NONE", 1.0, True),
        ("LIBKRIGING", 1.0, False),
        ("GLOBAL", 1.0, False),
    ])
    def test_unequal_means(self, run_t2p, minimal_dataset, minimal_grd, mode, shift, warns):
        found = self._warnings(run_t2p, minimal_dataset, minimal_grd, mode, shift)
        assert len(found) == (1 if warns else 0), found

    @pytest.mark.parametrize("options, secondaries, warns", [
        ("SGSIM", ("Rho",), True),                          # LIBKRIGING is the default
        ("SGSIM\n  CK_MEAN_MODE GLOBAL", ("Rho",), False),
        ("SGSIM\n  CK_MEAN_MODE NONE", ("Rho",), False),
        ("SGSIM\n  INTERP_METHOD SK", ("Rho",), False),     # Simple cokriging uses known means
        ("SGSIM", (), False),
        ("", ("Rho",), False),
    ])
    def test_simulation_without_standardization(self, run, options, secondaries, warns):
        variograms = self.VARIOGRAMS if secondaries else {"Coarse": self.VARIOGRAMS["Coarse"]}
        result = run(variograms, secondaries, options=options)
        found = [line for line in _section(result.log, "INPUT") if "no standardization" in line]
        assert len(found) == (1 if warns else 0), result.log


class TestHSUVariograms:

    def _run(self, run_t2p, zonal):
        direct = f"Sph 0.0 1.0 {ISO}"
        variograms = {**_cokriging(direct, direct, f"Sph 0.0 0.5 {ISO}"), **zonal}
        return run_t2p(
            _t2p(variograms, ["Rho"], flow_extra="  HSU_FILE hsus.txt\n"),
            extra_files={**_files(HSU_DATASET, ZONED_GRD, ["Rho"]), "hsus.txt": HSUS},
        )

    def test_only_the_bad_hsu_is_reported(self, run_t2p):
        r = self._run(run_t2p, {"Coarse:Rho%Sand": f"Sph 0.0 1.5 {ISO}"})
        warnings = _section(r.log, "INPUT")
        assert len(warnings) == 1, r.log
        assert "COARSE:RHO (HSU SAND) is not valid" in warnings[0]

    def test_zonal_direct_is_checked_against_global_cross(self, run_t2p):
        r = self._run(run_t2p, {"Coarse%Clay": "Sph 0.0 1.0 3000 3000 0.0"})
        warnings = _section(r.log, "INPUT")
        assert len(warnings) == 1, r.log
        assert "(HSU CLAY): can't confirm this is valid" in warnings[0]
        assert "in COARSE." in warnings[0]


# ---------------------------------------------------------------------------
# 3. Where warnings are written
# ---------------------------------------------------------------------------

class TestWarningSections:

    def test_input_and_run_warnings_are_separate(self, run):
        r = run({"Coarse": [f"Hol 0.1 0.5 {ISO}", "Lin 0.0 0.5 60 60 0.0"]}, nstruct=2)
        assert r.returncode == 0, r.combined
        assert ["Hol" in w for w in _section(r.log, "INPUT")] == [True]
        assert ["Lin" in w for w in _section(r.log, "RUN")] == [True]
        assert r.log.index("INPUT WARNINGS") < r.log.index("RUN WARNINGS")

    def test_no_sections_without_warnings(self, run):
        r = run({"Coarse": f"Sph 0.1 1.0 {ISO}"})
        assert r.returncode == 0, r.combined
        assert "WARNINGS ---" not in r.log

    def test_warnings_are_written_when_input_fails(self, run_t2p, minimal_grd):
        """Dataset file is missing, so T2P stops before the normal input warnings."""
        r = run_t2p(_t2p({"Coarse": f"Hol 0.1 1.0 {ISO}"}), extra_files={"grid.grd": minimal_grd})
        assert r.returncode != 0
        assert len(_section(r.log, "INPUT")) == 1, r.log

    def test_run_warnings_are_written_when_the_run_fails(self, run_t2p, minimal_dataset, minimal_grd):
        """Hol stops libkriging in 3D, after the Lin range check has warned."""
        r = run_t2p(
            _t2p({"Coarse": ["Lin 0.1 0.5 60 60 60 0 0 0", "Hol 0.0 0.5 1000 1000 50 0 0 0"]},
                 dim=3, nstruct=2),
            extra_files=_files(minimal_dataset, minimal_grd),
        )
        assert r.returncode != 0
        assert ["Lin" in w for w in _section(r.log, "RUN")] == [True], r.log
