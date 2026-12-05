"""Tests for zsasa Python bindings."""

import warnings

import numpy as np
import pytest

from zsasa import (
    AtomClass,
    ClassificationResult,
    ClassifierType,
    SasaResult,
    calculate_sasa,
    calculate_sasa_batch,
    classify_atoms,
    get_atom_class,
    get_radius,
    get_version,
    guess_radius,
    guess_radius_from_atom_name,
)


class TestVersion:
    """Tests for version function."""

    def test_get_version(self):
        version = get_version()
        assert isinstance(version, str)
        assert len(version) > 0
        # Check version format (e.g., "0.0.5")
        parts = version.split(".")
        assert len(parts) >= 2


class TestSingleAtom:
    """Tests for single isolated atom."""

    def test_single_atom_sr(self):
        """Single atom should have full spherical surface area."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        result = calculate_sasa(coords, radii)

        assert isinstance(result, SasaResult)
        # Expected: 4π * (1.5 + 1.4)² ≈ 105.68 Å²
        expected = 4 * np.pi * (1.5 + 1.4) ** 2
        assert abs(result.total_area - expected) < 1.0
        assert len(result.atom_areas) == 1
        assert result.atom_areas[0] == pytest.approx(result.total_area)

    def test_single_atom_lr(self):
        """Single atom with Lee-Richards algorithm."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        result = calculate_sasa(coords, radii, algorithm="lr")

        expected = 4 * np.pi * (1.5 + 1.4) ** 2
        assert abs(result.total_area - expected) < 1.0


class TestTwoAtoms:
    """Tests for two atom systems."""

    def test_overlapping_atoms(self):
        """Two overlapping atoms should have less total area than two isolated."""
        coords = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
        radii = np.array([1.5, 1.5])

        result = calculate_sasa(coords, radii)

        # Total should be less than 2 * single atom area due to overlap
        single_area = 4 * np.pi * (1.5 + 1.4) ** 2
        assert result.total_area < 2 * single_area
        assert len(result.atom_areas) == 2

    def test_distant_atoms(self):
        """Two distant atoms should have nearly full spherical areas."""
        coords = np.array([[0.0, 0.0, 0.0], [100.0, 0.0, 0.0]])
        radii = np.array([1.5, 1.5])

        result = calculate_sasa(coords, radii)

        # Total should be approximately 2 * single atom area
        single_area = 4 * np.pi * (1.5 + 1.4) ** 2
        assert abs(result.total_area - 2 * single_area) < 1.0

    @pytest.mark.parametrize(
        ("far_atom", "radius"),
        [
            # 2^22 x 2^21 x 2^21 neighbor-grid cells: the count wrapped around (SIGSEGV)
            ([(2**22 - 2) * 4.0, (2**21 - 2) * 4.0, (2**21 - 2) * 4.0], 0.6),
            ([34359738352.0, 34359738352.0, 0.0], 2.6),
            # Hundreds of MB for two atoms
            ([2000.0, 2000.0, 2000.0], 1.7),
            ([9999.999, 9999.999, 9999.999], 1.7),
            ([1e30, -1e30, 1e30], 1.7),
            ([1e300, -1e300, 1e300], 1.7),
        ],
    )
    @pytest.mark.parametrize(
        "options",
        [
            {"algorithm": "sr"},
            {"algorithm": "lr"},
            {"algorithm": "sr", "use_bitmask": True},
        ],
    )
    @pytest.mark.parametrize("n_threads", [1, 4])
    def test_far_apart_atoms_are_isolated_spheres(self, far_atom, radius, options, n_threads):
        """Atoms far apart must not make the neighbor grid grow with the box (#428)."""
        coords = np.array([[0.0, 0.0, 0.0], far_atom])
        radii = np.array([radius, radius])

        result = calculate_sasa(coords, radii, n_threads=n_threads, **options)

        single_area = 4 * np.pi * (radius + 1.4) ** 2
        assert result.atom_areas == pytest.approx([single_area, single_area], rel=1e-12)
        assert result.total_area == pytest.approx(2 * single_area, rel=1e-12)

    @pytest.mark.parametrize("algorithm", ["sr", "lr"])
    def test_stray_atom_does_not_change_other_areas(self, algorithm):
        """A distant atom leaves the areas of a compact group unchanged (#428)."""
        rng = np.random.default_rng(428)
        coords = rng.uniform(0.0, 12.0, size=(60, 3))
        radii = rng.uniform(1.2, 2.0, size=60)
        stray_coords = np.vstack([coords, [[9999.999, 9999.999, 9999.999]]])
        stray_radii = np.append(radii, 1.7)

        compact = calculate_sasa(coords, radii, algorithm=algorithm, n_threads=1)
        stray = calculate_sasa(stray_coords, stray_radii, algorithm=algorithm, n_threads=1)

        np.testing.assert_array_equal(stray.atom_areas[:-1], compact.atom_areas)
        assert stray.atom_areas[-1] == pytest.approx(4 * np.pi * 3.1**2, rel=1e-12)

    def test_coordinate_range_beyond_float64(self):
        """A finite range whose width overflows float64 is an error, not a crash (#428)."""
        largest = np.finfo(np.float64).max
        coords = np.array([[-largest, 0.0, 0.0], [largest, 0.0, 0.0]])
        radii = np.array([1.7, 1.7])

        with pytest.raises(ValueError, match="Invalid input"):
            calculate_sasa(coords, radii, n_threads=1)


class TestParameters:
    """Tests for parameter variations."""

    def test_n_points_affect_result(self):
        """More test points should give more accurate results."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        result_low = calculate_sasa(coords, radii, n_points=20)
        result_high = calculate_sasa(coords, radii, n_points=500)

        expected = 4 * np.pi * (1.5 + 1.4) ** 2
        # Higher n_points should be closer to expected
        error_low = abs(result_low.total_area - expected)
        error_high = abs(result_high.total_area - expected)
        assert error_high < error_low or error_high < 0.1

    def test_probe_radius(self):
        """Larger probe radius should give larger area."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        result_small = calculate_sasa(coords, radii, probe_radius=1.0)
        result_large = calculate_sasa(coords, radii, probe_radius=2.0)

        assert result_large.total_area > result_small.total_area

    def test_threading(self):
        """Results should be consistent regardless of thread count."""
        coords = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
        radii = np.array([1.5, 1.5])

        result_1 = calculate_sasa(coords, radii, n_threads=1)
        result_auto = calculate_sasa(coords, radii, n_threads=0)

        assert result_1.total_area == pytest.approx(result_auto.total_area)


class TestAlgorithmComparison:
    """Tests comparing SR and LR algorithms."""

    def test_sr_lr_similar_results(self):
        """SR and LR should give similar results for same structure."""
        coords = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
        radii = np.array([1.5, 1.5])

        result_sr = calculate_sasa(coords, radii, algorithm="sr", n_points=100)
        result_lr = calculate_sasa(coords, radii, algorithm="lr", n_slices=20)

        # Results should be within 5%
        diff_percent = abs(result_sr.total_area - result_lr.total_area) / result_sr.total_area * 100
        assert diff_percent < 5.0


def _dense_blob() -> tuple[np.ndarray, np.ndarray]:
    """216 strongly overlapping atoms: `trig_testing.denseBlob` of src/lee_richards.zig.

    A jittered 6x6x6 grid with 1.3 A spacing, generated by the same linear
    congruential generator, so the totals pinned in the Zig tests apply here.
    """
    state = 431
    mask = (1 << 64) - 1

    def uniform() -> float:
        nonlocal state
        state = (state * 6364136223846793005 + 1442695040888963407) & mask
        return float(state >> 11) / 9007199254740992.0

    side, spacing, jitter = 6, 1.3, 0.25
    coords = np.empty((side**3, 3))
    radii = np.empty(side**3)
    for i in range(side**3):
        grid = (i % side, (i // side) % side, i // (side * side))
        for axis in range(3):
            coords[i, axis] = spacing * grid[axis] + jitter * (2.0 * uniform() - 1.0)
        radii[i] = 1.2 + 0.8 * uniform()
    return coords, radii


class TestLeeRichardsExactTrig:
    """The Python API computes Lee-Richards with exact arc angles (issue #430)."""

    # Totals of `zsasa calc --algorithm=lr --threads=1` on the blob. The fast
    # value is what zsasa 0.9.1 returned and what --lr-trig=fast still returns.
    EXACT_TOTAL = 775.7088891537429
    FAST_TOTAL = 776.668240633079

    def test_calculate_sasa_lr_is_exact(self):
        coords, radii = _dense_blob()
        for n_threads in (1, 4):
            result = calculate_sasa(coords, radii, algorithm="lr", n_threads=n_threads)
            assert result.atom_areas.sum() == pytest.approx(self.EXACT_TOTAL, abs=1e-9)
            assert result.total_area == pytest.approx(self.EXACT_TOTAL, abs=1e-9)
            assert abs(result.total_area - self.FAST_TOTAL) > 0.9

    @pytest.mark.parametrize("precision", ["f64", "f32"])
    def test_calculate_sasa_batch_lr_is_exact(self, precision):
        coords, radii = _dense_blob()
        frames = np.stack([coords, coords])
        result = calculate_sasa_batch(frames, radii, algorithm="lr", precision=precision)
        # The batch API takes and returns f32, so only f32 accuracy is left.
        for total in result.total_areas:
            assert total == pytest.approx(self.EXACT_TOTAL, abs=5e-3)
            assert abs(total - self.FAST_TOTAL) > 0.9


class TestInputValidation:
    """Tests for input validation."""

    def test_invalid_coords_shape(self):
        """Should raise error for wrong coordinate shape."""
        coords = np.array([0.0, 0.0, 0.0])  # 1D instead of 2D
        radii = np.array([1.5])

        with pytest.raises(ValueError, match="coords must be"):
            calculate_sasa(coords, radii)

    def test_mismatched_sizes(self):
        """Should raise error for mismatched array sizes."""
        coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
        radii = np.array([1.5])  # Only 1 radius for 2 atoms

        with pytest.raises(ValueError, match="radii must be"):
            calculate_sasa(coords, radii)

    def test_invalid_algorithm(self):
        """Should raise error for unknown algorithm."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        with pytest.raises(ValueError, match="Unknown algorithm"):
            calculate_sasa(coords, radii, algorithm="invalid")

    def test_empty_input(self):
        """Should raise error for empty arrays."""
        coords = np.array([]).reshape(0, 3)
        radii = np.array([])

        with pytest.raises((ValueError, RuntimeError)):
            calculate_sasa(coords, radii)

    def test_negative_n_points(self):
        """Should raise error for negative n_points."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        with pytest.raises(ValueError, match="n_points must be positive"):
            calculate_sasa(coords, radii, n_points=-1)

    def test_zero_n_slices(self):
        """Should raise error for zero n_slices."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        with pytest.raises(ValueError, match="n_slices must be positive"):
            calculate_sasa(coords, radii, algorithm="lr", n_slices=0)

    def test_negative_probe_radius(self):
        """Should raise error for negative probe_radius."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        with pytest.raises(ValueError, match="probe_radius must be positive"):
            calculate_sasa(coords, radii, probe_radius=-1.0)

    def test_negative_radii(self):
        """Should raise error for negative radii."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([-1.5])

        with pytest.raises(ValueError, match="non-negative"):
            calculate_sasa(coords, radii)

    @pytest.mark.parametrize(
        ("coords", "radii", "kwargs", "match"),
        [
            (
                np.array([[np.nan, 0.0, 0.0]]),
                np.array([1.5]),
                {},
                "coords.*finite",
            ),
            (
                np.array([[0.0, 0.0, 0.0]]),
                np.array([np.inf]),
                {},
                "radii.*finite",
            ),
            (
                np.array([[0.0, 0.0, 0.0]]),
                np.array([1.5]),
                {"probe_radius": np.inf},
                "probe_radius.*finite",
            ),
            (
                np.array([[0.0, 0.0, 0.0]]),
                np.array([1.5]),
                {"n_points": 2**32},
                "n_points.*1.*4294967295",
            ),
            (
                np.array([[0.0, 0.0, 0.0]]),
                np.array([1.5]),
                {"n_slices": 2**32},
                "n_slices.*1.*4294967295",
            ),
            (
                np.array([[0.0, 0.0, 0.0]]),
                np.array([1.5]),
                {"n_threads": 2**64},
                "n_threads.*size_t",
            ),
        ],
    )
    def test_invalid_values_rejected_before_loading_library(
        self,
        monkeypatch: pytest.MonkeyPatch,
        coords: np.ndarray,
        radii: np.ndarray,
        kwargs: dict[str, object],
        match: str,
    ) -> None:
        """Invalid numeric inputs should fail before any CFFI library lookup/call."""

        def fail_get_lib() -> None:
            pytest.fail("_get_lib should not be called for invalid input")

        monkeypatch.setattr("zsasa.sasa._get_lib", fail_get_lib)

        with pytest.raises(ValueError, match=match):
            calculate_sasa(coords, radii, **kwargs)


# =============================================================================
# Classifier Tests
# =============================================================================


class TestClassifierTypes:
    """Tests for ClassifierType enum."""

    def test_classifier_type_values(self):
        """Classifier types should have correct integer values."""
        assert ClassifierType.NACCESS == 0
        assert ClassifierType.PROTOR == 1
        assert ClassifierType.OONS == 2
        assert ClassifierType.CCD == 3

    def test_classifier_type_is_int(self):
        """Classifier types should be usable as integers."""
        assert isinstance(ClassifierType.NACCESS, int)


class TestAtomClass:
    """Tests for AtomClass enum."""

    def test_atom_class_values(self):
        """Atom classes should have correct integer values."""
        assert AtomClass.POLAR == 0
        assert AtomClass.APOLAR == 1
        assert AtomClass.UNKNOWN == 2

    def test_atom_class_is_int(self):
        """Atom classes should be usable as integers."""
        assert isinstance(AtomClass.POLAR, int)


class TestGetRadius:
    """Tests for get_radius function."""

    def test_get_radius_ccd_default(self):
        """Default CCD classifier should return correct radii."""
        assert get_radius("ALA", "CA") == pytest.approx(1.88, abs=0.01)
        assert get_radius("ALA", "O") == pytest.approx(1.42, abs=0.01)
        assert get_radius("ALA", "N") == pytest.approx(1.64, abs=0.01)
        assert get_radius("ALA", "CB") == pytest.approx(1.88, abs=0.01)

    def test_get_radius_naccess(self):
        """NACCESS classifier should return correct radii."""
        assert get_radius("ALA", "CA", ClassifierType.NACCESS) == pytest.approx(1.87, abs=0.01)
        assert get_radius("ALA", "O", ClassifierType.NACCESS) == pytest.approx(1.40, abs=0.01)
        assert get_radius("ALA", "N", ClassifierType.NACCESS) == pytest.approx(1.65, abs=0.01)
        assert get_radius("ALA", "CB", ClassifierType.NACCESS) == pytest.approx(1.87, abs=0.01)

    def test_get_radius_protor(self):
        """ProtoR classifier should return valid radii."""
        radius = get_radius("ALA", "CA", ClassifierType.PROTOR)
        assert radius is not None
        assert 1.0 < radius < 3.0

    def test_get_radius_oons(self):
        """OONS classifier should return valid radii."""
        radius = get_radius("ALA", "CA", ClassifierType.OONS)
        assert radius is not None
        assert 1.0 < radius < 3.0

    def test_get_radius_unknown_atom(self):
        """Unknown atom should return None."""
        assert get_radius("ALA", "XX") is None
        assert get_radius("XXX", "YY") is None

    def test_get_radius_naccess_fallback(self):
        """NACCESS should fall back to ANY residue for common atoms."""
        # Backbone atoms should work for any residue with NACCESS
        assert get_radius("UNK", "CA", ClassifierType.NACCESS) == pytest.approx(1.87, abs=0.01)
        assert get_radius("UNK", "O", ClassifierType.NACCESS) == pytest.approx(1.40, abs=0.01)

    def test_get_radius_ccd_unknown_residue(self):
        """CCD classifier returns None for unknown residues (no ANY fallback)."""
        assert get_radius("UNK", "CA") is None
        assert get_radius("UNK", "O") is None

    @pytest.mark.parametrize("classifier", [ClassifierType.NACCESS, ClassifierType.OONS])
    @pytest.mark.parametrize(
        ("residue", "atom", "expected"),
        [
            # Hydrogen, not mercury
            ("ALA", "H", 1.10),
            ("SER", "HG", 1.10),
            ("PRO", "HG2", 1.10),
            ("ILE", "HG12", 1.10),
            ("VAL", "HG21", 1.10),
            # Nitrogen, not sodium
            ("HEM", "NA", 1.55),
            # Phosphorus, not lead
            ("ATP", "PB", 1.80),
            # Carbon, not cadmium
            ("PCA", "CD", 1.70),
            ("LIG", "CD1", 1.70),
            ("LIG", "CD2", 1.70),
        ],
    )
    def test_get_radius_unlisted_atom_is_not_a_metal(self, classifier, residue, atom, expected):
        """Atom names starting with a metal symbol are ordinary atoms of their residue."""
        assert get_radius(residue, atom, classifier) == pytest.approx(expected, abs=1e-9)

    @pytest.mark.parametrize("classifier", [ClassifierType.NACCESS, ClassifierType.OONS])
    @pytest.mark.parametrize(
        ("residue", "atom", "expected"),
        [
            ("ZN", "ZN", 1.39),
            ("NA", "NA", 2.27),
            ("HG", "HG", 1.55),
            ("CD", "CD", 1.58),
            ("PB", "PB", 2.02),
            ("Na+", "Na+", 2.27),
            ("Cl-", "Cl-", 1.75),
            ("HEM", "FE", 1.26),
        ],
    )
    def test_get_radius_ion(self, classifier, residue, atom, expected):
        """An ion is a residue named after its atom; FE is never an organic atom name."""
        assert get_radius(residue, atom, classifier) == pytest.approx(expected, abs=1e-9)

    def test_get_radius_table_entries_unchanged(self):
        """Residues that list CD, CD1 or HG-like names keep their table radii."""
        assert get_radius("ARG", "CD", ClassifierType.NACCESS) == pytest.approx(1.87, abs=1e-9)
        assert get_radius("PHE", "CD1", ClassifierType.NACCESS) == pytest.approx(1.76, abs=1e-9)
        assert get_radius("ARG", "CD", ClassifierType.OONS) == pytest.approx(2.00, abs=1e-9)
        assert get_radius("PHE", "CD1", ClassifierType.OONS) == pytest.approx(1.75, abs=1e-9)


class TestGetAtomClass:
    """Tests for get_atom_class function."""

    def test_carbon_atoms_apolar(self):
        """Carbon atoms should be classified as apolar."""
        assert get_atom_class("ALA", "CA") == AtomClass.APOLAR
        assert get_atom_class("ALA", "CB") == AtomClass.APOLAR
        assert get_atom_class("ALA", "C") == AtomClass.APOLAR

    def test_nitrogen_oxygen_polar(self):
        """Nitrogen and oxygen should be classified as polar."""
        assert get_atom_class("ALA", "N") == AtomClass.POLAR
        assert get_atom_class("ALA", "O") == AtomClass.POLAR

    def test_unknown_atom_class(self):
        """Unknown atom should return UNKNOWN class."""
        assert get_atom_class("ALA", "XX") == AtomClass.UNKNOWN

    def test_different_classifiers(self):
        """Different classifiers should give consistent polarity."""
        for classifier in [
            ClassifierType.NACCESS,
            ClassifierType.PROTOR,
            ClassifierType.OONS,
            ClassifierType.CCD,
        ]:
            assert get_atom_class("ALA", "CA", classifier) == AtomClass.APOLAR
            assert get_atom_class("ALA", "O", classifier) == AtomClass.POLAR


class TestGuessRadius:
    """Tests for guess_radius function."""

    def test_common_elements(self):
        """Common biological elements should return correct radii."""
        assert guess_radius("C") == pytest.approx(1.70, abs=0.01)
        assert guess_radius("N") == pytest.approx(1.55, abs=0.01)
        assert guess_radius("O") == pytest.approx(1.52, abs=0.01)
        assert guess_radius("S") == pytest.approx(1.80, abs=0.01)
        assert guess_radius("H") == pytest.approx(1.10, abs=0.01)

    def test_metals(self):
        """Metal elements should return correct radii."""
        assert guess_radius("FE") == pytest.approx(1.26, abs=0.01)
        assert guess_radius("ZN") == pytest.approx(1.39, abs=0.01)
        assert guess_radius("CA") == pytest.approx(2.31, abs=0.01)
        assert guess_radius("MG") == pytest.approx(1.73, abs=0.01)

    def test_case_insensitive(self):
        """Element lookup should be case-insensitive."""
        assert guess_radius("c") == guess_radius("C")
        assert guess_radius("fe") == guess_radius("FE")
        assert guess_radius("Fe") == guess_radius("FE")

    def test_element_outside_classifier_table(self):
        """Elements outside the classifier table use the parsers' radii."""
        assert guess_radius("B") == pytest.approx(1.92)
        assert guess_radius("Si") == pytest.approx(2.10)
        assert guess_radius("Pt") == pytest.approx(1.75)

    def test_unknown_element(self):
        """Unknown element should return None."""
        assert guess_radius("XX") is None
        assert guess_radius("") is None


class TestGuessRadiusFromAtomName:
    """Tests for guess_radius_from_atom_name function."""

    def test_standard_pdb_atoms(self):
        """Standard PDB atom names should be parsed correctly."""
        # Leading space = single-char element
        assert guess_radius_from_atom_name(" CA ") == pytest.approx(1.70, abs=0.01)  # Carbon
        assert guess_radius_from_atom_name(" N  ") == pytest.approx(1.55, abs=0.01)
        assert guess_radius_from_atom_name(" O  ") == pytest.approx(1.52, abs=0.01)

    def test_metal_atoms(self):
        """Metal atom names without leading space should be 2-char elements."""
        assert guess_radius_from_atom_name("FE  ") == pytest.approx(1.26, abs=0.01)
        assert guess_radius_from_atom_name("ZN  ") == pytest.approx(1.39, abs=0.01)
        assert guess_radius_from_atom_name("CA  ") == pytest.approx(2.31, abs=0.01)  # Calcium

    def test_ca_disambiguation(self):
        """CA with leading space is Carbon, without is Calcium."""
        ca_carbon = guess_radius_from_atom_name(" CA ")  # Carbon alpha
        ca_calcium = guess_radius_from_atom_name("CA  ")  # Calcium ion
        assert ca_carbon == pytest.approx(1.70, abs=0.01)
        assert ca_calcium == pytest.approx(2.31, abs=0.01)
        assert ca_carbon != ca_calcium


class TestClassifyAtoms:
    """Tests for classify_atoms batch function."""

    def test_basic_classification(self):
        """Basic batch classification should work with default CCD classifier."""
        result = classify_atoms(["ALA", "ALA", "GLY"], ["CA", "O", "N"])

        assert isinstance(result, ClassificationResult)
        assert len(result.radii) == 3
        assert len(result.classes) == 3

        assert result.radii[0] == pytest.approx(1.88, abs=0.01)
        assert result.radii[1] == pytest.approx(1.42, abs=0.01)
        assert result.radii[2] == pytest.approx(1.64, abs=0.01)

        assert result.classes[0] == AtomClass.APOLAR
        assert result.classes[1] == AtomClass.POLAR
        assert result.classes[2] == AtomClass.POLAR

    def test_empty_input(self):
        """Empty input should return empty result."""
        result = classify_atoms([], [])
        assert len(result.radii) == 0
        assert len(result.classes) == 0

    def test_mismatched_lengths(self):
        """Mismatched lengths should raise ValueError."""
        with pytest.raises(ValueError, match="same length"):
            classify_atoms(["ALA"], ["CA", "O"])

    def test_unknown_atoms_nan(self):
        """Unknown atoms should have NaN radii."""
        result = classify_atoms(["ALA", "XXX"], ["CA", "YY"])

        assert result.radii[0] == pytest.approx(1.87, abs=0.01)
        assert np.isnan(result.radii[1])
        assert result.classes[1] == AtomClass.UNKNOWN

    @pytest.mark.parametrize("classifier", [ClassifierType.NACCESS, ClassifierType.OONS])
    def test_unlisted_atoms_are_guessed_from_residue_and_atom_name(self, classifier):
        """NACCESS/OONS guess hydrogens and ligand atoms without reading them as metals."""
        result = classify_atoms(
            ["SER", "VAL", "HEM", "ATP", "PCA", "ZN", "NA"],
            ["HG", "HG21", "NA", "PB", "CD", "ZN", "NA"],
            classifier,
        )

        np.testing.assert_allclose(result.radii, [1.10, 1.10, 1.55, 1.80, 1.70, 1.39, 2.27])
        assert all(c == AtomClass.UNKNOWN for c in result.classes)

    def test_without_classes(self):
        """Should work without computing classes."""
        result = classify_atoms(["ALA", "ALA"], ["CA", "O"], include_classes=False)

        assert result.radii[0] == pytest.approx(1.88, abs=0.01)
        assert result.radii[1] == pytest.approx(1.42, abs=0.01)
        # Classes should all be UNKNOWN when not computed
        assert all(c == AtomClass.UNKNOWN for c in result.classes)

    def test_different_classifiers(self):
        """Different classifiers should give different radii."""
        result_naccess = classify_atoms(["ALA"], ["CA"], ClassifierType.NACCESS)
        result_protor = classify_atoms(["ALA"], ["CA"], ClassifierType.PROTOR)
        result_oons = classify_atoms(["ALA"], ["CA"], ClassifierType.OONS)
        result_ccd = classify_atoms(["ALA"], ["CA"], ClassifierType.CCD)

        # All should return valid radii
        assert not np.isnan(result_naccess.radii[0])
        assert not np.isnan(result_protor.radii[0])
        assert not np.isnan(result_oons.radii[0])
        assert not np.isnan(result_ccd.radii[0])

    def test_documented_example_radii(self):
        """The radii shown in the docstrings and website docs for the default classifier."""
        atoms = (["ALA", "ALA", "GLY"], ["CA", "O", "N"])

        assert classify_atoms(*atoms).radii.tolist() == [1.88, 1.42, 1.64]
        assert classify_atoms(*atoms, ClassifierType.CCD).radii.tolist() == [1.88, 1.42, 1.64]
        assert classify_atoms(*atoms, ClassifierType.NACCESS).radii.tolist() == [1.87, 1.4, 1.65]
        assert get_radius("ALA", "CA") == 1.88
        assert get_radius("ALA", "CA", ClassifierType.NACCESS) == 1.87

    def test_ccd_is_the_static_protor_table(self):
        """CCD here does no bond-topology analysis: it equals PROTOR and unknown atoms are NaN.

        The C classify API cannot load chemical component definitions; only the CLI
        and process_directory analyze unknown components.
        """
        residues = ["ALA", "SER", "HEM", "HEM", "XYZ"]
        atoms = ["CB", "OG", "FE", "CHA", "C1"]

        ccd = classify_atoms(residues, atoms, ClassifierType.CCD)
        protor = classify_atoms(residues, atoms, ClassifierType.PROTOR)

        np.testing.assert_array_equal(ccd.radii, protor.radii)
        np.testing.assert_array_equal(ccd.classes, protor.classes)
        assert np.isfinite(ccd.radii[:2]).all()
        assert np.isnan(ccd.radii[2:]).all()
        assert all(c == AtomClass.UNKNOWN for c in ccd.classes[2:])
        assert get_radius("HEM", "FE", ClassifierType.CCD) is None

    def test_classification_result_repr(self):
        """ClassificationResult should have a clean repr."""
        result = classify_atoms(["ALA", "ALA", "GLY"], ["CA", "O", "N"])
        repr_str = repr(result)
        assert "n_atoms=3" in repr_str


# =============================================================================
# RSA Tests
# =============================================================================


class TestGetMaxSasa:
    """Tests for get_max_sasa function."""

    def test_standard_amino_acids(self):
        """Should return correct values for standard amino acids."""
        from zsasa import MAX_SASA, get_max_sasa

        assert get_max_sasa("ALA") == pytest.approx(129.0, abs=0.01)
        assert get_max_sasa("GLY") == pytest.approx(104.0, abs=0.01)
        assert get_max_sasa("TRP") == pytest.approx(285.0, abs=0.01)
        assert get_max_sasa("ARG") == pytest.approx(274.0, abs=0.01)

        # Check consistency with MAX_SASA dict
        for residue, expected in MAX_SASA.items():
            assert get_max_sasa(residue) == pytest.approx(expected, abs=0.01)

    def test_unknown_residue(self):
        """Unknown residue should return None."""
        from zsasa import get_max_sasa

        assert get_max_sasa("XXX") is None
        assert get_max_sasa("HOH") is None
        assert get_max_sasa("") is None


class TestCalculateRsa:
    """Tests for calculate_rsa function."""

    def test_basic_rsa(self):
        """Should calculate RSA correctly."""
        from zsasa import calculate_rsa

        # ALA: RSA = 64.5 / 129.0 = 0.5
        assert calculate_rsa(64.5, "ALA") == pytest.approx(0.5, abs=0.001)

        # GLY: RSA = 52.0 / 104.0 = 0.5
        assert calculate_rsa(52.0, "GLY") == pytest.approx(0.5, abs=0.001)

        # TRP: RSA = 142.5 / 285.0 = 0.5
        assert calculate_rsa(142.5, "TRP") == pytest.approx(0.5, abs=0.001)

    def test_rsa_greater_than_one(self):
        """RSA > 1.0 is possible for exposed terminal residues."""
        from zsasa import calculate_rsa

        rsa = calculate_rsa(150.0, "GLY")  # 150 / 104 ≈ 1.44
        assert rsa is not None
        assert rsa > 1.0
        assert rsa == pytest.approx(150.0 / 104.0, abs=0.001)

    def test_rsa_zero(self):
        """Zero SASA should give zero RSA."""
        from zsasa import calculate_rsa

        assert calculate_rsa(0.0, "ALA") == pytest.approx(0.0, abs=0.001)

    def test_unknown_residue(self):
        """Unknown residue should return None."""
        from zsasa import calculate_rsa

        assert calculate_rsa(100.0, "XXX") is None
        assert calculate_rsa(100.0, "HOH") is None


class TestCalculateRsaBatch:
    """Tests for calculate_rsa_batch function."""

    def test_basic_batch(self):
        """Should calculate RSA for multiple residues."""
        from zsasa import calculate_rsa_batch

        sasas = np.array([64.5, 52.0, 142.5])
        residues = ["ALA", "GLY", "TRP"]
        rsa = calculate_rsa_batch(sasas, residues)

        assert len(rsa) == 3
        assert rsa[0] == pytest.approx(0.5, abs=0.001)  # ALA: 64.5/129
        assert rsa[1] == pytest.approx(0.5, abs=0.001)  # GLY: 52/104
        assert rsa[2] == pytest.approx(0.5, abs=0.001)  # TRP: 142.5/285

    def test_batch_with_unknown(self):
        """Unknown residues should have NaN RSA."""
        from zsasa import calculate_rsa_batch

        sasas = np.array([64.5, 100.0, 52.0])
        residues = ["ALA", "HOH", "GLY"]
        rsa = calculate_rsa_batch(sasas, residues)

        assert rsa[0] == pytest.approx(0.5, abs=0.001)  # ALA
        assert np.isnan(rsa[1])  # HOH - unknown
        assert rsa[2] == pytest.approx(0.5, abs=0.001)  # GLY

    def test_batch_empty(self):
        """Empty input should return empty array."""
        from zsasa import calculate_rsa_batch

        rsa = calculate_rsa_batch(np.array([]), [])
        assert len(rsa) == 0

    def test_batch_from_list(self):
        """Should accept list as input."""
        from zsasa import calculate_rsa_batch

        sasas = [64.5, 52.0]
        residues = ["ALA", "GLY"]
        rsa = calculate_rsa_batch(sasas, residues)

        assert len(rsa) == 2
        assert rsa[0] == pytest.approx(0.5, abs=0.001)

    def test_batch_mismatched_lengths(self):
        """Mismatched lengths should raise ValueError."""
        from zsasa import calculate_rsa_batch

        with pytest.raises(ValueError, match="same length"):
            calculate_rsa_batch(np.array([64.5]), ["ALA", "GLY"])


class TestBitmask:
    """Tests for bitmask LUT optimization."""

    def test_bitmask_basic(self):
        """Bitmask result should be close to standard SR for same n_points."""
        coords = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
        radii = np.array([1.5, 1.5])

        standard = calculate_sasa(coords, radii, n_points=128)
        bitmask = calculate_sasa(coords, radii, n_points=128, use_bitmask=True)

        # Total area should match closely
        assert bitmask.total_area == pytest.approx(standard.total_area, rel=0.02)
        # Per-atom areas may differ slightly due to different point distribution
        np.testing.assert_allclose(bitmask.atom_areas, standard.atom_areas, rtol=0.02)

    def test_bitmask_single_atom(self):
        """Bitmask should work for a single atom."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        result = calculate_sasa(coords, radii, n_points=128, use_bitmask=True)

        expected = 4 * np.pi * (1.5 + 1.4) ** 2
        assert abs(result.total_area - expected) < 2.0

    def test_bitmask_correction_increases_partial_overlap(self):
        """Correction should increase partially occluded bitmask SASA."""
        coords = np.array([[0.0, 0.0, 0.0], [2.5, 0.0, 0.0]])
        radii = np.array([1.5, 1.5])

        raw = calculate_sasa(coords, radii, n_points=128, use_bitmask=True)
        corrected = calculate_sasa(
            coords,
            radii,
            n_points=128,
            use_bitmask=True,
            bitmask_correction=True,
            bitmask_correction_coeff=0.2,
        )

        assert corrected.total_area > raw.total_area

    def test_bitmask_correction_requires_bitmask(self):
        """Correction without bitmask mode should raise ValueError."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        with pytest.raises(ValueError, match="bitmask_correction=True requires use_bitmask=True"):
            calculate_sasa(coords, radii, bitmask_correction=True)

    def test_bitmask_all_supported_n_points(self):
        """Bitmask should work for all supported n_points values."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        for n_points in (64, 100, 128, 200, 256, 512):
            result = calculate_sasa(coords, radii, n_points=n_points, use_bitmask=True)
            assert result.total_area > 0

    def test_bitmask_invalid_algorithm(self):
        """use_bitmask=True with algorithm='lr' should raise ValueError."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        with pytest.raises(ValueError, match="only supports algorithm='sr'"):
            calculate_sasa(coords, radii, algorithm="lr", use_bitmask=True)

    def test_bitmask_unsupported_n_points_warns_and_falls_back(self):
        """use_bitmask=True with unsupported n_points warns and falls back."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            result = calculate_sasa(coords, radii, n_points=2000, use_bitmask=True)
            assert len(w) == 1
            assert "Falling back" in str(w[0].message)
        assert result.total_area > 0

    def test_bitmask_correction_unsupported_n_points_raises(self):
        """Correction should not silently fall back when bitmask n_points is unsupported."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        with pytest.raises(ValueError, match="bitmask_correction=True requires n_points"):
            calculate_sasa(coords, radii, n_points=2000, use_bitmask=True, bitmask_correction=True)

    def test_bitmask_default_n_points_works(self):
        """use_bitmask=True with default n_points (100) should work."""
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        result = calculate_sasa(coords, radii, use_bitmask=True)
        assert result.total_area > 0

    def test_bitmask_batch(self):
        """Bitmask batch mode should produce correct results."""
        from zsasa import calculate_sasa_batch

        n_frames = 3
        coords = np.array(
            [
                [[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]],
                [[0.0, 0.0, 0.0], [3.5, 0.0, 0.0]],
                [[0.0, 0.0, 0.0], [4.0, 0.0, 0.0]],
            ],
            dtype=np.float32,
        )
        radii = np.array([1.5, 1.5], dtype=np.float32)

        standard = calculate_sasa_batch(coords, radii, n_points=128)
        bitmask = calculate_sasa_batch(coords, radii, n_points=128, use_bitmask=True)

        assert bitmask.atom_areas.shape == (n_frames, 2)
        np.testing.assert_allclose(bitmask.atom_areas, standard.atom_areas, rtol=0.02)

    def test_bitmask_batch_correction_increases_partial_overlap(self):
        """Batch correction should increase partially occluded bitmask SASA."""
        from zsasa import calculate_sasa_batch

        coords = np.array(
            [[[0.0, 0.0, 0.0], [2.5, 0.0, 0.0]]],
            dtype=np.float32,
        )
        radii = np.array([1.5, 1.5], dtype=np.float32)

        raw = calculate_sasa_batch(coords, radii, n_points=128, use_bitmask=True)
        corrected = calculate_sasa_batch(
            coords,
            radii,
            n_points=128,
            use_bitmask=True,
            bitmask_correction=True,
            bitmask_correction_coeff=0.2,
        )

        assert corrected.total_areas[0] > raw.total_areas[0]

    def test_bitmask_batch_invalid_algorithm(self):
        """Batch bitmask with algorithm='lr' should raise ValueError."""
        from zsasa import calculate_sasa_batch

        coords = np.array([[[0.0, 0.0, 0.0]]], dtype=np.float32)
        radii = np.array([1.5], dtype=np.float32)

        with pytest.raises(ValueError, match="only supports algorithm='sr'"):
            calculate_sasa_batch(coords, radii, algorithm="lr", use_bitmask=True)

    def test_bitmask_batch_unsupported_n_points_warns_and_falls_back(self):
        """Batch bitmask with unsupported n_points warns and falls back."""
        from zsasa import calculate_sasa_batch

        coords = np.array([[[0.0, 0.0, 0.0]]], dtype=np.float32)
        radii = np.array([1.5], dtype=np.float32)

        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            result = calculate_sasa_batch(coords, radii, n_points=2000, use_bitmask=True)
            assert len(w) == 1
            assert "Falling back" in str(w[0].message)
        assert result.atom_areas.sum() > 0

    def test_bitmask_batch_correction_unsupported_n_points_raises(self):
        """Batch correction should not silently fall back when bitmask n_points is unsupported."""
        from zsasa import calculate_sasa_batch

        coords = np.array([[[0.0, 0.0, 0.0]]], dtype=np.float32)
        radii = np.array([1.5], dtype=np.float32)

        with pytest.raises(ValueError, match="bitmask_correction=True requires n_points"):
            calculate_sasa_batch(
                coords,
                radii,
                n_points=2000,
                use_bitmask=True,
                bitmask_correction=True,
            )

    def test_bitmask_batch_f32_precision(self):
        """Bitmask batch with f32 precision should work."""
        from zsasa import calculate_sasa_batch

        coords = np.array(
            [[[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]]],
            dtype=np.float32,
        )
        radii = np.array([1.5, 1.5], dtype=np.float32)

        result = calculate_sasa_batch(
            coords, radii, n_points=128, use_bitmask=True, precision="f32"
        )
        assert result.atom_areas.shape == (1, 2)
        assert result.atom_areas.sum() > 0


def _overlapping_cloud(n_atoms: int = 400, seed: int = 5) -> tuple[np.ndarray, np.ndarray]:
    """Atoms packed densely enough that most of them are partly buried."""
    rng = np.random.default_rng(seed)
    coords = (rng.random((n_atoms, 3)) * 22.0).astype(np.float32)
    radii = (1.2 + rng.random(n_atoms) * 0.8).astype(np.float32)
    return coords, radii


class TestBitmaskMode:
    """bitmask="table" | "filter", and use_bitmask=True as the older spelling of "table"."""

    @pytest.mark.parametrize("n_points", [1, 100, 128, 1024])
    @pytest.mark.parametrize("n_threads", [1, 4])
    def test_filter_gives_the_areas_of_plain_sr(self, n_points, n_threads):
        coords, radii = _overlapping_cloud()
        coords = coords.astype(np.float64)
        radii = radii.astype(np.float64)

        plain = calculate_sasa(coords, radii, n_points=n_points, n_threads=n_threads)
        filtered = calculate_sasa(
            coords, radii, n_points=n_points, n_threads=n_threads, bitmask="filter"
        )

        np.testing.assert_array_equal(filtered.atom_areas, plain.atom_areas)
        assert filtered.total_area == pytest.approx(plain.total_area, rel=1e-12)

    def test_table_is_use_bitmask_and_is_not_plain_sr(self):
        coords, radii = _overlapping_cloud()
        coords = coords.astype(np.float64)
        radii = radii.astype(np.float64)

        plain = calculate_sasa(coords, radii, n_points=128)
        table = calculate_sasa(coords, radii, n_points=128, bitmask="table")
        older = calculate_sasa(coords, radii, n_points=128, use_bitmask=True)
        both = calculate_sasa(coords, radii, n_points=128, use_bitmask=True, bitmask="table")

        np.testing.assert_array_equal(table.atom_areas, older.atom_areas)
        np.testing.assert_array_equal(table.atom_areas, both.atom_areas)
        # Otherwise the filter test above would compare the table mode with itself
        assert not np.array_equal(table.atom_areas, plain.atom_areas)

    @pytest.mark.parametrize("precision", ["f64", "f32"])
    @pytest.mark.parametrize("n_threads", [1, 3])
    def test_batch_filter_gives_the_areas_of_plain_sr(self, precision, n_threads):
        frames = [_overlapping_cloud(seed=seed)[0] for seed in (20, 21, 22)]
        coords = np.stack(frames, axis=0)
        radii = _overlapping_cloud(seed=20)[1]

        plain = calculate_sasa_batch(
            coords, radii, n_points=128, n_threads=n_threads, precision=precision
        )
        filtered = calculate_sasa_batch(
            coords,
            radii,
            n_points=128,
            n_threads=n_threads,
            precision=precision,
            bitmask="filter",
        )
        table = calculate_sasa_batch(
            coords, radii, n_points=128, n_threads=n_threads, precision=precision, bitmask="table"
        )
        older = calculate_sasa_batch(
            coords, radii, n_points=128, n_threads=n_threads, precision=precision, use_bitmask=True
        )

        np.testing.assert_array_equal(filtered.atom_areas, plain.atom_areas)
        np.testing.assert_array_equal(table.atom_areas, older.atom_areas)
        assert not np.array_equal(table.atom_areas, plain.atom_areas)

    def test_unknown_mode(self):
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        for value in ("exact", "Table", "", True):
            with pytest.raises(ValueError, match="bitmask must be 'table', 'filter' or None"):
                calculate_sasa(coords, radii, bitmask=value)
            with pytest.raises(ValueError, match="bitmask must be 'table', 'filter' or None"):
                calculate_sasa_batch(coords[np.newaxis], radii, bitmask=value)

    def test_use_bitmask_does_not_go_with_filter(self):
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        with pytest.raises(ValueError, match="cannot be combined with bitmask='filter'"):
            calculate_sasa(coords, radii, use_bitmask=True, bitmask="filter")
        with pytest.raises(ValueError, match="cannot be combined with bitmask='filter'"):
            calculate_sasa_batch(coords[np.newaxis], radii, use_bitmask=True, bitmask="filter")

    def test_correction_needs_the_table_mode(self):
        coords = np.array([[0.0, 0.0, 0.0], [2.5, 0.0, 0.0]])
        radii = np.array([1.5, 1.5])

        with pytest.raises(ValueError, match="bitmask_correction=True requires"):
            calculate_sasa(coords, radii, bitmask="filter", bitmask_correction=True)
        with pytest.raises(ValueError, match="bitmask_correction=True requires"):
            calculate_sasa_batch(
                coords[np.newaxis], radii, bitmask="filter", bitmask_correction=True
            )

        raw = calculate_sasa(coords, radii, n_points=128, bitmask="table")
        corrected = calculate_sasa(
            coords,
            radii,
            n_points=128,
            bitmask="table",
            bitmask_correction=True,
            bitmask_correction_coeff=0.2,
        )
        assert corrected.total_area > raw.total_area

    def test_filter_is_for_sr(self):
        coords = np.array([[0.0, 0.0, 0.0]])
        radii = np.array([1.5])

        with pytest.raises(ValueError, match="bitmask='filter' only supports algorithm='sr'"):
            calculate_sasa(coords, radii, algorithm="lr", bitmask="filter")
        with pytest.raises(ValueError, match="bitmask='filter' only supports algorithm='sr'"):
            calculate_sasa_batch(coords[np.newaxis], radii, algorithm="lr", bitmask="filter")

    def test_filter_with_too_many_points_falls_back_to_plain_sr(self):
        coords, radii = _overlapping_cloud(n_atoms=60)
        coords = coords.astype(np.float64)
        radii = radii.astype(np.float64)

        plain = calculate_sasa(coords, radii, n_points=2000)
        with pytest.warns(UserWarning, match="bitmask='filter' requires n_points in 1..1024"):
            filtered = calculate_sasa(coords, radii, n_points=2000, bitmask="filter")
        np.testing.assert_array_equal(filtered.atom_areas, plain.atom_areas)
