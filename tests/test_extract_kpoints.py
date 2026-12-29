"""
Tests for k2y.extract_kpoints.extract_kpoints_from_pwin.
"""
import textwrap

import numpy as np
import pytest

from k2y.extract_kpoints import extract_kpoints_from_pwin


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _write_pwin(tmp_path, kpoints_block: str) -> str:
    """Write a minimal pw.x input containing kpoints_block and return the path."""
    content = textwrap.dedent("""\
        &CONTROL
          calculation = 'nscf'
        /
        &SYSTEM
          ibrav = 0, nat = 2, ntyp = 1
          ecutwfc = 20.0
        /
        &ELECTRONS
        /
        ATOMIC_SPECIES
        Si 28.085 Si.upf
        ATOMIC_POSITIONS crystal
        Si 0.00 0.00 0.00
        Si 0.25 0.25 0.25
    """) + "\n" + textwrap.dedent(kpoints_block)
    p = tmp_path / "test.in"
    p.write_text(content)
    return str(p)


# ---------------------------------------------------------------------------
# Tests against the real Si.scf.in fixture
# ---------------------------------------------------------------------------

class TestRealSiScfIn:

    def test_returns_ndarray(self, scf_in_path):
        kpts, _ = extract_kpoints_from_pwin(str(scf_in_path))
        assert isinstance(kpts, np.ndarray)

    def test_kpoints_count(self, scf_in_path):
        """Si.scf.in contains 8 explicit k-points."""
        kpts, _ = extract_kpoints_from_pwin(str(scf_in_path))
        assert kpts.shape[0] == 8

    def test_kpoints_shape(self, scf_in_path):
        kpts, _ = extract_kpoints_from_pwin(str(scf_in_path))
        assert kpts.ndim == 2
        assert kpts.shape[1] == 3

    def test_kpoints_type_crystal(self, scf_in_path):
        _, ktype = extract_kpoints_from_pwin(str(scf_in_path))
        assert ktype.lower() == "crystal"

    def test_gamma_point_present(self, scf_in_path):
        """The 2×2×2 grid for Si must include Γ = (0, 0, 0)."""
        kpts, _ = extract_kpoints_from_pwin(str(scf_in_path))
        gamma = np.array([0.0, 0.0, 0.0])
        dists = np.linalg.norm(kpts - gamma, axis=1)
        assert dists.min() < 1e-6

    def test_kpoints_in_unit_cell(self, scf_in_path):
        """All k-point coordinates must be in [0, 1) for a crystal-type grid."""
        kpts, _ = extract_kpoints_from_pwin(str(scf_in_path))
        assert np.all(kpts >= -1e-6)
        assert np.all(kpts <= 1.0 + 1e-6)


# ---------------------------------------------------------------------------
# Error cases
# ---------------------------------------------------------------------------

def test_file_not_found():
    with pytest.raises(FileNotFoundError):
        extract_kpoints_from_pwin("/nonexistent/input.in")


def test_no_kpoints_card(tmp_path):
    content = textwrap.dedent("""\
        &CONTROL
        /
        &SYSTEM
          ibrav = 0, nat = 1, ntyp = 1
        /
    """)
    p = tmp_path / "no_kpts.in"
    p.write_text(content)
    with pytest.raises(ValueError, match="K_POINTS"):
        extract_kpoints_from_pwin(str(p))


# ---------------------------------------------------------------------------
# Synthetic inputs
# ---------------------------------------------------------------------------

def test_tpiba_type(tmp_path):
    block = """\
        K_POINTS tpiba
        2
        0.0  0.0  0.0  0.5
        0.5  0.0  0.0  0.5
    """
    p = _write_pwin(tmp_path, block)
    kpts, ktype = extract_kpoints_from_pwin(p)
    assert ktype.lower() == "tpiba"
    assert kpts.shape == (2, 3)
    np.testing.assert_allclose(kpts[0], [0.0, 0.0, 0.0])
    np.testing.assert_allclose(kpts[1], [0.5, 0.0, 0.0])


def test_weights_not_included_in_output(tmp_path):
    """Third column (weights) should be excluded; only first 3 coordinates kept."""
    block = """\
        K_POINTS crystal
        3
        0.0  0.0  0.0  0.125
        0.5  0.0  0.0  0.125
        0.5  0.5  0.0  0.125
    """
    p = _write_pwin(tmp_path, block)
    kpts, _ = extract_kpoints_from_pwin(p)
    assert kpts.shape == (3, 3)
    np.testing.assert_allclose(kpts[2], [0.5, 0.5, 0.0])


# The input mesh does not tell us which points survived symmetry reduction
# or their order. Use a non-orthogonal basis to catch a transposed conversion.
PW_XML = """\
<espresso>
  <input><k_points_IBZ><k_point>9 9 9</k_point></k_points_IBZ></input>
  <output>
    <basis_set>
      <reciprocal_lattice>
        <b1>1 1 0</b1><b2>0 2 0</b2><b3>0 0 2</b3>
      </reciprocal_lattice>
    </basis_set>
    <band_structure>
      <nks>2</nks>
      <ks_energies><k_point weight="0.7">-0.25 0.75 0.25</k_point></ks_energies>
      <ks_energies><k_point weight="0.3">0.5 1 0.5</k_point></ks_energies>
    </band_structure>
  </output>
</espresso>
"""


def test_pw_xml_uses_output_order_and_crystal_coordinates(tmp_path):
    xml = tmp_path / "data-file-schema.xml"
    xml.write_text(PW_XML.replace("<espresso>", '<espresso xmlns="urn:pw">'))
    points, kind = extract_kpoints_from_pwin(xml)
    assert kind == "crystal"
    np.testing.assert_allclose(points, [[-0.25, 0.5, 0.125], [0.5, 0.25, 0.25]])


@pytest.mark.parametrize("card", ["K_POINTS automatic", "K_POINTS {automatic}", "K_POINTS (automatic)"])
def test_automatic_uses_the_saved_grid(tmp_path, card):
    infile = tmp_path / "nscf.in"
    infile.write_text(
        "&CONTROL\n prefix='Si', outdir='./scratch'\n/\n"
        f"{card}\n18 18 1 0 0 0\nATOMIC_POSITIONS crystal\nSi 0 0 0\n"
    )
    save = tmp_path / "scratch" / "Si.save"
    save.mkdir(parents=True)
    (save / "data-file-schema.xml").write_text(PW_XML)
    points, kind = extract_kpoints_from_pwin(infile)
    assert kind == "crystal"
    np.testing.assert_allclose(points, [[-0.25, 0.5, 0.125], [0.5, 0.25, 0.25]])


def test_automatic_without_output_reports_which_file_is_needed(tmp_path):
    infile = _write_pwin(tmp_path, "K_POINTS automatic\n18 18 1 0 0 0\n")
    with pytest.raises(FileNotFoundError, match="data-file-schema.xml"):
        extract_kpoints_from_pwin(infile)


@pytest.mark.parametrize("broken, message", [
    (PW_XML.replace("<nks>2", "<nks>3"), "nks"),
    (PW_XML.replace("0.5 1 0.5", "0.5 1"), "k_point"),
    (PW_XML.replace("0 0 2", "0 0 0"), "reciprocal"),
])
def test_bad_output_does_not_return_a_partial_grid(tmp_path, broken, message):
    xml = tmp_path / "data-file-schema.xml"
    xml.write_text(broken)
    with pytest.raises(ValueError, match=message):
        extract_kpoints_from_pwin(xml)
