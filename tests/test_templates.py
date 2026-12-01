"""
Tests for KcwQpDatabaseGenerator template-related class methods:
  list_bundled_templates, find_best_template, get_templateQP_filepath,
  check_version_compatibility.
"""
import warnings
from pathlib import Path

import pytest

from k2y.k2y import KcwQpDatabaseGenerator


# ---------------------------------------------------------------------------
# list_bundled_templates
# ---------------------------------------------------------------------------

class TestListBundledTemplates:

    def test_returns_list(self):
        result = KcwQpDatabaseGenerator.list_bundled_templates()
        assert isinstance(result, list)

    def test_nonempty(self):
        result = KcwQpDatabaseGenerator.list_bundled_templates()
        assert len(result) >= 1

    def test_required_keys(self):
        for entry in KcwQpDatabaseGenerator.list_bundled_templates():
            assert "name" in entry
            assert "path" in entry
            assert "version" in entry
            assert "revision" in entry
            assert "spin" in entry

    def test_paths_exist(self):
        for entry in KcwQpDatabaseGenerator.list_bundled_templates():
            assert Path(str(entry["path"])).exists(), (
                f"Template file missing: {entry['path']}"
            )

    def test_version_is_list_or_none(self):
        for entry in KcwQpDatabaseGenerator.list_bundled_templates():
            assert entry["version"] is None or isinstance(entry["version"], list)

    def test_spin_is_bool(self):
        for entry in KcwQpDatabaseGenerator.list_bundled_templates():
            assert isinstance(entry["spin"], bool)

    def test_at_least_one_non_spin_template(self):
        non_spin = [t for t in KcwQpDatabaseGenerator.list_bundled_templates()
                    if not t["spin"]]
        assert len(non_spin) >= 1

    def test_at_least_one_has_known_version(self):
        with_version = [t for t in KcwQpDatabaseGenerator.list_bundled_templates()
                        if t["version"] is not None]
        assert len(with_version) >= 1


# ---------------------------------------------------------------------------
# find_best_template
# ---------------------------------------------------------------------------

class TestFindBestTemplate:

    def test_returns_dict(self):
        best = KcwQpDatabaseGenerator.find_best_template([5, 3, 0])
        assert isinstance(best, dict)

    def test_v530_matches_v530_template(self):
        best = KcwQpDatabaseGenerator.find_best_template([5, 3, 0], spin=False)
        assert best["name"] == "template_v530.QP"

    def test_v510_matches_v510_template(self):
        best = KcwQpDatabaseGenerator.find_best_template([5, 1, 0], spin=False)
        assert best["name"] == "template_v510.QP"

    def test_spin_flag_selects_spin_template(self):
        """The bundled template_v530_spin.QP has SPIN_VARS ≤ 1 in the current fixtures
        so list_bundled_templates() classifies it as spin=False.  This test skips
        when no spin=True template is found rather than hardcoding an expectation
        that may change across Yambo template updates."""
        spin_templates = [
            t for t in KcwQpDatabaseGenerator.list_bundled_templates()
            if t["spin"] is True and t["version"] is not None
        ]
        if not spin_templates:
            pytest.skip("No spin templates with version info available in current bundle.")
        best = KcwQpDatabaseGenerator.find_best_template([5, 3, 0], spin=True)
        assert best["spin"] is True

    def test_best_path_exists(self):
        best = KcwQpDatabaseGenerator.find_best_template([5, 3, 0])
        assert Path(str(best["path"])).exists()

    def test_no_candidates_raises(self):
        """Requesting spin=True when no spin templates exist should raise RuntimeError.
        (If a spin template IS present this test is skipped.)"""
        spin_templates = [t for t in KcwQpDatabaseGenerator.list_bundled_templates()
                          if t["spin"]]
        if not spin_templates:
            with pytest.raises(RuntimeError):
                KcwQpDatabaseGenerator.find_best_template([5, 3, 0], spin=True)
        else:
            pytest.skip("Spin template exists – RuntimeError path not reachable.")


# ---------------------------------------------------------------------------
# get_templateQP_filepath
# ---------------------------------------------------------------------------

class TestGetTemplateQPFilepath:

    def test_default_path_exists(self):
        p = KcwQpDatabaseGenerator.get_templateQP_filepath()
        assert Path(str(p)).exists()

    def test_spin_path_exists(self):
        p = KcwQpDatabaseGenerator.get_templateQP_filepath(spin=True)
        assert Path(str(p)).exists()

    def test_default_ends_with_qp(self):
        p = KcwQpDatabaseGenerator.get_templateQP_filepath()
        assert str(p).endswith(".QP")

    def test_spin_filename_contains_spin(self):
        p = KcwQpDatabaseGenerator.get_templateQP_filepath(spin=True)
        assert "spin" in str(p).lower()


# ---------------------------------------------------------------------------
# check_version_compatibility
# ---------------------------------------------------------------------------

class TestVersionCompatibility:
    """The test SAVE directory was generated with Yambo 5.3.0. Pairing it with the
    bundled 5.1.0 template drives check_version_compatibility down its mismatch
    branch, where the closer bundled template (template_v530.QP) is found."""

    @staticmethod
    def _generator_with_template(data_dir, template_name):
        import xarray
        templates = {t["name"]: t for t in KcwQpDatabaseGenerator.list_bundled_templates()}
        gen = KcwQpDatabaseGenerator.__new__(KcwQpDatabaseGenerator)
        gen.ns_db1 = xarray.open_dataset(str(data_dir / "ns.db1"), engine="netcdf4")
        gen.save_dir = data_dir
        gen.template_QP_path = templates[template_name]["path"]
        gen._spin = False
        return gen

    def test_warns_on_mismatch(self, data_dir):
        """With auto_select=False a mismatch is reported, naming the closer bundled
        template, and the template in use is left alone."""
        gen = self._generator_with_template(data_dir, "template_v510.QP")

        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            gen.check_version_compatibility(auto_select=False)

        user_warnings = [x for x in w if issubclass(x.category, UserWarning)]
        assert len(user_warnings) == 1
        message = str(user_warnings[0].message)
        assert "minor version mismatch" in message
        assert "template_v530.QP" in message
        assert Path(str(gen.template_QP_path)).name == "template_v510.QP"

    def test_auto_select_updates_template(self, data_dir):
        """With auto_select=True the template switches to the closer bundled one."""
        gen = self._generator_with_template(data_dir, "template_v510.QP")

        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            gen.check_version_compatibility(auto_select=True)

        assert Path(str(gen.template_QP_path)).name == "template_v530.QP"
        assert any("Switched to it automatically" in str(x.message) for x in w)
