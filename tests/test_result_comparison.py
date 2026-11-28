"""Regression tests for structured result comparison and review classification."""
import importlib.util
from pathlib import Path

from PIL import Image

PATH = Path(__file__).resolve().parents[1] / "examples/scripts/compare_generated_results.py"
SPEC = importlib.util.spec_from_file_location("compare_generated_results", PATH)
mod = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(mod)


def pair(tmp_path, name, old, new):
    a, b = tmp_path/"reference"/"results"/name, tmp_path/"candidate"/"results"/name
    a.parent.mkdir(parents=True, exist_ok=True)
    b.parent.mkdir(parents=True, exist_ok=True)
    a.write_text(old, encoding="utf-8")
    b.write_text(new, encoding="utf-8")
    return a, b


def test_tolerance_and_runtime(tmp_path):
    a, b = pair(tmp_path, "data.csv",
                "temperature_K,elapsed_wall_s\n300,1\n",
                "temperature_K,elapsed_wall_s\n300.0000001,3\n")
    result = mod.compare_file(a, b)
    assert result["status"] == "within_tolerance"
    assert result["counts"]["runtime_difference"] == 1
    assert result["counts"]["numeric_within_tolerance"] == 1


def test_metadata_and_numeric_differences_are_flagged(tmp_path):
    a, b = pair(tmp_path, "summary.json",
                '{"version":"0.3.0","T":300.0}', '{"version":"0.8.0","T":310.0}')
    result = mod.compare_file(a, b)
    assert result["status"] == "review_required"
    assert result["counts"]["numeric_difference"] == 1
    assert result["counts"]["metadata_difference"] == 1


def test_inventory_detects_missing_and_new_outputs(tmp_path):
    a, b = pair(tmp_path, "data.csv", "x\n1\n", "x\n1\n")
    a.with_name("missing.csv").write_text("x\n2\n")
    b.with_name("new.csv").write_text("x\n3\n")
    result = mod.compare_outputs(a.parents[1], b.parents[1])
    assert result["counts"] == {"byte_identical": 1, "missing_output": 1, "new_output": 1}


def test_image_differences_require_review(tmp_path):
    a, b = tmp_path/"old.png", tmp_path/"new.png"
    Image.new("RGB", (2, 2), "white").save(a)
    Image.new("RGB", (2, 2), "black").save(b)
    result = mod.compare_file(a, b)
    assert result["status"] == "review_required"
    assert result["changed_pixels"] == 4


def test_large_integer_identifiers_require_exact_agreement(tmp_path):
    a, b = pair(tmp_path, "data.csv", "node_id\n1000000000\n", "node_id\n1000000001\n")
    assert mod.compare_file(a, b)["counts"]["structure_difference"] == 1


def test_identical_nonfinite_data_requires_review(tmp_path):
    a, b = pair(tmp_path, "data.csv", "T_K\nnan\n", "T_K\nnan\n")
    assert mod.compare_file(a, b)["status"] == "review_required"


def test_numeric_looking_json_strings_are_metadata(tmp_path):
    a, b = pair(tmp_path, "summary.json", '{"id":"01"}', '{"id":"1"}')
    assert mod.compare_file(a, b)["counts"]["metadata_difference"] == 1


def test_heat_flux_absolute_tolerance(tmp_path):
    a, b = pair(tmp_path, "flux.csv", "heat_flux_x_W_per_m2\n1e-11\n",
                "heat_flux_x_W_per_m2\n0.0\n")
    assert mod.compare_file(a, b)["status"] == "within_tolerance"
