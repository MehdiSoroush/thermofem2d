"""Application and result-export regression tests."""
import json
import shutil
import subprocess
from pathlib import Path
import numpy as np
import pytest

from thermofem2d import __version__
from thermofem2d.cli import main
from thermofem2d.solve import solve_model
from thermofem2d.verification import insulated_energy_audit


def test_installed_console_command_exits_successfully(tmp_path, base_config):
    executable = shutil.which("thermofem2d")
    assert executable is not None, "the package console script must be installed"
    base_config["geometry"].update(per_side=2, radial=2)
    config = tmp_path / "model.json"
    config.write_text(json.dumps(base_config), encoding="utf-8")
    out = tmp_path / "case"
    run = subprocess.run([executable, "--config", str(config), "--out", str(out)],
                         capture_output=True, text=True, timeout=120)
    assert run.returncode == 0, run.stderr
    summary = json.loads((out / "data" / "summary.json").read_text())
    assert summary["version"] == __version__
    conn = np.loadtxt(out / "data" / "element_connectivity.csv",
                      skiprows=1, delimiter=",", dtype=int)
    assert conn.shape == (summary["elements"], 3)
    assert conn.min() >= 0 and conn.max() < summary["nodes"]


def test_reused_output_directory_has_no_stale_histories(tmp_path, base_config):
    base_config["geometry"].update(per_side=2, radial=2)
    a = base_config["analysis"]
    a.update(thermoelastic_mode="coupled_dynamic", thermal_mode="transient",
             time_step=1e-4, steps=2)
    config = tmp_path / "model.json"
    out = tmp_path / "case"
    config.write_text(json.dumps(base_config), encoding="utf-8")
    main(["--config", str(config), "--out", str(out)])
    data = out / "data"
    figures = out / "figures"
    history = np.loadtxt(data / "temperature_history.csv", skiprows=1, delimiter=",")
    assert history.shape[0] == 3
    assert (data / "mechanical_displacement_history.csv").exists()
    assert (figures / "mechanical_history.png").exists()
    unrelated = out / "notes.txt"
    unrelated.write_text("retain", encoding="utf-8")
    a.update(thermoelastic_mode="one_way_quasistatic", thermal_mode="steady")
    config.write_text(json.dumps(base_config), encoding="utf-8")
    main(["--config", str(config), "--out", str(out)])
    for name in ("temperature_history.csv", "mechanical_displacement_history.csv",
                 "mechanical_velocity_history.csv"):
        assert not (data / name).exists()
    for name in ("thermal_history.png", "mechanical_history.png"):
        assert not (figures / name).exists()
    assert unrelated.read_text() == "retain"


def test_energy_reference_rejects_result_without_feedback(base_config):
    base_config["geometry"].update(per_side=2, radial=2)
    a = base_config["analysis"]
    a.update(thermoelastic_mode="coupled_dynamic", thermal_mode="transient",
             time_step=1e-4, steps=2, temperature_bc={}, thermoelastic_feedback=False)
    result = solve_model(base_config)
    a["thermoelastic_feedback"] = True
    with pytest.raises(ValueError, match="fully coupled"):
        insulated_energy_audit(base_config, result)
