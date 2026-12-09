"""Check optimization caching with a built simulator.

    python3 test/test_optimization_cache.py [binary]
"""

import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile


TEST_DIR = Path(__file__).resolve().parent
FULL_HORIZON = {"control horizon in ts": 24, "control update freq in ts": 24}


def check_cache(binary, work):
    fixture = json.loads((TEST_DIR / "test-config/test_config.json").read_text())
    scenario = next(s for s in fixture["Scenarios"] if s["id"] == 10)
    (work / "expansion_scenarios").symlink_to(TEST_DIR / "test-config/expansion_scenarios")
    cache = work / "cache"

    def run(name, *, enable_cache=True, **changes):
        selected = scenario | {"ev data path": str(TEST_DIR / "test-data/ev-data_v2")} | changes
        output = work / name
        config = work / f"{name}.json"
        defaults = fixture["Default Scenario Values"] | {
            "data input path": str(TEST_DIR / "test-data"),
            "data output path": str(output),
            "cache directory": str(cache),
        }
        config.write_text(json.dumps({"Default Scenario Values": defaults, "Scenarios": [selected]}))
        cache_args = ["--read-and-write-optimization-cache"] if enable_cache else []
        completed = subprocess.run(
            [str(binary), "--config", str(config), "--seed", "1234", "--ccmd-output", "all",
             "--n_threads", "3", "--max-parallel-opti-vars", "200", "--stop-on-cc-err",
             *cache_args, str(selected["id"])],
            cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60,
        )
        assert completed.returncode == 0, completed.stdout
        results = output / f"S{selected['id']:04d}" / "no param vari"
        commands = json.loads((results / "CU-control-commands.json").read_text())
        metrics = (results / "metrics-per-cu.csv").read_bytes()
        return sorted(commands, key=lambda command: (command["ts"], command["cuID"])), metrics

    def snapshot(root=cache):
        return {
            entry: (entry.stat().st_ino, entry.stat().st_mtime_ns)
            for entry in root.glob("optimization-results/*/*.bin.gz")
        }

    uncached = run("full-uncached", enable_cache=False, **FULL_HORIZON)
    assert not (cache / "optimization-results").exists(), "Caching occurred without the flag"

    cold = run("full-cold", **FULL_HORIZON)
    assert cold == uncached
    initial = snapshot()
    assert len(initial) == 2 and all(entry.name.startswith("1-") for entry in initial)
    assert run("full-warm", **FULL_HORIZON) == cold
    assert snapshot() == initial, "A warm run replaced cache entries"
    assert run("another-scenario", **(FULL_HORIZON | {"id": 13}))[0] == cold[0]
    assert snapshot() == initial, "A different scenario ID prevented reuse"

    separate_cache = work / "separate-optimization-cache"
    separate_config = FULL_HORIZON | {"optimization cache directory": separate_cache.name}
    assert run("separate-cache-cold", **separate_config) == cold
    separate_entries = snapshot(separate_cache)
    assert {entry.relative_to(separate_cache) for entry in separate_entries} == {
        entry.relative_to(cache) for entry in initial
    }
    assert run("separate-cache-warm", **separate_config) == cold
    assert snapshot(separate_cache) == separate_entries
    assert snapshot() == initial, "The override wrote to the general cache directory"
    assert not list(separate_cache.glob("cache_file_*.json"))

    damaged = next(iter(initial))
    damaged.write_bytes(damaged.read_bytes()[:-7])
    damaged_entries = snapshot()
    assert run("full-uncached-with-existing-cache", enable_cache=False, **FULL_HORIZON) == cold
    assert snapshot() == damaged_entries, "A run without the flag updated the existing cache"
    assert run("full-repaired", **FULL_HORIZON) == cold
    repaired = snapshot()
    assert repaired.keys() == damaged_entries.keys()
    assert [entry for entry in repaired if repaired[entry] != damaged_entries[entry]] == [damaged]
    gzip.decompress(damaged.read_bytes())

    hp_config = FULL_HORIZON | {"expansion id": 4}
    run("hp-baseline", **hp_config)
    for name, changes in (
        ("ev-soc", FULL_HORIZON | {"EV departure min SOC": 0.6}),
        ("hp-flexibility", hp_config | {"HP flexibility in ts": 3}),
        ("prices", FULL_HORIZON | {"use prices time series ia": False}),
    ):
        before = snapshot()
        changed = run(name, **changes)
        after = snapshot()
        assert after.keys() > before.keys(), f"{name} did not create cache entries"
        assert all(after[entry] == before[entry] for entry in before)
        assert run(f"{name}-warm", **changes) == changed
        assert snapshot() == after

    sizing_config = FULL_HORIZON | {
        "expansion PV sizing mode": "Optimized",
        "expansion BS capacity computation mode": "optimized",
        "expansion BS power computation mode": "Use E:P-ratio",
        "expansion BS E:P ratio": 2.0,
        "installation cost PV per kWp": 0.1,
        "installation cost BS per kWh": 0.1,
    }
    sized = run("sizing-cold", **sizing_config)
    sizing_entries = snapshot()
    assert run("sizing-warm", **sizing_config) == sized
    assert snapshot() == sizing_entries

    rolling_config = {"control horizon in ts": 12, "control update freq in ts": 6}
    rolling = run("rolling-cold", **rolling_config)
    rolling_entries = snapshot()
    assert any(entry.name.startswith("7-") for entry in rolling_entries)
    assert run("rolling-warm", **rolling_config) == rolling
    assert snapshot() == rolling_entries


if __name__ == "__main__":
    executable = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else TEST_DIR.parent / "bin/simulation-opti"
    with tempfile.TemporaryDirectory(prefix="urbanfirexdt-cache-test-") as directory:
        check_cache(executable, Path(directory))
    print("Optimization cache checks passed.")
