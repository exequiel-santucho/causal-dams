import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from causal_dams import data, simulation
from causal_dams.analysis import audit_hellgren, placebo_level
from causal_dams.hst import Model, Scale, Spec, boot, year_draws
from causal_dams.numbers import dec, thousands

ROOT = Path(__file__).resolve().parents[1]
ICOLD = ROOT / "data" / "raw" / data.ICOLD_FILENAME


def toy(slope=2.0, n=1500, seed=0):
    rng = np.random.default_rng(seed)
    index = pd.date_range("2000-01-01", periods=n, freq="D")
    h = 200 + 10 * np.sin(2 * np.pi * index.day_of_year / 365.25) + rng.normal(0, 3, n)
    y = slope * h + 3 * np.cos(2 * np.pi * index.day_of_year / 365.25) + rng.normal(0, 0.1, n)
    return pd.DataFrame({"h": h, "y": y}, index=index)


def test_ame_recovers_known_slope():
    frame = toy()
    assert Model(frame, Scale.of(frame["h"]), Spec()).ame() == pytest.approx(2.0, abs=0.02)


def test_ame_does_not_depend_on_level_origin_but_first_coefficient_does():
    frame = toy()
    moved = frame.assign(h=frame["h"] + 50)
    a, b = Model(frame, Scale(150.0, 100.0), Spec()), Model(moved, Scale(150.0, 100.0), Spec())
    assert a.ame() == pytest.approx(b.ame(), abs=1e-5)
    assert abs(a.coef()[1] - b.coef()[1]) > 1


def test_bootstrap_resamples_whole_years_and_is_deterministic():
    years = np.repeat([2000, 2001, 2002], 10)
    first, second = year_draws(years, 5, seed=7), year_draws(years, 5, seed=7)
    for a, b in zip(first, second):
        assert np.array_equal(a, b)
        assert all(np.sum(years[a] == y) % 10 == 0 for y in (2000, 2001, 2002))
    (low, high), draws = boot(lambda rows: float(np.mean(years[rows])), years, 20)
    assert low <= high and len(draws) == 20


def test_placebo_uses_same_date_of_another_year():
    index = pd.date_range("2000-01-01", "2012-12-31", freq="D")
    raw = pd.DataFrame({"h": index.year * 1000.0 + index.day_of_year}, index=index)
    frame = raw.loc[["2000-03-01", "2012-02-29"]]
    level = placebo_level(frame, raw, 1)
    assert level[0] == raw.at[pd.Timestamp("2001-03-01"), "h"]
    assert level[1] == raw.at[pd.Timestamp("2000-02-28"), "h"]


@pytest.mark.parametrize("scenario,expected", [("A", 0.0), ("B", -0.04)])
def test_simulated_intervention_matches_equations(scenario, expected):
    noise = simulation.draw_noise(np.random.default_rng(1))
    base = simulation.structural(noise, scenario)
    up = simulation.structural(noise, scenario, 0.05)
    down = simulation.structural(noise, scenario, -0.05)
    effect = (up["y"] - down["y"]) / 0.1
    direct = 0.9 + 0.024 * (base["h"] - 215)
    assert (effect - direct).iloc[400:].mean() == pytest.approx(expected, abs=1e-6)


def test_hellgren_audit_rejects_level_and_temperature_truth():
    frame = pd.DataFrame({
        "timestamp": pd.date_range("1999-12-01", periods=6, freq="14D"),
        "UD": np.arange(6.0), "Bu_I": np.arange(6.0), "Outside": 1.0, "Inside": 2.0, "Water": 3.0,
    })
    audit = audit_hellgren(frame)
    assert audit["has_level_column"] is False
    assert audit["permits_true_level_effect"] is False
    assert audit["permits_true_temperature_effect"] is False


def test_number_format():
    assert dec(1.075) == "1,07" or dec(1.075) == "1,08"
    assert dec(-0.871) == "−0,87"
    assert dec(-0.001) == "0,00"
    assert thousands(51662.4) == "51.662"


def test_no_raw_data_is_tracked():
    tracked = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.split()
    assert not [p for p in tracked if p.startswith("data/raw") or p.endswith((".csv", ".xls", ".xlsx"))]


@pytest.mark.data
@pytest.mark.skipif(not ICOLD.exists(), reason="faltan los datos; correr python -m causal_dams")
def test_pilot_numbers_reproduce():
    from causal_dams.analysis import analyse_sensor

    raw = data.load_icold(ICOLD)
    expected = {"cb2": (0.649, 1.075, 0.753, 1.384, -0.871), "cb3": (0.255, 0.283, 0.228, 0.317, -0.106)}
    for sensor, (naive, hst, low, high, temp) in expected.items():
        result, _ = analyse_sensor(raw, sensor)
        assert result["ame"]["naive"]["estimate"] == pytest.approx(naive, abs=5e-4)
        assert result["ame"]["hst"]["estimate"] == pytest.approx(hst, abs=5e-4)
        assert result["ame"]["hst"]["low"] == pytest.approx(low, abs=5e-4)
        assert result["ame"]["hst"]["high"] == pytest.approx(high, abs=5e-4)
        assert result["temperature"]["T30"]["estimate"] == pytest.approx(temp, abs=5e-4)
        assert all(c["crosses_zero"] for c in result["coefficients"])
        assert result["negative_control"]["contains_zero"]


def test_series_02_seeing_vs_doing(tmp_path):
    """Module 02: the naive slope is confounded; do() and adjustment recover the truth."""
    import os
    import re
    import shutil
    import sys

    src = Path(__file__).resolve().parents[1] / "series" / "02-seeing-vs-doing" / "seeing_vs_doing.py"
    script = shutil.copy(src, tmp_path / src.name)
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, check=True,
                         env={**os.environ, "MPLBACKEND": "Agg"}).stdout
    slope = {k: float(re.search(rf"{k}[^\n]*?:\s+([\d.]+) mm/m", out).group(1))
             for k in ["Naive slope", "Interventional slope", "Adjusted for season", "Adjusted for temperature"]}
    assert slope["Naive slope"] > 1.2
    for k in ["Interventional slope", "Adjusted for season", "Adjusted for temperature"]:
        assert abs(slope[k] - 0.80) < 0.05
    assert (tmp_path / "figures" / "seeing_vs_doing.png").exists()


def test_series_03_draw_the_dag_first(tmp_path):
    """Module 03: the right adjustment set recovers total/direct; mediator and collider sets fail."""
    import os
    import re
    import shutil
    import sys

    src = Path(__file__).resolve().parents[1] / "series" / "03-draw-the-dag-first" / "draw_the_dag.py"
    script = shutil.copy(src, tmp_path / src.name)
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, check=True,
                         env={**os.environ, "MPLBACKEND": "Agg"}).stdout

    def mc(label):
        return float(re.search(rf"MC  {re.escape(label)}\s+mean\s+(-?[\d.]+)", out).group(1))

    assert re.search(r"do\(\): total 0\.800 mm/m, direct 0\.500 mm/m", out)
    assert mc("none") > 1.2                                          # confounded
    assert abs(mc("+ temperature") - 0.80) < 0.02                    # total effect
    assert abs(mc("+ temperature + piezometer") - 0.50) < 0.02       # direct effect
    assert mc("+ temperature + extensometer") < 0.50                 # collider bias
    assert mc("everything") < 0.20                                   # every sensor: fails
    for name in ["draw_the_dag.png", "a_dag.png", "b_three_structures.png",
                 "c_adjustment_sets.png", "d_collider_explaining_away.png"]:
        assert (tmp_path / "figures" / name).exists()


def test_series_04_the_number_that_matters(tmp_path):
    """Module 04: adjusted AME recovers the truth; naive AME is biased only under strong confounding."""
    import os
    import re
    import shutil
    import sys

    src = Path(__file__).resolve().parents[1] / "series" / "04-the-number-that-matters" / "average_effect.py"
    script = shutil.copy(src, tmp_path / src.name)
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, check=True,
                         env={**os.environ, "MPLBACKEND": "Agg"}).stdout

    def block(title):
        part = out.split(title + ":")[1]
        truth = float(re.match(r"\s*truth ([\d.]+) mm/m", part).group(1))
        ame = {k: tuple(float(x) for x in re.search(
            rf"{re.escape(k)} AME:\s+([\d.]+) mm/m \[([\d.]+), ([\d.]+)\]", part).groups())
            for k in ["HST (adjusted)", "Naive (no season)"]}
        return truth, ame

    truth, ame = block("Strong seasonal confounding")
    est, lo, hi = ame["HST (adjusted)"]
    assert abs(est - truth) / truth < 0.05 and lo < truth < hi
    assert ame["Naive (no season)"][1] > truth * 1.3                   # naive CI far above truth
    truth, ame = block("Weak seasonal confounding")
    assert abs(ame["HST (adjusted)"][0] - truth) / truth < 0.05
    assert abs(ame["Naive (no season)"][0] - truth) / truth < 0.15     # naive close when weak
    assert "not found" in out                                          # no results file next to the copy
    for name in ["average_effect.png", "a_gcomputation.png", "b_coefficients_vs_ame.png",
                 "c_ame_adjusted_vs_naive.png"]:
        assert (tmp_path / "figures" / name).exists()


def test_series_05_raise_one_metre(tmp_path):
    """Module 05: the model with the 30-day mean recovers both interventions; current level alone, neither."""
    import os
    import re
    import shutil
    import sys

    src = Path(__file__).resolve().parents[1] / "series" / "05-raise-one-metre" / "raise_one_metre.py"
    script = shutil.copy(src, tmp_path / src.name)
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, check=True,
                         env={**os.environ, "MPLBACKEND": "Agg"}).stdout

    def block(title):
        part = out.split(title + ":")[1]
        return {k: tuple(float(x) for x in re.search(
            rf"{re.escape(k)}:\s+([\d.]+) mm/m \[([\d.]+), ([\d.]+)\]", part).groups())
            for k in ["(a) Instantaneous, history fixed", "(b) Sustained >= 30 days",
                      "(c) Current level only (HST)"]}

    slow = block("Slow operation (level wanders for about a month)")
    fast = block("Fast operation (level wanders for about a week)")
    for res in (slow, fast):
        est, lo, hi = res["(a) Instantaneous, history fixed"]
        assert lo < 0.40 < hi and abs(est - 0.40) < 0.05
        est, lo, hi = res["(b) Sustained >= 30 days"]
        assert lo < 0.90 < hi and abs(est - 0.90) < 0.07
        _, lo, hi = res["(c) Current level only (HST)"]
        assert 0.40 < lo and hi < 0.90                                 # covers neither truth
    assert slow["(c) Current level only (HST)"][0] > fast["(c) Current level only (HST)"][0] + 0.1
    assert "not found" in out                                          # no results file next to the copy
    for name in ["raise_one_metre.png", "a_step_response.png", "b_estimates_vs_truths.png"]:
        assert (tmp_path / "figures" / name).exists()


def test_series_06_try_to_break_your_result(tmp_path):
    """Module 06: refutations pass in the clean world; a hidden cause breaks coverage, placebos catch the naive model."""
    import os
    import re
    import shutil
    import sys

    src = Path(__file__).resolve().parents[1] / "series" / "06-try-to-break-your-result" / "break_your_result.py"
    script = shutil.copy(src, tmp_path / src.name)
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, check=True,
                         env={**os.environ, "MPLBACKEND": "Agg"}).stdout

    def interval(after, label):
        part = out.split(after)[1]
        return tuple(float(x) for x in re.search(
            rf"{re.escape(label)}\s+(-?[\d.]+) mm/m \[(-?[\d.]+), (-?[\d.]+)\]", part).groups())

    est, lo, hi = interval("truth 0.80:", "Clean world")
    assert lo < 0.80 < hi and abs(est - 0.80) < 0.05
    _, lo, hi = interval("(should be 0):", "Clean world")
    assert lo < 0 < hi                                                 # negative control passes when right
    hst = re.search(r"Placebo, HST: (\d+) of 11", out)
    naive = re.search(r"Placebo, Naive \(no season\): (\d+) of 11", out)
    assert int(hst.group(1)) >= 9 and int(naive.group(1)) <= 2         # placebo catches the missing season
    assert out.count("CIs overlap: yes") == 2

    rows = {name: [float(x) for x in re.search(
        rf"{name}\s+([\d.]+)\s+(-?\d+)%\s+([\d.]+)\s+(\d+)%\s+(-?[\d.]+)\s+(\d+)%", out).groups()]
        for name in ["Clean world", "Hidden-cause world"]}
    clean, hidden = rows["Clean world"], rows["Hidden-cause world"]
    assert abs(clean[0] - 0.80) < 0.02 and clean[3] >= 80             # unbiased, coverage near nominal
    assert hidden[1] >= 3 and hidden[3] <= 75                          # biased, overconfident
    assert abs(clean[4]) < 0.01 < hidden[4]                            # negative control off 0 on average
    assert clean[5] <= 15 < hidden[5]
    assert "not found" in out                                          # no results file next to the copy
    for name in ["refutation_dashboard.png", "a_negative_control.png", "b_placebos.png", "c_early_late.png",
                 "d_coverage.png"]:
        assert (tmp_path / "figures" / name).exists()


def test_series_07_causal_discovery_and_its_limits(tmp_path):
    """Module 07: discovery recovers the clean graph; a hidden cause adds links, a rigid rule drops h -> d."""
    import os
    import re
    import shutil
    import sys

    src = Path(__file__).resolve().parents[1] / "series" / "07-causal-discovery-and-its-limits" / "causal_discovery.py"
    script = shutil.copy(src, tmp_path / src.name)
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, check=True,
                         env={**os.environ, "MPLBACKEND": "Agg"}).stdout

    rows = {name: [float(x) for x in re.search(
        rf"^{name}\s+([\d.]+)\s+([\d.]+)\s+(\d+)%\s+([\d.]+)$", out, re.M).groups()]
        for name in ["Clean", "Hidden common cause", "Seasonality left in", "Short record", "Rigid operating rule"]}
    clean = rows["Clean"]
    assert clean[0] >= 0.9 and clean[1] >= 0.95                       # assumptions met: graph comes back
    assert rows["Hidden common cause"][0] <= 0.7                       # hidden cause: many wrong links
    assert rows["Seasonality left in"][0] < clean[0]
    assert rows["Short record"][1] < clean[1]                          # short record: links missed
    assert rows["Rigid operating rule"][1] <= 0.7                      # near-deterministic rule: links missed
    assert "not found" in out                                          # no results file next to the copy
    for name in ["graphs_true_vs_recovered.png", "edge_accuracy.png"]:
        assert (tmp_path / "figures" / name).exists()


def test_series_08_takeaways(tmp_path):
    """Module 08: the workflow derives the right sets, recovers both truths and passes its refutations."""
    import os
    import re
    import shutil
    import sys

    src = Path(__file__).resolve().parents[1] / "series" / "08-takeaways" / "causal_workflow.py"
    script = shutil.copy(src, tmp_path / src.name)
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, check=True,
                         env={**os.environ, "MPLBACKEND": "Agg"}).stdout
    assert "[instant] valid smallest adjustment sets: [['level_past', 'season']]" in out
    assert "[sustained] valid smallest adjustment sets: [['season']]" in out
    assert out.count("sensor: NOT valid") == 4                         # mediator and collider rejected
    for name, truth in [("instant", 0.40), ("sustained", 0.80)]:
        est, lo, hi = (float(x) for x in re.search(
            rf"\[{name}\] AME of \+1 m: (-?[\d.]+) mm/m \[(-?[\d.]+), (-?[\d.]+)\]", out).groups())
        assert lo < truth < hi and abs(est - truth) < 0.03
    everything = float(re.search(r"every sensor in the model: (-?[\d.]+)", out).group(1))
    assert everything < 0.2                                            # adjusting for everything breaks it
    assert out.count("-> pass") == 2 and out.count("-> overlap") == 2
    assert all(int(k) >= 9 for k in re.findall(r"placebo, same date other year: (\d+) of 11", out))
    assert out.count("CHECK      toy dam only") == 2
    assert (tmp_path / "figures" / "causal_workflow.png").exists()
