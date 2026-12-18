import json
import shutil
from pathlib import Path

import multiqc
import pytest
from multiqc import report


def _run_module_on_dir(data_dir: Path):
    """Run the duplex_seq module with MultiQC file discovery on a temp directory."""
    multiqc.reset()
    multiqc.parse_logs(str(data_dir), run_modules=["duplex_seq"], quiet=True)
    assert len(report.modules) == 1
    return report.modules[0]


def test_parses_two_sample_csv_files(tmp_path):
    fixtures_dir = Path(__file__).parent
    shutil.copy(
        fixtures_dir / "NanoMB1Rep1_test_10k.csv", tmp_path / "NanoMB1Rep1_test_10k.csv"
    )
    shutil.copy(
        fixtures_dir / "NanoMB2Rep1_test_10k.csv", tmp_path / "NanoMB2Rep1_test_10k.csv"
    )

    module = _run_module_on_dir(tmp_path)

    assert "NanoMB1Rep1_test_10k" in module._sample_data
    assert "NanoMB2Rep1_test_10k" in module._sample_data
    assert module._sample_data["NanoMB1Rep1_test_10k"]["efficiency"] == pytest.approx(
        0.0547748866871889
    )
    assert module._sample_data["NanoMB2Rep1_test_10k"]["efficiency"] == pytest.approx(
        0.0512334521098765
    )


def test_parses_uppercase_headers(tmp_path):
    uppercase_csv = tmp_path / "uppercase_headers.csv"
    uppercase_csv.write_text(
        "\n".join(
            [
                "Sample,Metric,Value",
                "UpperSample,Efficiency,0.1",
                "UpperSample,drop_out_rate,0.2",
            ]
        )
    )

    module = _run_module_on_dir(tmp_path)

    assert "UpperSample" in module._sample_data
    assert module._sample_data["UpperSample"]["Efficiency"] == pytest.approx(0.1)
    assert module._sample_data["UpperSample"]["drop_out_rate"] == pytest.approx(0.2)


def test_grouped_section_anchors_are_unique(tmp_path):
    fixtures_dir = Path(__file__).parent
    shutil.copy(
        fixtures_dir / "NanoMB1Rep1_test_10k.csv", tmp_path / "NanoMB1Rep1_test_10k.csv"
    )
    shutil.copy(
        fixtures_dir / "NanoMB2Rep1_test_10k.csv", tmp_path / "NanoMB2Rep1_test_10k.csv"
    )

    module = _run_module_on_dir(tmp_path)

    anchors = [str(s.anchor) for s in module.sections]
    assert len(anchors) == len(set(anchors))
    assert "duplex_seq_on_target_rate" in anchors
    assert "duplex_seq_on_target_coverage" in anchors
    assert "duplex_seq_on_target_duplex_ratio_plot" in anchors
    assert "duplex_seq_gc_metrics" in anchors
    assert "duplex_seq_within_family_stats" in anchors
    assert "duplex_seq_family_size_comparison" in anchors
    assert anchors[-1] == "duplex_seq_frac_singletons_plot"


def test_groups_on_target_rate_raw_and_duplex(tmp_path):
    on_target_csv = tmp_path / "on_target_rates.csv"
    on_target_csv.write_text(
        "\n".join(
            [
                "sample,metric,value",
                "SampleA,efficiency,0.1",
                "SampleA,drop_out_rate,0.2",
                "SampleA,on_target_rate_raw,0.3",
                "SampleA,on_target_rate_duplex,0.4",
            ]
        )
    )

    module = _run_module_on_dir(tmp_path)

    anchors = [str(s.anchor) for s in module.sections]
    assert "duplex_seq_on_target_rate" in anchors
    assert "duplex_seq_on_target_rate_raw_plot" not in anchors
    assert "duplex_seq_on_target_rate_duplex_plot" not in anchors


def test_groups_on_target_coverage_and_plots_ratio(tmp_path):
    on_target_csv = tmp_path / "on_target_coverage.csv"
    on_target_csv.write_text(
        "\n".join(
            [
                "sample,metric,value",
                "SampleA,on_target_coverage_raw,176636.497683199",
                "SampleA,on_target_coverage_duplex,4147.76941198496",
                "SampleA,on_target_duplex_ratio,42.5859010322051",
            ]
        )
    )

    module = _run_module_on_dir(tmp_path)

    anchors = [str(s.anchor) for s in module.sections]
    assert "duplex_seq_on_target_coverage" in anchors
    assert "duplex_seq_on_target_coverage_raw_plot" not in anchors
    assert "duplex_seq_on_target_coverage_duplex_plot" not in anchors
    assert "duplex_seq_on_target_duplex_ratio_plot" in anchors


def test_duplex_errors_module(tmp_path):
    """The error-rate JSON of the duplex-seq pipeline (bin/duplex_errors_summary.py) gives its sections."""
    fixtures_dir = Path(__file__).parent
    shutil.copy(
        fixtures_dir / "synthetic.duplex_errors.json",
        tmp_path / "synthetic.duplex_errors.json",
    )

    multiqc.reset()
    multiqc.parse_logs(str(tmp_path), run_modules=["duplex_errors"], quiet=True)
    assert len(report.modules) == 1
    module = report.modules[0]

    assert module._data["synthetic"]["summary"]["duplex_bases"] == 25459
    anchors = [str(s.anchor) for s in module.sections]
    assert anchors[:2] == ["duplex_errors_family", "duplex_errors_weak_depth"]
    assert "duplex_errors_substitutions" in anchors
    assert "duplex_errors_summary" in anchors


def _run_duplex_errors(data_dir: Path):
    multiqc.reset()
    multiqc.parse_logs(str(data_dir), run_modules=["duplex_errors"], quiet=True)
    return report.modules


def _synthetic():
    return json.loads(
        (Path(__file__).parent / "synthetic.duplex_errors.json").read_text()
    )


def test_duplex_errors_ignores_other_json(tmp_path):
    (tmp_path / "other.json").write_text('{"sample": "x"}')
    assert not _run_duplex_errors(tmp_path)


@pytest.mark.parametrize(
    "content", ["[]", '{"sample": "x"}', '{"summary": {}, "breakdowns": {}}']
)
def test_duplex_errors_skips_malformed_file(tmp_path, content):
    """A file matching the pattern with the wrong layout is skipped without losing the other samples."""
    shutil.copy(
        Path(__file__).parent / "synthetic.duplex_errors.json",
        tmp_path / "synthetic.duplex_errors.json",
    )
    (tmp_path / "bad.duplex_errors.json").write_text(content)

    modules = _run_duplex_errors(tmp_path)

    assert len(modules) == 1
    assert list(modules[0]._data) == ["synthetic"]


def test_duplex_errors_summary_table_interval_columns(tmp_path):
    """The interval is labelled CI (it may be the Poisson one), with the method and block count beside it."""
    shutil.copy(
        Path(__file__).parent / "synthetic.duplex_errors.json",
        tmp_path / "synthetic.duplex_errors.json",
    )

    _run_duplex_errors(tmp_path)

    headers = (
        report.plot_by_id["duplex_errors_summary_table"].datasets[0].header_by_metric
    )
    assert headers["error_rate_lo"].title == "CI low"
    assert headers["error_rate_hi"].title == "CI high"
    assert headers["error_rate_interval"].title == "Interval"
    assert headers["bootstrap_blocks"].title == "Bootstrap blocks"


def test_duplex_errors_tolerates_missing_summary_fields(tmp_path):
    d = _synthetic()
    # error_rate_interval and bootstrap_blocks are missing in files of older pipeline versions
    for k in [
        "error_rate_site_allele",
        "error_rate_lo",
        "error_rate_hi",
        "error_rate_interval",
        "bootstrap_blocks",
    ]:
        del d["summary"][k]
    (tmp_path / "old.duplex_errors.json").write_text(json.dumps(d))

    modules = _run_duplex_errors(tmp_path)

    assert len(modules) == 1
    assert "duplex_errors_summary" in [str(s.anchor) for s in modules[0].sections]


def test_duplex_errors_bin_order_independent_of_first_sample(tmp_path):
    """A bin without a rate in the first sample keeps its place for all samples; 'unknown' is not plotted."""
    a, b = _synthetic(), _synthetic()
    a["sample"], b["sample"] = "a", "b"
    a["breakdowns"]["family"][0].update(mismatches=0, rate=0.0)
    (tmp_path / "a.duplex_errors.json").write_text(json.dumps(a))
    (tmp_path / "b.duplex_errors.json").write_text(json.dumps(b))

    module = _run_duplex_errors(tmp_path)[0]

    expected = [r["bin"] for r in b["breakdowns"]["family"]]
    for line in report.plot_by_id["duplex_errors_family_plot"].datasets[0].lines:
        assert [x for x, _ in line.pairs] == expected
    zero_bin = dict(
        report.plot_by_id["duplex_errors_family_plot"].datasets[0].lines[0].pairs
    )
    assert zero_bin["1-3"] is None
    assert "unknown" not in module._bin_order("frag_end")


def test_duplex_errors_substitution_classes_union(tmp_path):
    a, b = _synthetic(), _synthetic()
    a["sample"], b["sample"] = "a", "b"
    a["substitutions"] = []
    (tmp_path / "a.duplex_errors.json").write_text(json.dumps(a))
    (tmp_path / "b.duplex_errors.json").write_text(json.dumps(b))

    module = _run_duplex_errors(tmp_path)[0]

    assert module._substitution_classes() == [r["bin"] for r in b["substitutions"]]


def test_duplex_seq_comes_before_duplex_errors(tmp_path):
    fixtures_dir = Path(__file__).parent
    shutil.copy(
        fixtures_dir / "NanoMB1Rep1_test_10k.csv", tmp_path / "NanoMB1Rep1_test_10k.csv"
    )
    shutil.copy(
        fixtures_dir / "synthetic.duplex_errors.json",
        tmp_path / "synthetic.duplex_errors.json",
    )

    multiqc.reset()
    multiqc.parse_logs(str(tmp_path), quiet=True)

    assert [m.anchor for m in report.modules] == ["duplex_metrics", "duplex_errors"]


# ---- duplex_recurrence: duplex_recurrence.json of bin/duplex_recurrence.py (one per run) ----


def _recurrence(name="duplex_recurrence.json"):
    return json.loads((Path(__file__).parent / name).read_text())


def _run_duplex_recurrence(data_dir: Path):
    multiqc.reset()
    multiqc.parse_logs(str(data_dir), run_modules=["duplex_recurrence"], quiet=True)
    return report.modules


def test_duplex_recurrence_module(tmp_path):
    """A run of six samples: per-sample sections, the chance plot and the site-allele table."""
    (tmp_path / "duplex_recurrence.json").write_text(json.dumps(_recurrence()))

    modules = _run_duplex_recurrence(tmp_path)

    assert len(modules) == 1
    module = modules[0]
    assert sorted(module._samples) == ["S1", "S2", "S3", "S4", "S5", "S6"]
    anchors = [str(s.anchor) for s in module.sections]
    assert anchors == [
        "duplex_recurrence_by_k",
        "duplex_recurrence_by_sample",
        "duplex_recurrence_chance",
        "duplex_recurrence_site_alleles",
    ]
    # observed over expected: two datasets (by context, by reference base), one line per sample, k in order,
    # and the reference line at 1
    plot = report.plot_by_id["duplex_recurrence_by_k_plot"]
    assert len(plot.datasets) == 2
    for line in plot.datasets[0].lines:
        assert [x for x, _ in line.pairs] == ["1", "2", "3", "4+"]
    assert plot.pconfig.y_lines[0].value == 1
    # m = 1 .. 6, observed and expected
    chance = report.plot_by_id["duplex_recurrence_chance_plot"]
    assert [c.name for c in chance.datasets[0].cats] == [
        "Observed",
        "Expected by chance",
    ]
    # bar plots keep their rows bottom-up: m = 1 is drawn first, at the top
    assert chance.datasets[0].samples[::-1] == [f"m = {m}" for m in range(1, 7)]
    # the site-allele table: at most 50 rows, the statuses of the fixture's planted artefact and variant
    table_rows = (
        report.plot_by_id["duplex_recurrence_site_alleles_table"]
        .datasets[0]
        .all_samples
    )
    assert 0 < len(table_rows) <= 50
    statuses = {
        r["site_allele"]: r["status"] for r in _recurrence()["run"]["top_site_alleles"]
    }
    assert (
        "excluded" in statuses.values() and "possible_real_variant" in statuses.values()
    )


def test_duplex_recurrence_general_stats(tmp_path):
    (tmp_path / "duplex_recurrence.json").write_text(json.dumps(_recurrence()))

    _run_duplex_recurrence(tmp_path)

    columns = set(report.general_stats_headers["duplex_recurrence"])
    assert columns == {
        "observed_over_expected_k2",
        "share_recurrent",
        "error_rate_after_exclusion",
    }
    assert report.general_stats_headers["duplex_recurrence"][
        "error_rate_after_exclusion"
    ]["hidden"]


def test_duplex_recurrence_one_sample(tmp_path):
    """Without the run-level part only the per-sample sections and a note are shown."""
    (tmp_path / "duplex_recurrence.json").write_text(
        json.dumps(_recurrence("duplex_recurrence_one_sample.json"))
    )

    module = _run_duplex_recurrence(tmp_path)[0]

    anchors = [str(s.anchor) for s in module.sections]
    assert anchors == [
        "duplex_recurrence_by_k",
        "duplex_recurrence_by_sample",
        "duplex_recurrence_run_skipped",
    ]
    assert "one sample" in module.sections[-1].description
    assert "duplex_recurrence_chance_plot" not in report.plot_by_id


def test_duplex_recurrence_ratios_on_a_log_axis(tmp_path):
    """Ratios of 0 or missing (no expectation) are gaps, not points, on the log axis."""
    d = _recurrence()
    rows = d["samples"]["S1"]["by_k"]
    rows[2]["ratio_context"] = 0
    rows[3]["ratio_context"] = None
    (tmp_path / "duplex_recurrence.json").write_text(json.dumps(d))

    _run_duplex_recurrence(tmp_path)

    lines = report.plot_by_id["duplex_recurrence_by_k_plot"].datasets[0].lines
    s1 = dict(next(line for line in lines if line.name == "S1").pairs)
    assert s1["3"] is None and s1["4+"] is None and s1["1"] > 0


def test_duplex_recurrence_ignores_other_json(tmp_path):
    (tmp_path / "duplex_recurrence.json").write_text(
        '{"tool": "something_else", "samples": {}}'
    )
    (tmp_path / "other.json").write_text(json.dumps(_recurrence()))
    assert not _run_duplex_recurrence(tmp_path)


def test_duplex_recurrence_skips_malformed_file(tmp_path):
    (tmp_path / "duplex_recurrence.json").write_text("[]")
    assert not _run_duplex_recurrence(tmp_path)


def test_duplex_recurrence_comes_after_duplex_errors(tmp_path):
    fixtures_dir = Path(__file__).parent
    shutil.copy(
        fixtures_dir / "NanoMB1Rep1_test_10k.csv", tmp_path / "NanoMB1Rep1_test_10k.csv"
    )
    shutil.copy(
        fixtures_dir / "synthetic.duplex_errors.json",
        tmp_path / "synthetic.duplex_errors.json",
    )
    (tmp_path / "duplex_recurrence.json").write_text(json.dumps(_recurrence()))

    multiqc.reset()
    multiqc.parse_logs(str(tmp_path), quiet=True)

    assert [m.anchor for m in report.modules] == [
        "duplex_metrics",
        "duplex_errors",
        "duplex_recurrence",
    ]
