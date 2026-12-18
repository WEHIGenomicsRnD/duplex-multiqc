"""
MultiQC module for the recurrence of duplex errors of the duplex-seq pipeline: the duplex_recurrence.json file
of bin/duplex_recurrence.py (one per run, with every sample in it).

Per sample: observed against expected site-alleles with k or more supporting molecules under independent
errors. Per run (two or more samples): the site-alleles in exactly m samples against chance, and the site-alleles
with the smallest recurrence p-values with their excludelist status.
"""

import json
import logging
import math
import os

from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.plots import bargraph, linegraph, table

log = logging.getLogger(__name__)

_K_LABELS = ["1", "2", "3", "4+"]
_STATUS_COLOURS = {"excluded": "#d9534f", "possible_real_variant": "#f0ad4e"}
_CONSERVATIVE = (
    "The expectations assume independent errors at each sample's rates; the rates include the recurrent errors "
    "themselves, so the expectations are conservative and any excess over them is, if anything, understated."
)


def _finite(v):
    return v is not None and isinstance(v, (int, float)) and math.isfinite(v)


def _positive(v):
    """A value for a log axis: None unless finite and above 0."""
    return v if _finite(v) and v > 0 else None


def _is_list_of_dicts(v):
    return isinstance(v, list) and all(isinstance(r, dict) for r in v)


def _is_recurrence_json(d):
    run = d.get("run") if isinstance(d, dict) else None
    return (
        isinstance(d, dict)
        and d.get("tool") == "duplex_recurrence"
        and isinstance(d.get("samples"), dict)
        and all(
            isinstance(s, dict) and _is_list_of_dicts(s.get("by_k"))
            for s in d["samples"].values()
        )
        # the run-level lists may be null or missing (drawn empty), but not hold anything other than rows
        and (
            run is None
            or isinstance(run, dict)
            and all(
                _is_list_of_dicts(run.get(k) or [])
                for k in ("chance", "top_site_alleles")
            )
        )
    )


class MultiqcModule(BaseMultiqcModule):
    def __init__(self):
        super().__init__(
            name="Duplex Error Recurrence",
            anchor="duplex_recurrence",
            info="How strongly duplex errors repeat at the same positions, within each sample and across the "
            "samples of the run, against what independent errors would give, and the excludelist of the "
            "positions whose recurrence beats chance.",
        )

        # underscore-prefixed: MultiQC deletes public child attributes after the module runs
        self._samples = {}
        self._run = None
        self._run_skipped = None
        run_file = None
        n_files = 0
        for f in self.find_log_files("duplex_recurrence"):
            path = os.path.join(f["root"], f["fn"])
            try:
                d = json.loads(f["f"])
            except ValueError as e:
                log.error(f"[duplex_recurrence] Failed to read {f['fn']}: {e}")
                continue
            if not _is_recurrence_json(d):
                log.warning(
                    f"[duplex_recurrence] Skipping {f['fn']}: not a duplex_recurrence.py JSON"
                )
                continue
            n_files += 1
            for name, s in d["samples"].items():
                sample = self.clean_s_name(name, f)
                if sample in self._samples:
                    # likely two runs with the same sample names: their results would mix without notice
                    log.warning(
                        f"[duplex_recurrence] Sample {sample} is in more than one file, using the one in {path}"
                    )
                self._samples[sample] = s
                self.add_data_source(f, sample)
            # the run-level part belongs to one run: with several files, the last one that has it is shown
            # (or the first file's reason for skipping it, if none has it)
            if n_files == 1 or d.get("run") is not None:
                self._run = d.get("run")
                self._run_skipped = d.get("run_skipped")
                run_file = path
        if n_files > 1:
            log.warning(
                f"[duplex_recurrence] {n_files} duplex_recurrence.json files: the per-sample results are merged, "
                f"but the recurrence across samples is shown for one run only, from {run_file}"
            )

        self._samples = self.ignore_samples(self._samples)
        if not self._samples:
            raise ModuleNoSamplesFound
        log.info(f"[duplex_recurrence] Found {len(self._samples)} samples")

        summaries = {
            s: {k: v for k, v in d.items() if k != "by_k"}
            for s, d in self._samples.items()
        }
        self.write_data_file(summaries, "duplex_recurrence")
        self._general_stats(summaries)

        self.add_section(
            name="Observed over expected by support",
            anchor="duplex_recurrence_by_k",
            description="Site-alleles (a position and one wrong base) with k or more supporting molecules in a sample, "
            "over the number expected if errors fell independently across positions (a ratio of 1, the dashed "
            "line). The expectation uses one rate per trinucleotide context and alt; switch to one rate per "
            "reference base and alt to see how much of the excess context explains. Clustered errors give a ratio "
            "below 1 at k = 1 and above 1 from k = 2. " + _CONSERVATIVE,
            plot=self._ratio_plot(),
        )
        self.add_section(
            name="Observed and expected by sample",
            anchor="duplex_recurrence_by_sample",
            description="Observed over expected (by context) at each k, with its exact Poisson interval on the observed "
            "count, conditional on the expectation. The rate after exclusion leaves out the excludelisted positions; "
            "as the same data chose them, it is a sensitivity estimate, biased low, not the headline rate.",
            plot=self._sample_table(),
        )

        if self._run is None:
            reason = self._run_skipped or "no run-level results"
            self.add_section(
                name="Recurrence across samples",
                anchor="duplex_recurrence_run_skipped",
                description=f"Recurrence across samples was not computed: {reason}.",
            )
            return

        run = self._run
        self.add_section(
            name="Recurrence across samples",
            anchor="duplex_recurrence_chance",
            description=f"Site-alleles with errors in exactly m samples, observed and expected by chance (independent errors "
            f"at each sample's rate and depth, summed over the {_fmt_count(run.get('tested'))} site-alleles tested). "
            + _CONSERVATIVE,
            plot=self._chance_plot(run),
        )
        self.add_section(
            name="Most recurrent site-alleles",
            anchor="duplex_recurrence_site_alleles",
            description=f"The site-alleles with the smallest recurrence p-values. Excluded: recurrent in enough excludelist "
            f"source samples, beyond chance (p-value over the sources below {_fmt_p(run.get('p_value_cut'))}) and at a "
            "low alt fraction in every carrier; their positions are in excludelist.bed "
            f"({_fmt_count(run.get('excluded_positions'))} positions). Possible real variant: recurrent, but at a high "
            f"alt fraction or flagged germline ({_fmt_count(run.get('possible_real_variants'))}). Use the excludelist with "
            "--error_excludelist_bed on later runs with the same panel and chemistry.",
            plot=self._site_allele_table(run),
        )

    def _general_stats(self, summaries):
        self.general_stats_addcols(
            {
                s: {
                    "observed_over_expected_k2": v.get("observed_over_expected_k2"),
                    "share_recurrent": v.get("share_recurrent"),
                    "error_rate_after_exclusion": v.get("error_rate_after_exclusion"),
                }
                for s, v in summaries.items()
            },
            headers={
                "observed_over_expected_k2": {
                    "title": "Obs/exp k≥2",
                    "description": "Site-alleles with 2 or more supporting molecules over the number expected under "
                    "independent errors (by trinucleotide context)",
                    "format": "{:.2f}",
                    "scale": "OrRd",
                },
                "share_recurrent": {
                    "title": "Recurrent errors",
                    "description": "Share of the sample's alt molecules at site-alleles with 2 or more molecules",
                    "format": "{:.1%}",
                    "min": 0,
                    "max": 1,
                    "scale": "OrRd",
                },
                "error_rate_after_exclusion": {
                    "title": "Error rate (excl.)",
                    "description": "Error rate without the excludelisted positions: a sensitivity estimate, biased low, "
                    "as the same data chose the positions",
                    "format": "{:.2e}",
                    "scale": "OrRd",
                    "hidden": True,
                },
            },
        )

    def _ratio_plot(self):
        datasets = []
        for kind in ("context", "ref"):
            data = {}
            for s, d in self._samples.items():
                rows = {str(r.get("k")): r for r in d["by_k"]}
                # every sample gets every k (None for a gap), so the category order is the same for all
                data[s] = {
                    k: _positive(rows.get(k, {}).get(f"ratio_{kind}"))
                    for k in _K_LABELS
                }
            datasets.append(data)
        return linegraph.plot(
            datasets,
            pconfig={
                "id": "duplex_recurrence_by_k_plot",
                "title": "Duplex error recurrence: observed over expected",
                "xlab": "Supporting molecules (k or more)",
                "ylab": "Observed / expected",
                "categories": True,
                "ylog": True,
                "style": "lines+markers",
                "tt_decimals": 3,
                "data_labels": [
                    {"name": "By trinucleotide context", "ylab": "Observed / expected"},
                    {"name": "By reference base", "ylab": "Observed / expected"},
                ],
                "y_lines": [
                    {
                        "value": 1,
                        "color": "#999999",
                        "dash": "dash",
                        "width": 1,
                        "label": "independence",
                    }
                ],
            },
        )

    def _sample_table(self):
        headers = {}
        rows = {}
        for s, d in self._samples.items():
            by_k = {str(r.get("k")): r for r in d["by_k"]}
            row = {}
            for k in _K_LABELS:
                r = by_k.get(k, {})
                row[f"observed_{k}"] = r.get("observed")
                row[f"expected_{k}"] = r.get("expected_context")
                row[f"ratio_{k}"] = r.get("ratio_context")
                lo, hi = r.get("ratio_context_lo"), r.get("ratio_context_hi")
                row[f"ci_{k}"] = (
                    f"{_fmt(lo)}–{_fmt(hi)}" if _finite(lo) or _finite(hi) else None
                )
            for key in (
                "error_rate",
                "error_rate_after_exclusion",
                "share_recurrent",
                "alt_molecules",
                "site_alleles",
            ):
                row[key] = d.get(key)
            # not yes/no: MultiQC's default table rules would badge "no" red, as a failed check
            row["excludelist_source"] = "source" if d.get("excludelist_source") else "–"
            rows[s] = row
        for k in _K_LABELS:
            headers[f"observed_{k}"] = {
                "title": f"Obs k≥{k.rstrip('+')}",
                "format": "{:,.0f}",
                "scale": False,
            }
            headers[f"expected_{k}"] = {
                "title": f"Exp k≥{k.rstrip('+')}",
                "format": "{:,.1f}",
                "scale": False,
            }
            headers[f"ratio_{k}"] = {
                "title": f"Obs/exp k≥{k.rstrip('+')}",
                "format": "{:.2f}",
                "scale": "OrRd",
            }
            headers[f"ci_{k}"] = {"title": f"CI k≥{k.rstrip('+')}", "scale": False}
        headers["error_rate"] = {
            "title": "Error rate",
            "format": "{:.2e}",
            "scale": False,
        }
        headers["error_rate_after_exclusion"] = {
            "title": "Error rate (excl.)",
            "format": "{:.2e}",
            "scale": False,
        }
        headers["share_recurrent"] = {
            "title": "Recurrent errors",
            "format": "{:.1%}",
            "scale": False,
        }
        headers["alt_molecules"] = {
            "title": "Alt molecules",
            "format": "{:,.0f}",
            "scale": False,
        }
        headers["site_alleles"] = {
            "title": "Site-alleles",
            "format": "{:,.0f}",
            "scale": False,
        }
        headers["excludelist_source"] = {
            "title": "Excludelist source",
            "description": "Whether the sample's errors were used to choose the excludelisted positions",
            "scale": False,
        }
        return table.plot(
            rows,
            headers,
            pconfig={
                "id": "duplex_recurrence_by_sample_table",
                "title": "Duplex error recurrence by sample",
            },
        )

    def _chance_plot(self, run):
        data = {}
        for c in run.get("chance") or []:
            if c.get("m") is None:
                continue
            data[f"m = {c['m']}"] = {
                "observed": c.get("observed"),
                "expected": c.get("expected"),
            }
        return bargraph.plot(
            data,
            {
                "observed": {"name": "Observed", "color": "#d9534f"},
                "expected": {"name": "Expected by chance", "color": "#5bc0de"},
            },
            pconfig={
                "id": "duplex_recurrence_chance_plot",
                "title": "Duplex error recurrence: site-alleles by number of samples",
                "ylab": "Site-alleles",
                "cpswitch": False,
                "stacking": "group",
                "logswitch": True,
                "sort_samples": False,
                "tt_decimals": 1,
            },
        )

    def _site_allele_table(self, run):
        rows = {}
        for r in run.get("top_site_alleles") or []:
            name = (
                r.get("site_allele")
                or f"{r.get('contig')}:{r.get('pos')} {r.get('ref')}>{r.get('alt')}"
            )
            rows[name] = {
                "m": r.get("m"),
                "m_sources": r.get("m_sources"),
                "p_value": r.get("p_value"),
                "p_value_sources": r.get("p_value_sources"),
                "pooled_alt_fraction": r.get("pooled_alt_fraction"),
                "max_alt_fraction": r.get("max_alt_fraction"),
                "median_family": r.get("median_family"),
                "single_read_strand_share": r.get("single_read_strand_share"),
                "status": r.get("status"),
            }
        headers = {
            "m": {
                "title": "Samples",
                "description": "Samples with the error (m)",
                "format": "{:,.0f}",
                "scale": False,
            },
            "m_sources": {
                "title": "Source samples",
                "format": "{:,.0f}",
                "scale": False,
            },
            "p_value": {
                "title": "p-value",
                "description": "P(m or more samples by chance), all samples",
                "format": "{:.2e}",
                "scale": False,
            },
            "p_value_sources": {
                "title": "p-value (sources)",
                "description": "The same over the excludelist source samples",
                "format": "{:.2e}",
                "scale": False,
            },
            "pooled_alt_fraction": {
                "title": "Pooled alt fraction",
                "format": "{:.2e}",
                "scale": False,
            },
            "max_alt_fraction": {
                "title": "Max alt fraction",
                "description": "Largest alt fraction in a carrier sample",
                "format": "{:.2e}",
                "scale": False,
            },
            "median_family": {
                "title": "Median family size",
                "format": "{:.1f}",
                "scale": False,
            },
            "single_read_strand_share": {
                "title": "Single-read strand",
                "description": "Share of the alt molecules whose weaker strand has at most one read at the base",
                "format": "{:.0%}",
                "scale": False,
            },
            "status": {
                "title": "Status",
                "scale": False,
                "cond_formatting_rules": {s: [{"s_eq": s}] for s in _STATUS_COLOURS},
                "cond_formatting_colours": [{s: c} for s, c in _STATUS_COLOURS.items()],
            },
        }
        return table.plot(
            rows,
            headers,
            pconfig={
                "id": "duplex_recurrence_site_alleles_table",
                "title": "Most recurrent duplex error site-alleles",
                "col1_header": "Site-allele",
                "sort_rows": False,
            },
        )


def _fmt(v):
    return f"{v:.2f}" if _finite(v) else "NA"


def _fmt_p(v):
    return f"{v:.2e}" if _finite(v) else "NA"


def _fmt_count(v):
    return f"{v:,.0f}" if _finite(v) else "NA"
