"""
MultiQC module for the per-base duplex error rate of the duplex-seq pipeline: the
<sample>.duplex_errors.json files of bin/duplex_errors_summary.py (one per sample).
"""

import json
import logging

from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.plots import bargraph, linegraph, table

log = logging.getLogger(__name__)

# breakdowns plotted as rate per bin, in this order: family size and weaker-strand depth show the
# thin-support effect behind the --min_reads trade-off, so they come first
_LINE_PLOTS = [
    ("family", "Family size", "Family size (cD)"),
    (
        "weak_depth",
        "Weaker-strand depth",
        "Depth of the weaker strand at the base (min of ad, bd)",
    ),
    ("cycle", "Read cycle", "Position in the consensus read from its 5' end"),
    (
        "frag_end",
        "Distance from fragment end",
        "Bases to the nearer end of the fragment",
    ),
]

# top-level keys a file needs to be plotted; a file without them is skipped, not fatal to the module
_REQUIRED_KEYS = ["summary", "breakdowns", "substitutions"]
# summary fields the general stats table is built from
# bins of a breakdown that are not positions along its axis, so left out of its line plot
_NON_POSITION_BINS = {"unknown"}

# summary fields that should be 0; a sample with more is highlighted in the table
_CHECKS = ["overlap_bases", "low_quality_bases", "spot_check_disagreements"]


def _rate_format(value):
    return f"{value:.2e}" if value is not None else "NA"


class MultiqcModule(BaseMultiqcModule):
    def __init__(self):
        super().__init__(
            name="Duplex Error Rate",
            anchor="duplex_errors",
            info="Per-base duplex error rate over the negative space (positions asserted to be reference): "
            "mismatching duplex consensus bases over all duplex consensus bases.",
        )

        # underscore-prefixed: MultiQC deletes public child attributes after the module runs
        self._data = {}
        for f in self.find_log_files("duplex_errors"):
            try:
                d = json.loads(f["f"])
            except ValueError as e:
                log.error(f"[duplex_errors] Failed to read {f['fn']}: {e}")
                continue
            if not isinstance(d, dict) or any(
                not isinstance(d.get(k), (dict, list)) for k in _REQUIRED_KEYS
            ):
                log.warning(
                    f"[duplex_errors] Skipping {f['fn']}: not a duplex_errors_summary.py JSON"
                )
                continue
            sample = self.clean_s_name(d.get("sample") or f["s_name"], f)
            if sample in self._data:
                log.debug(
                    f"[duplex_errors] Duplicate sample name found, overwriting: {sample}"
                )
            self._data[sample] = d
            self.add_data_source(f, sample)

        self._data = self.ignore_samples(self._data)
        if not self._data:
            raise ModuleNoSamplesFound
        log.info(f"[duplex_errors] Found {len(self._data)} samples")

        summaries = {s: d["summary"] for s, d in self._data.items()}
        self.write_data_file(summaries, "duplex_errors")

        self.general_stats_addcols(
            {
                s: {
                    "error_rate": v.get("error_rate"),
                    "error_rate_ci": f"{_rate_format(v.get('error_rate_lo'))}–{_rate_format(v.get('error_rate_hi'))}",
                    "error_rate_site_allele": v.get("error_rate_site_allele"),
                    "duplex_bases": v.get("duplex_bases"),
                }
                for s, v in summaries.items()
            },
            headers={
                "error_rate": {
                    "title": "Error rate",
                    "description": "Mismatching duplex bases per duplex base in the negative space",
                    "format": "{:.2e}",
                    "scale": "OrRd",
                },
                "error_rate_ci": {
                    "title": "Error rate CI",
                    "description": "Interval of the error rate: the block bootstrap (resampling 1 kb negative-space blocks) "
                    "widened to at least the Poisson interval, or the Poisson interval for a negative space too small to "
                    "bootstrap (the Interval column of the summary table says which)",
                    "scale": False,
                },
                "error_rate_site_allele": {
                    "title": "Error rate (site-allele)",
                    "description": "Error rate counting each mismatching position and alt base once",
                    "format": "{:.2e}",
                    "scale": "OrRd",
                    "hidden": True,
                },
                "duplex_bases": {
                    "title": "Duplex bases",
                    "description": "Duplex consensus bases counted in the negative space",
                    "format": "{:,.0f}",
                    "scale": "Greens",
                    "hidden": True,
                },
            },
        )

        for key, name, xlab in _LINE_PLOTS:
            plot = self._rate_plot(key, name, xlab)
            if plot is not None:
                self.add_section(
                    name=f"Error rate by {name.lower()}",
                    anchor=f"duplex_errors_{key}",
                    description=f"Duplex error rate per bin of {name.lower()} (bins with no bases or no mismatches are left out, "
                    "as the axis is logarithmic).",
                    plot=plot,
                )

        self.add_section(
            name="Substitution classes",
            anchor="duplex_errors_substitutions",
            description="Error rate of the 12 substitution classes on the reference strand (C>T is kept apart "
            "from G>A, as fgbio's a/b strand labels carry no genomic strand).",
            plot=bargraph.plot(
                {
                    s: {
                        r["bin"]: r["rate"]
                        for r in d["substitutions"]
                        if r.get("rate") is not None
                    }
                    for s, d in self._data.items()
                },
                self._substitution_classes(),
                pconfig={
                    "id": "duplex_errors_substitutions_plot",
                    "title": "Duplex error rate: substitution classes",
                    "ylab": "Error rate",
                    "cpswitch": False,
                    "stacking": "group",
                    "tt_decimals": 9,
                },
            ),
        )

        self.add_section(
            name="Summary",
            anchor="duplex_errors_summary",
            description="Error rates with their intervals and the checks of the scan. The CI is the block-bootstrap "
            "interval, never narrower than the Poisson one, or the Poisson interval when the negative space has too "
            "few 1 kb blocks to bootstrap (Interval). Mate-overlap bases, low-quality bases and spot-check "
            "disagreements should all be 0 and are highlighted otherwise.",
            plot=self._summary_table(summaries),
        )

    def _substitution_classes(self):
        """Substitution classes over all samples, in the order they first appear."""
        classes = {}
        for d in self._data.values():
            for r in d["substitutions"]:
                classes.setdefault(r["bin"], None)
        return list(classes)

    def _bin_order(self, key):
        """Position bins of a breakdown over all samples, in the order they first appear."""
        order = {}
        for d in self._data.values():
            for r in d["breakdowns"].get(key, []):
                if r["bin"] not in _NON_POSITION_BINS:
                    order.setdefault(r["bin"], None)
        return list(order)

    def _rate_plot(self, key, name, xlab):
        order = self._bin_order(key)
        data = {}
        for s, d in self._data.items():
            rows = d["breakdowns"].get(key, [])
            points = {
                r["bin"]: r["rate"]
                for r in rows
                if r["bin"] not in _NON_POSITION_BINS
                and r.get("bases")
                and r.get("rate")
            }
            if points:
                # every sample gets every bin, None for a gap: MultiQC takes the x-axis order from the
                # first sample, so a bin it lacks would move to the end for all the others
                data[s] = {b: points.get(b) for b in order}
        if not data:
            return None
        return linegraph.plot(
            data,
            pconfig={
                "id": f"duplex_errors_{key}_plot",
                "title": f"Duplex error rate by {name.lower()}",
                "xlab": xlab,
                "ylab": "Error rate",
                "categories": True,
                "ylog": True,
                "style": "lines+markers",
                "tt_decimals": 9,
            },
        )

    def _summary_table(self, summaries):
        fields = {
            "duplex_bases": ("Duplex bases", "{:,.0f}"),
            "mismatches": ("Mismatches", "{:,.0f}"),
            "error_rate": ("Error rate", "{:.2e}"),
            "error_rate_lo": ("CI low", "{:.2e}"),
            "error_rate_hi": ("CI high", "{:.2e}"),
            # bootstrap or poisson, and the blocks that had bases (missing in files of older pipeline versions)
            "error_rate_interval": ("Interval", None),
            "bootstrap_blocks": ("Bootstrap blocks", "{:,.0f}"),
            "error_rate_poisson_lo": ("Poisson low", "{:.2e}"),
            "error_rate_poisson_hi": ("Poisson high", "{:.2e}"),
            "error_rate_site_allele": ("Site-allele rate", "{:.2e}"),
            "germline_positions": ("Germline positions", "{:,.0f}"),
            "excludelist_bases": ("Excluded bases", "{:,.0f}"),
            "insertions": ("Insertions", "{:,.0f}"),
            "deletions": ("Deletions", "{:,.0f}"),
            "overlap_bases": ("Mate-overlap bases", "{:,.0f}"),
            "low_quality_bases": ("Low-quality bases", "{:,.0f}"),
            "spot_check_disagreements": ("Spot-check disagreements", "{:,.0f}"),
        }
        headers = {}
        for k, (title, fmt) in fields.items():
            headers[k] = {"title": title, "scale": False}
            if fmt:
                headers[k]["format"] = fmt
            if k in _CHECKS:
                headers[k]["cond_formatting_rules"] = {"fail": [{"gt": 0}]}
                headers[k]["cond_formatting_colours"] = [{"fail": "#d9534f"}]
        rows = {s: {k: v.get(k) for k in fields} for s, v in summaries.items()}
        return table.plot(
            rows,
            headers,
            pconfig={"id": "duplex_errors_summary_table", "title": "Duplex error rate"},
        )
