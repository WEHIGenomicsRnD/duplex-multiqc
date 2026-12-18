#!/usr/bin/env python
"""
This file defines hooks and utility functions for the MultiQC plugin.
"""

import logging
import importlib.metadata
from multiqc import config, report

log = logging.getLogger("multiqc")

# report order of the plugin's modules: duplex sequencing metrics, the error rate, then its recurrence
MODULE_ORDER = ["duplex_seq", "duplex_errors", "duplex_recurrence"]


def execute():
    """
    Code to execute after the config files have been parsed.
    """
    log.info("Running execute() from duplex_multiqc plugin")

    version = importlib.metadata.version("duplex_multiqc")
    log.info("Running MultiQC Plugin v{}".format(version))

    search_patterns = {
        "duplex_seq": [
            {
                "fn": "*.csv",
                "contents_re": "(?i)^sample,metric,value",
                "num_lines": 1,
            },
            {
                "fn": "*.tsv",
                "contents_re": "(?i)^sample\\tmetric\\tvalue",
                "num_lines": 1,
            },
        ],
        # per-base duplex error rate (bin/duplex_errors_summary.py of the duplex-seq pipeline)
        "duplex_errors": {"fn": "*.duplex_errors.json"},
        # recurrence of the duplex errors within and across samples (bin/duplex_recurrence.py, one file per run)
        "duplex_recurrence": {"fn": "duplex_recurrence.json"},
    }

    for pattern_name, pattern in search_patterns.items():
        if pattern_name not in config.sp:
            config.update_dict(config.sp, {pattern_name: pattern})
            log.debug("Added {} to the search patterns".format(pattern_name))
        else:
            log.debug(
                "Not adding {} to the search patterns as it is already set".format(
                    pattern_name
                )
            )

    # Modules missing from module_order run in entry point order, which is alphabetical
    # (duplex_errors first). This hook runs after the config is loaded, so set report.module_order
    # directly, unless the user's config already places either module.
    placed = {list(m)[0] for m in report.module_order + report.top_modules}
    if not placed.intersection(MODULE_ORDER):
        report.module_order[:0] = [{m: {}} for m in MODULE_ORDER]
