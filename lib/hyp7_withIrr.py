#!/usr/bin/env python3
"""
Hypothesis 7 - rain through the irrigation file (withIrr sources).

Question: does giving CATHY the rain through the irrigation file and only ETp in ATMBC change the
reported ETa, i.e. can the ETa patch be dropped? 'net_forcing' is the current setup (rain - ETp in
ATMBC), 'withIrr_rain' uses the unmodified CATHY_src_WithIrrigation sources. Needs the pyCATHY branch
feat/withIrr-on-main. Variants: hypotheses.toml [hyp7_withIrr].

Every run of the hypothesis lives in ONE folder, <out_root>/hyp7_withIrr/ (prj/, simulation_log.csv,
manifest.json, metrics.csv, figures/). Validation vs the EO energy-balance ETa (NetCDF) is part of
the hypothesis: see analysis_eta_vs_eb.validate_against_eb and hyp_common.validate_variants.

    python hyp7_withIrr.py --dry-run                 # list the runs + variant matrix figure, run nothing
    python hyp7_withIrr.py                           # run, validate vs EO-EB, plot
    python hyp7_withIrr.py --only <variant> --force  # rerun one variant
    python hyp7_withIrr.py --no-run                  # validate / plot runs that already exist
    python hyp7_withIrr.py --extra --end-year 2018   # shorten every run
"""
import sys

from hyp_common import hypothesis_main, hypothesis_run

HYPOTHESIS = "hyp7_withIrr"


def run(args) -> int:
    """Called by run_all_hypotheses.py with the parsed common options."""
    return hypothesis_run(HYPOTHESIS, args)


if __name__ == "__main__":
    sys.exit(hypothesis_main(HYPOTHESIS))
