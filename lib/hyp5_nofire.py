#!/usr/bin/env python3
"""
Hypothesis 5 - burned vs "same hillslope, no fire".

Question: how much does the fire change ETa, soil moisture, recharge and runoff, and how fast do they
recover? The control run uses the burned plot's mesh and forcing with a no-fire LAI (pre-fire monthly
climatology from the fire date on, --lai-scenario nofire); recovery metrics compare 'burned' with
'nofire' ([hyp5_nofire.validation] control_variant). Variants: hypotheses.toml [hyp5_nofire].

Every run of the hypothesis lives in ONE folder, <out_root>/hyp5_nofire/ (prj/, simulation_log.csv,
manifest.json, metrics.csv, figures/). Validation vs the EO energy-balance ETa (NetCDF) is part of
the hypothesis: see analysis_eta_vs_eb.validate_against_eb and hyp_common.validate_variants.

    python hyp5_nofire.py --dry-run                 # list the runs + variant matrix figure, run nothing
    python hyp5_nofire.py                           # run, validate vs EO-EB, plot
    python hyp5_nofire.py --only <variant> --force  # rerun one variant
    python hyp5_nofire.py --no-run                  # validate / plot runs that already exist
    python hyp5_nofire.py --extra --end-year 2018   # shorten every run
"""
import sys

from hyp_common import hypothesis_main, hypothesis_run

HYPOTHESIS = "hyp5_nofire"


def run(args) -> int:
    """Called by run_all_hypotheses.py with the parsed common options."""
    return hypothesis_run(HYPOTHESIS, args)


if __name__ == "__main__":
    sys.exit(hypothesis_main(HYPOTHESIS))
