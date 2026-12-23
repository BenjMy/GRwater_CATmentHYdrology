#!/usr/bin/env python3
"""
Hypothesis 10 - water below the roots, and dry/wet ETp by season.

Question: which source of water below the 3 m soil (water table at or below the base, or an inflow that
changes at the fire) brings the summer ETa close to the satellite ETa? The deep water is an assumption
tuned to that ETa, not a measurement. Variants: hypotheses.toml [hyp10_deep_water].

Every run of the hypothesis lives in ONE folder, <out_root>/hyp10_deep_water/ (prj/, simulation_log.csv,
manifest.json, metrics.csv, figures/). Validation vs the EO energy-balance ETa (NetCDF) is part of
the hypothesis: see analysis_eta_vs_eb.validate_against_eb and hyp_common.validate_variants.

    python hyp10_deep_water.py --dry-run                 # list the runs + variant matrix figure, run nothing
    python hyp10_deep_water.py                           # run, validate vs EO-EB, plot
    python hyp10_deep_water.py --only <variant> --force  # rerun one variant
    python hyp10_deep_water.py --no-run                  # validate / plot runs that already exist
    python hyp10_deep_water.py --extra --end-year 2018   # shorten every run
"""
import sys

from hyp_common import hypothesis_main, hypothesis_run

HYPOTHESIS = "hyp10_deep_water"


def run(args) -> int:
    """Called by run_all_hypotheses.py with the parsed common options."""
    return hypothesis_run(HYPOTHESIS, args)


if __name__ == "__main__":
    sys.exit(hypothesis_main(HYPOTHESIS))
