#!/usr/bin/env python3
"""
Hypothesis 6 - post-fire Ks models (the synthetic Ks/LAI study on Agramon).

Question: does a fire-affected Ks (top layer) change ETa, soil moisture, recharge and runoff after
the fire, and does it matter how Ks recovers (with the observed LAI, with time since the fire, or a
static burn-severity step)? Same set as lib/synthetic_LAI_Ks/scenario.py, on the real catchment, each
mode in 1 and 2 layers against a constant-Ks control. Spin-up from [common]. Variants:
hypotheses.toml [hyp6_ks_fire].

Every run of the hypothesis lives in ONE folder, <out_root>/hyp6_ks_fire/ (prj/, simulation_log.csv,
manifest.json, metrics.csv, figures/). Validation vs the EO energy-balance ETa (NetCDF) is part of
the hypothesis: see analysis_eta_vs_eb.validate_against_eb and hyp_common.validate_variants.

    python hyp6_ks_fire.py --dry-run                 # list the runs + variant matrix figure, run nothing
    python hyp6_ks_fire.py                           # run, validate vs EO-EB, plot
    python hyp6_ks_fire.py --only <variant> --force  # rerun one variant
    python hyp6_ks_fire.py --no-run                  # validate / plot runs that already exist
    python hyp6_ks_fire.py --extra --end-year 2018   # shorten every run
"""
import sys

from hyp_common import hypothesis_main, hypothesis_run

HYPOTHESIS = "hyp6_ks_fire"


def run(args) -> int:
    """Called by run_all_hypotheses.py with the parsed common options."""
    return hypothesis_run(HYPOTHESIS, args)


if __name__ == "__main__":
    sys.exit(hypothesis_main(HYPOTHESIS))
