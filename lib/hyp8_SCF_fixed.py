#!/usr/bin/env python3
"""
Hypothesis 8 - fixed float SCF (CATHY_SCF_LAI sources).

Question: how do ETa and its evaporation / transpiration split change with SCF, and do the runs stay
stable for 0 < SCF < 1? SCF 0 and 1 are the controls on the same sources. Grid: hypotheses.toml
[hyp8_SCF_fixed].

Every run of the hypothesis lives in ONE folder, <out_root>/hyp8_SCF_fixed/ (prj/, simulation_log.csv,
manifest.json, metrics.csv, figures/). Validation vs the EO energy-balance ETa (NetCDF) is part of
the hypothesis: see analysis_eta_vs_eb.validate_against_eb and hyp_common.validate_variants.

    python hyp8_SCF_fixed.py --dry-run                 # list the runs + variant matrix figure, run nothing
    python hyp8_SCF_fixed.py                           # run, validate vs EO-EB, plot
    python hyp8_SCF_fixed.py --only <variant> --force  # rerun one variant
    python hyp8_SCF_fixed.py --no-run                  # validate / plot runs that already exist
    python hyp8_SCF_fixed.py --extra --end-year 2018   # shorten every run
"""
import sys

from hyp_common import hypothesis_main, hypothesis_run

HYPOTHESIS = "hyp8_SCF_fixed"


def run(args) -> int:
    """Called by run_all_hypotheses.py with the parsed common options."""
    return hypothesis_run(HYPOTHESIS, args)


if __name__ == "__main__":
    sys.exit(hypothesis_main(HYPOTHESIS))
