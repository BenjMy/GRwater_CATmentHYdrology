#!/usr/bin/env python3
"""
Hypothesis 9 - SCF recalculated from LAI each month (CATHY_SCF_LAI sources).

Question: does a cover fraction that follows the canopy, SCF = 1 - exp(-k LAI), improve ETa, and how
much does the loss of cover after the fire change it (no-fire LAI control)? Variants: hypotheses.toml
[hyp9_SCF_lai].

Every run of the hypothesis lives in ONE folder, <out_root>/hyp9_SCF_lai/ (prj/, simulation_log.csv,
manifest.json, metrics.csv, figures/). Validation vs the EO energy-balance ETa (NetCDF) is part of
the hypothesis: see analysis_eta_vs_eb.validate_against_eb and hyp_common.validate_variants.

    python hyp9_SCF_lai.py --dry-run                 # list the runs + variant matrix figure, run nothing
    python hyp9_SCF_lai.py                           # run, validate vs EO-EB, plot
    python hyp9_SCF_lai.py --only <variant> --force  # rerun one variant
    python hyp9_SCF_lai.py --no-run                  # validate / plot runs that already exist
    python hyp9_SCF_lai.py --extra --end-year 2018   # shorten every run
"""
import sys

from hyp_common import hypothesis_main, hypothesis_run

HYPOTHESIS = "hyp9_SCF_lai"


def run(args) -> int:
    """Called by run_all_hypotheses.py with the parsed common options."""
    return hypothesis_run(HYPOTHESIS, args)


if __name__ == "__main__":
    sys.exit(hypothesis_main(HYPOTHESIS))
