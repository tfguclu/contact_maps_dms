#!/usr/bin/env bash
# Regenerate every figure from the data in this repository (run from the repository root).
# Each figure is written into its folder's figure/ (PNG files are not tracked). Usage: bash run_all.sh [folder ...]
set -eo pipefail
PY=${PYTHON:-python3}
run() { d=$1; s=$2; shift 2; echo "== $d/figure/$s $*"; ( cd "$d/figure" && env MS_RELABEL=relabel.py "$@" "$PY" ms_style.py "$s" | { grep -v "^ *\(sizes\|CHECK\|wrote\)" || true; } ); }
want() { [ $# -eq 0 ] && return 0; for w in "${@}"; do case "$D" in *"$w"*) return 0;; esac; done; return 1; }

D=Figure1_modelling_stages; if want "$@"; then
  run "$D" fig1_methods.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_ROUND=1 MS_NOROUND='optimisations|minimisations' MS_OUTNAME=Figure1.png
fi
D=Figure2_worked_example_1TUD_L21S; if want "$@"; then
  run "$D" fig2_model_example.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_FAMMAP=ROSE=K,SAGE=GREY MS_OUTNAME=Figure2.png
fi
D=Figure3_agreement_by_stage; if want "$@"; then
  run "$D" fig3_stage_summary.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_FAMMAP=BLUE=GREY,ROSE=K,SAGE=K MS_ROUND=1 MS_NOROUND='n = 65,887' MS_OUTNAME=Figure3.png
fi
D=Figure4_1TUD_L21E_models; if want "$@"; then
  if "$PY" -c "import pymol" 2>/dev/null; then
    run "$D" fig4_1tud_overlay.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_ROUND=1 MS_OUTNAME=Figure4.png
  else echo "   Figure 4 skipped: needs PyMOL (open-source pymol, see README)"; fi
fi
D=Figure5_3D_agreement_summary; if want "$@"; then
  run "$D" fig5_3d_summary.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_ROUND=1 MS_OUTNAME=Figure5.png
fi
D=Figure6_realisation_by_edit_number; if want "$@"; then
  run "$D" fig6_realisation_by_edits.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_ROUND=1 MS_NOROUND='Distinct maps|Distinct edits|ρ = ' MS_OUTNAME=Figure6.png
fi
D=Figure7_first_shell_vs_mutated_position; if want "$@"; then
  run "$D" fig7_first_shell_vs_mutated_position.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=K MS_ROUND=1 MS_OUTNAME=Figure7.png
fi
D=Figure8_per_residue_regression; if want "$@"; then
  run "$D" fig8_per_residue_regression.py MS_PRINTW=6.3 MS_TARGETMED=7.5 MS_MINPT=7 MS_MAXPT=9 MS_PANELPT=9 MS_ROUND=1 MS_OUTNAME=Figure8.png
fi
D=Supplementary_information/FigureS1_contact_energy_tables; if want "$@"; then
  run "$D" figS1_contact_tables.py MS_MINPT=6.0 MS_PANELPT=9 MS_OUTNAME=FigureS1.png
fi
D=Supplementary_information/FigureS2_S6_contact_map_fits; if want "$@"; then
  run "$D" figS2_mj_fits.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=K,SAGE=GREY MS_OUTNAME=FigureS2.png
  run "$D" figS3_S6_other_tables.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=K,SAGE=GREY TABLE=BETM990101 OUT=FigureS3.png
  run "$D" figS3_S6_other_tables.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=K,SAGE=GREY TABLE=RRCE20 OUT=FigureS4.png
  run "$D" figS3_S6_other_tables.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=K,SAGE=GREY TABLE=ZK_published OUT=FigureS5.png
  run "$D" figS3_S6_other_tables.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=K,SAGE=GREY TABLE=FIT64_zeroprior OUT=FigureS6.png S2LAB='Step 2, fitted matrix on rigid network'
fi
D=Supplementary_information/FigureS7_residue_pair_distances; if want "$@"; then
  run "$D" figS7_pair_distances.py MS_MINPT=6.0 MS_PANELPT=9 MS_OUTNAME=FigureS7.png
fi
D=Supplementary_information/FigureS8_S9_stiffness_ramp; if want "$@"; then
  run "$D" figS8_S9_stiffness_ramp.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=ROSE=K,LAVENDER=GREY2 STAGE=min1 OUT=FigureS8.png
  run "$D" figS8_S9_stiffness_ramp.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=ROSE=K,LAVENDER=GREY2 STAGE=min2 OUT=FigureS9.png
fi
D=Supplementary_information/FigureS10_72_mutant_controls; if want "$@"; then
  run "$D" figS10_72_mutant_controls.py MS_MINPT=6.0 MS_PANELPT=9 MS_OUTNAME=FigureS10.png
fi
D=Supplementary_information/FigureS11_S16_restrained_MuMi_scores; if want "$@"; then
  run "$D" figS11_local_scores.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=ROSE=K,SAGE=GREY,LAVENDER=GREY,BLUE=GREY MS_OUTNAME=FigureS11.png
  run "$D" figS16_whole_protein_scores.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=ROSE=K,SAGE=GREY,LAVENDER=GREY,BLUE=GREY MS_OUTNAME=FigureS16.png
fi
D=Supplementary_information/FigureS12_S15_per_domain_grids; if want "$@"; then
  run "$D" figS12_S15_per_domain_grids.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=GREY,LAVENDER=GREY,BLUE=GREY,PEACH=GREY SRC=af2 STEP=step4a OUT=FigureS12.png
  run "$D" figS12_S15_per_domain_grids.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=GREY,LAVENDER=GREY,BLUE=GREY,PEACH=GREY SRC=mumi STAGE=min1 STEP=step3 OUT=FigureS13.png
  run "$D" figS12_S15_per_domain_grids.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=GREY,LAVENDER=GREY,BLUE=GREY,PEACH=GREY SRC=mumi STAGE=min1 STEP=step4a OUT=FigureS14.png
  run "$D" figS12_S15_per_domain_grids.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=GREY,LAVENDER=GREY,BLUE=GREY,PEACH=GREY SRC=mumi STAGE=min2 STEP=step4a OUT=FigureS15.png
fi
D=Supplementary_information/FigureS17_unrestrained_vs_restrained; if want "$@"; then
  run "$D" figS17_unrestrained_vs_restrained.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=BLUE=GREY MS_OUTNAME=FigureS17.png
fi
D=Supplementary_information/FigureS18_S31_per_residue_regression_grids; if want "$@"; then
  run "$D" figS18_S31_regression_grids.py MS_MINPT=6.0 MS_PANELPT=9 MS_FAMMAP=SAGE=GREY,ROSE=GREY,LAVENDER=GREY,BLUE=GREY,PEACH=GREY
fi
echo "done (each figure is in its folder's figure/)"
