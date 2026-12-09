#!/bin/bash
################################################################################
# Submit the full simulation study to a SLURM cluster (run from Simulations/).
# Data generation jobs run first; each fitting job waits for its data.
# Adjust --time/--mem/partition/account to your cluster.
#
# Approximate cost per task (one CPU): one-covariate manual h or non-MS fits:
# minutes; uniform-bandwidth fits (76 candidate h x 9 marks): hours;
# quadratic/30-covariate data generation (numerical integration): many hours;
# MWCR (1000 resamples x 10 datasets): ~2 hours.
################################################################################
set -euo pipefail

submit() {  # submit <name> <array> <dependency-jobid-or-empty> <Rscript args...>
  local name=$1 array=$2 dep=$3; shift 3
  sbatch --parsable --job-name="$name" --array="$array" \
         --time=48:00:00 --mem=8G --cpus-per-task=1 \
         ${dep:+--dependency=afterok:$dep} \
         --output="logs/%x_%a.out" \
         --wrap="Rscript $*"
}
mkdir -p logs

# 1. Data generation (batch name, number of tasks)
declare -A ntasks=( [linear_b2_pos]=100 [linear_b2_neg]=100 [quad_b2_pos]=200
                    [quad_b2_neg]=200 [multicov30]=100 [cens_A]=100 [cens_B]=100
                    [gapdep]=100 [markdep]=100 )
declare -A datajob
for b in "${!ntasks[@]}"; do
  datajob[$b]=$(submit "gen_$b" "1-${ntasks[$b]}" "" 01_generate_data.R "$b")
done

# 2. Model fitting (analysis name, data batch)
fit() { submit "fit_$1" "1-${ntasks[$2]}" "${datajob[$2]}" 02_fit_models.R "$1"; }
for m in ms nonms mwcr; do fit "linear_b2_0.5__$m" linear_b2_pos; done
for m in ms nonms; do
  fit "linear_b2_-1.5__$m" linear_b2_neg
  fit "quad_b2_0.5__$m"    quad_b2_pos
  fit "quad_b2_-1.5__$m"   quad_b2_neg
  fit "multicov30__$m"     multicov30
  for tau in 10000 3 1.5; do fit "cens_tau_${tau}__$m" cens_A; done
  fit "cens_tau_0.75__$m" cens_B
  for v in 0 0.25 0.5 0.75 1; do
    fit "gapdep_vg_${v}__$m"  gapdep
    fit "markdep_vm_${v}__$m" markdep
  done
done

# 3. When all jobs have finished, create tables and figures:
#    Rscript 03_tables_1_2_sfigs_1_2.R; Rscript 04_figure_2.R
#    Rscript 05_sfigs_3_5.R;            Rscript 06_mwcr_section_4_4.R
