#!/usr/bin/env bash
#SBATCH --job-name=hegel-px-hot-start
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-node=4
#SBATCH --account=bdyp-dtai-gh
#SBATCH --time=01:00:00
# Select your site's GPU batch partition at submission; resource/time choices are editable.
set -euo pipefail
: "${THESEUS_SOURCE:?}" "${THESEUS_BUILD:?}" "${TPL_PATH:?}" "${CAMPAIGN_ROOT:?}" "${PYTHON:?}" "${PX_CASE_DIR:?}"
export PYTHON
results="$CAMPAIGN_ROOT/hegel-px-${SLURM_JOB_ID:?}"
mkdir "$results"
trap 'status=$?; if [[ "$status" != 0 ]]; then printf "FAIL: exit %s; inspect batch.log\n" "$status" > "$results/summary.txt"; fi' EXIT
exec > >(tee "$results/batch.log") 2>&1
nvidia-smi -L > "$results/gpus.txt"
ctest --test-dir "$THESEUS_BUILD" --no-tests=error --output-on-failure \
  -R '^(PhysicalStateConversionTests|HegelInterpolationTests)$' > "$results/unit.log" 2>&1
# Relocate only file paths; retain the explicit optional initial-state configuration.
"$PYTHON" - "$PX_CASE_DIR" "$results" <<'PY'
from pathlib import Path
import json,sys
case=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve()
c=json.loads((case/'config-hegel.json').read_text());rt=c['runTime']
rt['mesh_file']=str((case/rt['mesh_file']).resolve())
rt['conditions']['initial_conditions']['sampled_state']['file']=str(case/'initial-state.json')
rt['output_file_path']=str(out/'hot-run')
rt['checkpoint']['step_interval']=1;rt['visualization']['step_interval']=1
# Four scheduled EM refreshes during the32-step prepared example.
rt['em_coupling']['refresh_interval']=8*rt['dt']
(out/'config.json').write_text(json.dumps(c,indent=2)+'\n')
PY
bash "$THESEUS_SOURCE/scripts/run_theseus.sh" -e "$THESEUS_BUILD/theseus" \
  -c "$results/config.json" -o "$results/launch" -p 2 -r cuda -P -R -k > "$results/run.log" 2>&1
"$PYTHON" "$THESEUS_SOURCE/tools/check_sampled_initialization.py" \
  --samples "$PX_CASE_DIR/initial-state.json" --run "$results/hot-run" \
  --output "$results/initialization-check.json"
"$PYTHON" - "$THESEUS_SOURCE" "$results/hot-run" "$results" <<'PY'
from pathlib import Path
import json,sys,math
import pyvista as pv
import numpy as np
sys.path.insert(0,str(Path(sys.argv[1])/'tests'))
from px_coupling_startup_test import inspect_placement
from flux_restart_integration_test import history, read_em
from fluid_domain_integration_test import read_state
run=Path(sys.argv[2]);out=Path(sys.argv[3]);config=json.loads((out/'config.json').read_text())['runTime']
placement=inspect_placement(run,2,'cuda')
traces=history(run,2);interval=config['em_coupling']['refresh_interval'];power=config['em_coupling']['absorbed_power']
for trace in traces:
    if len(trace)!=4:raise AssertionError('Expected four EM refreshes')
    for i,row in enumerate(trace):
        if float(row['time'])!=i*interval:raise AssertionError('Unexpected refresh time')
        if abs(float(row['power_W'])/power-1)>1e-10:raise AssertionError('Incorrect deposited power')
for cycle in range(config['nsteps_max']+1):
    for rank in range(2):
        folder=run/'Checkpoints'/f'Cycle{cycle}'
        state,count=read_state(folder/f'checkpoint_cycle_{cycle}.{rank:08d}.chk')
        if not all(math.isfinite(v) for v in state):raise AssertionError('Nonfinite evolved state')
        for i in range(count):
            if state[i]<=0:raise AssertionError('Nonpositive evolved density')
        _,rates=read_em(folder/f'em-rank-{rank}.chk')
        if not all(math.isfinite(v) for v in rates):raise AssertionError('Nonfinite EM sources')
for file in run.glob('ParaView/Cycle*/proc*.vtu'):
    temperature=np.asarray(pv.read(file).point_data['Temperature'])
    if not np.isfinite(temperature).all() or np.any(temperature<=0):
        raise AssertionError('Nonpositive/nonfinite evolved temperature')
(out/'result.json').write_text(json.dumps(dict(status='PASS',placement=placement,refreshes=traces),indent=2)+'\n')
print('PASS: Hegel hot start, actual CUDA fluid / CPU Flux, four refreshes and finite evolution')
PY
if [[ -f "$PX_CASE_DIR/mapping-audit.json" ]]; then
  "$PYTHON" "$THESEUS_SOURCE/tools/plot_hegel_initial_state.py" \
    --audit "$PX_CASE_DIR/mapping-audit.json" --run "$results/hot-run" \
    --output "$results/plots"
fi
printf 'PASS\n' > "$results/summary.txt"
