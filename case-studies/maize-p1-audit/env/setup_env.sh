#!/usr/bin/env bash
# Point the cloned env (mrbigr2_claude_rev20260916) at the MRBIGR2 COPY, not the original repo.
set -euo pipefail
W="/mnt/e/工作项目/wanglab/ai_agent_for_biology/草稿/mp修订-20260916/claude_修订_20260916"
source /home/xufeng/miniconda3/etc/profile.d/conda.sh
conda activate mrbigr2_claude_rev20260916
pip uninstall -y mrbigr2
pip install --no-deps --no-build-isolation --no-index -e "$W/MRBIGR2"
python -c "import mrbigr, os; print('mrbigr ->', os.path.realpath(mrbigr.__file__))"
pip show mrbigr2 | grep -i -E "^(Name|Version|Location|Editable)"
conda env export > "$W/env/mrbigr2_claude_rev20260916.environment.yml"
pip freeze > "$W/env/mrbigr2_claude_rev20260916.pip-freeze.txt"
echo "done"
