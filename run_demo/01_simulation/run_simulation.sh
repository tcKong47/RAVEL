#!/usr/bin/env bash
set -euo pipefail
# 在 01_simulation 目录下运行：bash run_simulation.sh
# 覆盖已有模拟结果：bash run_simulation.sh --force
# 清理重新模拟的结果：bash run_simulation.sh clean
# 新模拟结果写入当前目录，不覆盖 ../data/ 提供的现成数据。
if [[ ! -f simulate_misassemblies.py ]]; then
    echo "ERROR: Run this script from the 01_simulation directory." >&2
    exit 2
fi

if [[ "${1:-}" == "clean" ]]; then
    if (( $# != 1 )); then
        echo "Usage: bash run_simulation.sh clean" >&2
        exit 2
    fi
    python3 - <<'PY'
from pathlib import Path
import shutil

stage = Path('.')
data = Path('../data').resolve()
paths = []
for pattern in ('simulated_assembly.fa*', 'misassembly_truth.tsv*',
                'assembly_segment_map.tsv*', '__pycache__', '*.pyc'):
    paths.extend(stage.glob(pattern))
# Keep the supplied compressed reference and its index.
if (stage / 'chr17.30Mb.fa.gz').is_file():
    paths.append(stage / 'chr17.30Mb.fa')

removed = 0
for path in paths:
    target = path.resolve()
    if target == data or data in target.parents or target in data.parents:
        print('Protected:', path)
        continue
    if path.is_symlink():
        path.unlink()
    elif path.is_dir():
        if path.name != '__pycache__':
            continue
        shutil.rmtree(path)
    elif path.is_file():
        path.unlink()
    else:
        continue
    removed += 1
    print('Removed:', path)
print(f'Simulation clean completed: {removed} output paths removed.')
PY
    exit 0
fi

if [ ! -f chr17.30Mb.fa ]; then
    gzip -dk chr17.30Mb.fa.gz
fi
python3 -B simulate_misassemblies.py "$@"
samtools faidx simulated_assembly.fa
gzip -f chr17.30Mb.fa simulated_assembly.fa
