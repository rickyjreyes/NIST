"""python run.py [spectrum ...] [--quick]   writes to results_check/, never to results/"""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
D = Path(__file__).resolve().parent
ALL = "Fe_II Fe_I Fe_III Cr_I Ti_I Ti_II Cr_II Mn_II Co_II Sc_I V_I V_II Hf_I W_I W_II Th_I Th_II".split()
args = [a for a in sys.argv[1:] if a != "--quick"]
names = args or ALL
n = 2000 if "--quick" in sys.argv else 100000
env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
(D / "results_check").mkdir(exist_ok=True)
(D / "build").mkdir(exist_ok=True)
subprocess.run([sys.executable, str(D / "survey.py"), "build"], env=env, cwd=D, check=True)
def one(s):
    return subprocess.run([sys.executable, "-c", f"import survey; survey.main({s!r}, N={n})"], env=env, cwd=D).returncode
with ThreadPoolExecutor(os.cpu_count() or 1) as pool:
    bad = [s for s, c in zip(names, pool.map(one, names)) if c]
print(f"\n{'spectrum':9}{'lines':>7}{'best k (120/160/200)':>24}{'p at 31.33':>12}{'p any k':>10}  threshold p < 0.00156")
for s in names:
    if s not in bad:
        d = json.loads((D / "results_check" / f"{s}.json").read_text())
        print(f"{s:9}{d['lines']:7}{' / '.join(f'{k:.1f}' for k in d['best_k']):>24}{d['cox']['p_fixed'][1]:12.5f}{d['cox']['p_any'][1]:10.5f}")
print("Fe_II is the control; its p at 31.33 is not a test, because k was chosen from it.")
sys.exit(f"failed: {bad}" if bad else 0)
