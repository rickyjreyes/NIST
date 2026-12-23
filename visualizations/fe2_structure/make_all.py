"""Regenerate all six Fe II figures into out/ (PNG at 200 dpi and vector PDF).

    python visualizations/fe2_structure/make_all.py            # uses cache/landscape.npz if present
    python visualizations/fe2_structure/make_all.py --fresh    # recompute the fig 3 landscape first

Nothing outside visualizations/fe2_structure/ is written.
"""

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIGS = ["fig1_log_echelle.py", "fig2_multiplicative_spiral.py", "fig3_frequency_landscape.py",
        "fig4_twenty_million.py", "fig5_background_layers.py", "fig6_atomic_origin.py"]

if "--fresh" in sys.argv:
    (HERE / "cache" / "landscape.npz").unlink(missing_ok=True)
for f in FIGS:
    print(f"--- {f}", flush=True)
    subprocess.run([sys.executable, f], cwd=HERE, check=True)
