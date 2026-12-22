"""Render all six figures from the committed data (about a minute on 4 cores).

    python make_all.py                 # figures 1-6 as PNG and PDF, plus README previews
    python regenerate_null_plane.py    # only to rebuild derived/null_plane.npz (about 80 minutes on 4 cores)
"""

import hashlib
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

from fe2 import FIGURES, HERE, ROOT, etv

DATA_SHA256 = "2303acc19fcfa13b611de521a316321db9f935e69a91bba52e7f1d047f997330"
SCRIPTS = ["fig1_spectral_loom", "fig2_scale_horn", "fig3_log_mirror", "fig4_void", "fig5_backgrounds", "fig6_origins"]


def run(name):
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    p = subprocess.run([sys.executable, f"{name}.py"], cwd=HERE, env=env, capture_output=True, text=True)
    return name, p.returncode, p.stderr


if __name__ == "__main__":
    data = ROOT / "data" / "Fe_lines.csv"
    assert hashlib.sha256(data.read_bytes()).hexdigest() == DATA_SHA256, "data/Fe_lines.csv is not the frozen file"
    etv.build_kernel()  # once, before the figures run side by side
    with ThreadPoolExecutor(3) as pool:
        results = list(pool.map(run, SCRIPTS))
    bad = [r for r in results if r[1]]
    for name, _, err in bad:
        print(name, "FAILED\n", err)
    from PIL import Image

    Image.MAX_IMAGE_PIXELS = None
    (FIGURES / "preview").mkdir(exist_ok=True)
    for name, code, _ in results:
        if not code:
            im = Image.open(FIGURES / f"{name}.png").convert("RGB")
            im.resize((1800, round(1800 * im.height / im.width)), Image.LANCZOS).save(FIGURES / "preview" / f"{name}.jpg", quality=88)
            print("ok", name)
    sys.exit(bool(bad))
