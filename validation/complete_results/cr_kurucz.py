"""K2 and K3 (BLIND_VALIDATION_PROTOCOL.md, part A): the fixed Fe II frequency in Kurucz's list against clumped lines.
python cr_kurucz.py <gfall.dat>   -> results/kurucz_clumped.json"""
import hashlib
import json
import sys
from pathlib import Path

CR = Path(__file__).resolve().parent
sys.path[:0] = [str(CR.parent / "scale_relations"), str(CR.parent / "collective_closure"), str(CR.parent / "physical_closure"), str(CR.parent / "scaling_law"), str(CR.parent / "full_survey")]
import sr_atoms  # noqa: F401,E402  (search paths)
from fs_engine import KG, MAIN, Spectrum, gen, np  # noqa: E402
from pc_lists import pd  # noqa: E402

K0, LO, HI, TRIALS, TOL, LEAST = 31.3265306122449, 5721.4978, 49990.73, 20000, .1, 500


def kurucz(path):
    """Fe II of gfall.dat with the author's selection: code 26.01, both energies >= 0, |E2 - E1| in the frozen range, equal values once"""
    x = []
    with open(path, errors="replace") as f:
        for z in f:
            if z[18:24].strip() == "26.01" and len(z) > 64:
                a, b = float(z[24:36]), float(z[52:64])
                if a >= 0 and b >= 0 and LO <= abs(b - a) <= HI:
                    x.append(abs(b - a))
    return np.unique(x)


def nist():
    d = pd.read_csv(CR.parents[1] / "data" / "Fe_lines.csv", dtype=str, keep_default_na=False)
    d.columns = [c.strip() for c in d.columns]
    q = lambda s: s.replace({"=": "", '"': ""}, regex=True).str.strip()
    v = pd.to_numeric(q(d["wn(cm-1)"]).str.extract(r"([\d.]+)")[0], errors="coerce")
    return np.sort(v[(q(d["sp_num"]) == "2") & v.notna()].to_numpy(float))


def test(name, x):
    """Deviance at the fixed k against 20,000 clumped lists; the clumps are fitted with the list's own highest peak removed"""
    S = Spectrum(name, x)
    j = int(np.argmin(np.abs(S.K - K0)))
    assert abs(S.K[j] - K0) < 1e-6
    S.tune()
    obs, hit, top = float(S.curves[MAIN][j]), 0, 0
    for i in range(TRIALS // 1000):
        C = S.curve(MAIN, *S.draw("cox", gen(name, 77, i), 1000))
        hit += int((C[:, j] >= obs).sum())
        top += int((C.max(1) >= S.obs).sum())
    return dict(lines=S.N, statistic=obs, clump_strength=S.cox[0], clump_range=S.cox[1], exceedances=hit, trials=TRIALS, p=(hit + 1) / (TRIALS + 1), highest_peak_at=S.k, p_highest_peak_anywhere=(top + 1) / (TRIALS + 1))


if __name__ == "__main__":
    x, n = kurucz(sys.argv[1]), nist()
    i = np.clip(np.searchsorted(n, x), 1, len(n) - 1)
    new = np.minimum(np.abs(x - n[i]), np.abs(x - n[i - 1])) > TOL
    o = dict(source_sha256=hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest(), lines=len(x), nist_lines=len(n), not_in_nist=int(new.sum()))
    o["K2 all lines"] = test("kurucz_all", x)
    o["K3 lines that NIST does not list"] = test("kurucz_new", x[new]) if new.sum() >= LEAST else "too few lines"
    (CR / "results" / "kurucz_clumped.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))
