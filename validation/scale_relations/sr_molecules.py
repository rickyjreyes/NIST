"""Part B (PROTOCOL.md): python sr_molecules.py freeze | fetch | read | evaluate. raw/ is not in git, constants.csv is"""
import hashlib
import html
import json
import re
import subprocess
import sys
import time
from datetime import datetime, timezone

import sr_atoms as A
from sr_atoms import DRAWS, KG, NEAR, RES, SR, V, match, np, pd
from sr_potential import NMAX, VMAX, reduced

RAW, DEV = SR / "raw", {("C", "O"), ("Cl", "H"), ("Cl", "D")}
CODE = ["sr_atoms.py", "sr_potential.py", "sr_molecules.py", "theory.csv", "predictions.npz", "predictions.csv"]
C5 = ["omega", "omega_x", "B", "alpha", "D"]
v_, n_ = np.meshgrid(np.arange(VMAX + 1), np.arange(NMAX + 1), indexing="ij")


def levels(omega, omega_x=0., B=1., alpha=0., D=0.):
    h, j = v_ + .5, n_ * (n_ + 1.)
    return omega * h - omega_x * h ** 2 + B * j - alpha * h * j - D * j ** 2


def lines(L):
    x = [np.abs(L[u, 1:] - L[v, :-1]) for v in range(VMAX + 1) for u in range(v, VMAX + 1)] + [np.abs(L[u, :-1] - L[v, 1:]) for v in range(VMAX + 1) for u in range(v + 1, VMAX + 1)]
    x = np.concatenate(x)
    return x[x > 1e-9 * x.max()]


def scan(L):
    S = V.scan(lines(L))
    return float(S.k), S.curve().astype(np.float32)


def isotope(c, hydride, deuteride):
    """Constants of the deuteride from those of the hydride and the masses"""
    r = np.sqrt(reduced(*hydride) / reduced(*deuteride))
    return c * np.array([r, r ** 2, r ** 2, r ** 3, r ** 4])


def transported(ci, ti, tj):
    """Measured constants of i times the calculated ratios j / i"""
    ti, tj = np.asarray(ti, float), np.asarray(tj, float)
    return np.where(ti * tj > 0, ci * tj / np.where(ti == 0, 1, ti), ci)


def sha(p):
    return hashlib.sha256((SR / p).read_bytes()).hexdigest()


def freeze():
    T = pd.read_csv(SR / "theory.csv", keep_default_na=False)
    T = T[np.array([(a, b) not in DEV for a, b in zip(T.a, T.b)]) & (T.omega > 0) & (T.B > 0)].reset_index(drop=True)
    assert not RAW.exists()
    d = [scan(T.loc[i, [f"E{v}_{n}" for v in range(VMAX + 1) for n in range(NMAX + 1)]].to_numpy(float).reshape(VMAX + 1, NMAX + 1)) for i in T.index]
    o = [scan(levels(r)) for r in T.omega / T.B]
    T["k_direct"], T["k_one"] = [k for k, _ in d], [k for k, _ in o]
    T[["a", "b", "unpaired", *C5, "k_direct", "k_one"]].to_csv(SR / "predictions.csv", index=False, float_format="%.8g")
    np.savez_compressed(SR / "predictions.npz", molecule=(T.a + "-" + T.b).to_numpy(str), direct=np.array([c for _, c in d]), one=np.array([c for _, c in o]))
    (SR / "rule.json").write_text(json.dumps(dict(frozen=datetime.now(timezone.utc).isoformat(timespec="seconds"), molecules=len(T), pairs=sum(1 for a, b in zip(T.a, T.b) if "D" in (a, b)), sha256={p: sha(p) for p in CODE}), indent=1) + "\n")
    print(len(T), "molecules frozen")


# ---------------------------------------------------------------- download
def get(url, f):
    if not f.exists():
        subprocess.run(["curl", "-sfL", "-m", "60", "--retry", "3", "-A", "Mozilla/5.0 (research script)", "https://webbook.nist.gov" + url, "-o", str(f)], check=True)
        time.sleep(5)  # as asked in robots.txt
    return f.read_text(errors="replace")


def fetch():
    """Pages with the constants, for every frozen molecule"""
    assert all(sha(p) == h for p, h in json.loads((SR / "rule.json").read_text())["sha256"].items())
    RAW.mkdir(exist_ok=True)
    T, log = pd.read_csv(SR / "predictions.csv", keep_default_na=False), {}
    for a, b in zip(T.a, T.b):
        n = f"{a}2" if a == b else "HD" if {a, b} == {"H", "D"} else f"{a}{b}"
        try:
            s = get(f"/cgi/cbook.cgi?Formula={n}&NoIon=on&Units=SI&Mask=1000", RAW / f"{a}-{b}.html")
            links = [(html.unescape(u), re.sub(r"<.*?>|\s", "", t)) for u, t in re.findall(r'<li><a href="([^"]*Mask=1000)">.*?</a>(.*?)</li>', s, re.S)] if "Search Results" in s else []
            want = "".join(sorted(f"{a}{b}")) if a != b else "".join(sorted(f"{a}2"))
            for i, (u, t) in enumerate(q for q in links if "".join(sorted(q[1].strip("()"))) == want):
                get(u, RAW / f"{a}-{b}_{i}.html")
        except subprocess.CalledProcessError as x:
            log[f"{a}-{b}"] = str(x.returncode)
    (SR / "manifest.json").write_text(json.dumps(dict(source="NIST Chemistry WebBook, constants of diatomic molecules (Huber and Herzberg)", finished=datetime.now(timezone.utc).isoformat(timespec="seconds"), failed=log, sha256={f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(RAW.glob("*.html"))}), indent=1) + "\n")
    print(len(list(RAW.glob("*.html"))), "pages,", log)


def number(c):
    c = re.sub(r"<a .*?</a>|<sub>.*?</sub>", "", c, flags=re.S)
    c = html.unescape(re.sub(r"<.*?>", "", c)).replace("\xa0", " ").replace("−", "-").strip()
    m = re.match(r"^[\[(]*\s*([-+]?\d*\.?\d+(?:E[-+]?\d+)?)", c)
    return (float(m[1]), "[" in c or "(" in c) if m else (np.nan, False)


def constants(page, a, b):
    """Ground state (X) constants of the isotopologue a-b: values, uncertain (brackets), or None"""
    for t in re.findall(r"<table[^>]*>(?:(?!</table>).)*?Diatomic constants for.*?</table>", page, re.S):
        cap = re.findall(r"<sup>\(?(\d+)\)?</sup>\s*([A-Z][a-z]?)", t[:t.find("</caption>")])
        if ("D" in (a, b)) != (("2", "H") in cap or ("2", "D") in cap or "D" in re.sub("<.*?>", "", t[:t.find("</caption>")]).split("for")[-1]):
            continue
        for row in re.findall(r"<tr[^>]*>(.*?)</tr>", t, re.S):
            q = re.findall(r"<td[^>]*>(.*?)</td>", row, re.S)
            if len(q) >= 11 and re.sub(r"<.*?>", "", html.unescape(q[0])).strip().startswith("X"):
                z = [number(q[i]) for i in (2, 3, 5, 6, 8)]
                if all(np.isfinite(z[i][0]) for i in (0, 2, 3)):
                    return np.array([x for x, _ in z]), [u for _, u in z]
    return None


def read():
    """raw/ -> constants.csv"""
    T, out = pd.read_csv(SR / "predictions.csv", keep_default_na=False), []
    for a, b in zip(T.a, T.b):
        for f in [RAW / f"{a}-{b}.html", *sorted(RAW.glob(f"{a}-{b}_*.html"))]:
            c = constants(f.read_text(errors="replace"), a, b) if f.exists() else None
            if c:
                break
        if not c:
            continue
        z = c[0].copy()
        given = np.isfinite(z)
        z[1] = z[1] if given[1] else 0.
        z[4] = z[4] if given[4] else 4 * z[2] ** 3 / z[0] ** 2
        out.append(dict(a=a, b=b, **dict(zip(C5, z)), in_brackets=any(c[1]), anharmonicity_given=bool(given[1])))
    pd.DataFrame(out).to_csv(SR / "constants.csv", index=False)
    print(len(out), "molecules with constants of", len(T))


# --------------------------------------------------------------- evaluation
def flips(d, r):
    z = (r.choice([-1, 1], (DRAWS, len(d))) * d).sum(1)
    b = d[r.integers(len(d), size=(4000, len(d)))].mean(1)
    return dict(n=len(d), value=float(d.mean()), low=float(np.quantile(b, .025)), high=float(np.quantile(b, .975)), p=float((np.sum(z >= d.sum() - 1e-12) + 1) / (DRAWS + 1)))


def exchange(M, fam, r):
    """Mean of the diagonal of M[target, prediction] against predictions that change places between families; hydride and deuteride move together where both exist"""
    n, u = len(M), np.unique(fam)
    v, z = float(np.mean(np.diag(M))), np.empty(DRAWS)
    pos = {f: np.flatnonzero(fam == f) for f in u}
    for t in range(DRAWS):
        p = r.permutation(len(u))
        idx = np.empty(n, int)
        for f, g in zip(u, u[p]):
            idx[pos[f]] = np.resize(pos[g], len(pos[f]))
        z[t] = M[np.arange(n), idx].mean()
    return dict(n=n, value=v, chance=float(z.mean()), sd=float(z.std()), p=float((np.sum(z >= v - 1e-12) + 1) / (DRAWS + 1)))


def evaluate():
    from pc_ratios import holm
    assert all(sha(p) == h for p, h in json.loads((SR / "rule.json").read_text())["sha256"].items())
    r = np.random.default_rng(27)
    T, z = pd.read_csv(SR / "predictions.csv", keep_default_na=False), np.load(SR / "predictions.npz")
    M = pd.read_csv(SR / "constants.csv", keep_default_na=False)
    key = {(a, b): i for i, (a, b) in enumerate(zip(T.a, T.b))}
    M["t"] = [key[q] for q in zip(M.a, M.b)]
    S = [scan(levels(*q)) for q in M[C5].to_numpy(float)]
    M["k"], O = [k for k, _ in S], np.array([c for _, c in S], float)
    P, Q = z["direct"][M.t].astype(float), z["one"][M.t].astype(float)
    kd, ko = T.k_direct.to_numpy()[M.t], T.k_one.to_numpy()[M.t]
    fam = np.array(["-".join("H" if q == "D" else q for q in s) for s in zip(M.a, M.b)])
    near = lambda k: (np.abs(np.log(np.asarray(k)[None] / M.k.to_numpy()[:, None])) < NEAR).astype(float)
    mat = lambda X: np.array([[match(p, o) for p in X] for o in O])
    MD, MO, OO = mat(P), mat(Q), mat(O)
    E = {"M3 direct curve": exchange(MD, fam, r), "M4 direct k within 3%": exchange(near(kd), fam, r), "M5 one number, curve": exchange(MO, fam, r), "M6 one number, k within 3%": exchange(near(ko), fam, r)}
    # isotopes
    row = {q: i for i, q in enumerate(zip(M.a, M.b))}
    iso = []
    for (a, b), i in row.items():
        if "D" in (a, b):
            h = tuple("H" if q == "D" else q for q in (a, b))
            if h in row:
                k, c = scan(levels(*isotope(M.loc[row[h], C5].to_numpy(float), h, (a, b))))
                iso.append(dict(hydride="-".join(h), i=i, h=row[h], rho=float(np.sqrt(reduced(*h) / reduced(a, b))), k_hydride=M.k[row[h]], k_deuteride=M.k[i], k_isotope=k, match_same=match(O[row[h]], O[i]), match_isotope=match(c.astype(float), O[i]), match_direct=MD[i, i]))
    I = pd.DataFrame(iso)
    ok = lambda c: (np.abs(np.log(I[c] / I.k_deuteride)) < NEAR).to_numpy(float)
    E["M1 isotope curve"] = flips((I.match_isotope - I.match_same).to_numpy(), r) | dict(match=float(I.match_isotope.mean()), match_same=float(I.match_same.mean()))
    E["M2 isotope k within 3%"] = flips(ok("k_isotope") - ok("k_hydride"), r) | dict(share=float(ok("k_isotope").mean()), share_same=float(ok("k_hydride").mean()))
    # nearest in omega/B, nearest in omega; transport between molecules
    t = T.loc[M.t, C5].to_numpy(float)
    q, w = np.log(t[:, 0] / t[:, 2]), np.log(t[:, 0])
    near_q, near_w, nb = [], [], []
    for j in range(len(M)):
        other = np.flatnonzero(fam != fam[j])
        a, b = other[np.argsort(np.abs(q[other] - q[j]))], other[np.argsort(np.abs(w[other] - w[j]))]
        near_q.append(a[0])
        near_w.append(b[0] if b[0] != a[0] else b[1])
        k, c = scan(levels(*transported(M.loc[a[0], C5].to_numpy(float), t[a[0]], t[j])))
        nb.append((k, match(c.astype(float), O[j])))
    j = np.arange(len(M))
    E["M7 nearest in omega/B against nearest in omega"] = flips(OO[j, near_q] - OO[j, near_w], r) | dict(match_ratio=float(OO[j, near_q].mean()), match_scale=float(OO[j, near_w].mean()))
    M["k_direct"], M["k_one"], M["k_neighbour"], M["match_direct"], M["match_one"], M["match_neighbour"], M["match_copy"] = kd, ko, [k for k, _ in nb], np.diag(MD), np.diag(MO), [m for _, m in nb], OO[j, near_q]
    M["neighbour"], M["ratio"], M["ratio_calculated"] = (M.a + "-" + M.b).to_numpy()[near_q], M.omega / M.B, np.exp(q)
    E["M8 neighbour against direct"] = flips((M.match_neighbour - M.match_direct).to_numpy(), r) | dict(match=float(M.match_neighbour.mean()), match_direct=float(M.match_direct.mean()))
    for (n, e), p in zip(E.items(), holm(np.array([e["p"] for e in E.values()]))):
        e["p_corrected"] = float(p)
    o = dict(molecules=len(M), families=len(np.unique(fam)), isotope_pairs=len(I), endpoints=dict(sorted(E.items())), k_range=[float(M.k.min()), float(M.k.max())], ratio_error=float(np.median(np.abs(np.log(M.ratio / M.ratio_calculated)))),
             neighbour_k_within_3=float((np.abs(np.log(M.k_neighbour / M.k)) < NEAR).mean()))
    M.drop(columns="t").to_csv(SR / "molecules.csv", index=False, float_format="%.8g")
    I.drop(columns=["i", "h"]).to_csv(SR / "isotopes.csv", index=False, float_format="%.6g")
    np.savez_compressed(SR / "molecules.npz", molecule=(M.a + "-" + M.b).to_numpy(str), curves=O.astype(np.float32))
    (RES / "molecules.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o, indent=1))


if __name__ == "__main__":
    globals()[sys.argv[1]]()
