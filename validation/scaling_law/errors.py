"""Theory against measurement, array by array: python errors.py. Writes errors.csv (one row per array with at least 3 lines) and errors.json."""
import json

from candidates import SL, TH, hf_moments, measured_moments, np, pd, table


def main():
    T, out = table().set_index("spectrum"), []
    for f in sorted(TH.glob("*.npz")):
        n = f.stem
        if n not in T.index:
            continue
        z = np.load(f)
        if float(z["share"]) * float(z["covered"]) < .5:
            continue
        a, s, w = hf_moments(n, z)
        b, t, _ = measured_moments(n, z)
        for i in np.flatnonzero((w >= 3) & np.isfinite(a) & np.isfinite(b)):
            out.append((n, T.Z[n], T.charge[n], str(z["arrays"][int(z["table"][i, 0])]), int(w[i]), a[i], b[i], s[i], t[i]))
    E = pd.DataFrame(out, columns="spectrum Z charge array lines ln_theory ln_measured width_theory width_measured".split())
    E["error"] = E.ln_theory - E.ln_measured
    E["error_eV"] = (np.exp(E.ln_theory) - np.exp(E.ln_measured)) / 8065.544
    E.to_csv(SL / "errors.csv", index=False, float_format="%.5g")
    g = E.groupby(pd.cut(E.charge, [-1, 0, 1, 2, 3, 5, 8, 40], labels=["0", "1", "2", "3", "4-5", "6-8", "9+"]), observed=True)
    q = lambda v: float(np.percentile(np.abs(v), 68.3))
    R = pd.DataFrame(dict(arrays=g.size(), spectra=g.spectrum.nunique(), median_error=g.error.median(), error_68=g.error.apply(q), error_eV_68=g.error_eV.apply(q), width_ratio=g.apply(lambda d: float(np.median(d.width_theory[d.width_measured > .002] / d.width_measured[d.width_measured > .002])))))
    R["k_limit"] = 1 / R.error_68  # an error of one radian in k ln E
    print(R.round(4).to_string())
    (SL / "errors.json").write_text(json.dumps(R.reset_index().to_dict("records"), indent=1, default=float) + "\n")


if __name__ == "__main__":
    main()
