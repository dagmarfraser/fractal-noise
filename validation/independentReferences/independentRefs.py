# independentRefs.py  Python arm of runIndependentReferences.m (fractal-noise validation).
# Usage:  python independentRefs.py generate  <manifest.csv> <outdir>
#         python independentRefs.py surrogate <manifest.csv> <outdir>
# generate: one CSV per manifest row whose language is Python (N rows x series columns).
#   colorednoise.powerlaw_psd_gaussian(alpha, N)      Timmer & Koenig (1995), from the exponent only
#   neurodsp.sim.sim_powerlaw(exponent=-alpha)        spectral rotation of white noise
#   neurodsp.sim.sim_frac_brownian_motion(exponent)   only where -3 < -alpha < -1 (its own range)
# surrogate: for each source CSV (one column, beside the manifest), nolitsa.surrogates ft and iaaft of the whole series, and ft of the
#   segment nolitsa.surrogates.mismatch picks (default length, or the next smaller one when the default is the whole
#   series; Ehlers et al. 1998); the segment's ends go to mismatch_ends.csv.
# Seeds: numpy's global generator, seeded with the seed of the manifest row (setCellStream.m says where it comes from).
# colorednoise ignores that generator unless given random_state, so it gets one drawn from it.
import sys, os, csv, warnings
import numpy as np
warnings.filterwarnings("ignore")

def readRows(manifest):
    with open(manifest, newline="") as h:
        return list(csv.DictReader(h))

def generate(manifest, outdir):
    import colorednoise as cn
    from neurodsp.sim import sim_powerlaw, sim_frac_brownian_motion
    generators = {
        "colorednoise": lambda a, N, fs: cn.powerlaw_psd_gaussian(a, N, random_state=np.random.randint(2**31)),
        "neurodsp_powerlaw": lambda a, N, fs: sim_powerlaw((N + 2) / fs, fs, exponent=-a)[:N],
        "neurodsp_fbm": lambda a, N, fs: sim_frac_brownian_motion((N + 2) / fs, fs, exponent=-a)[:N]}
    rows = [r for r in readRows(manifest) if r["language"] == "Python"]
    for r in rows:
        alpha, fs, N, series = float(r["alpha"]), float(r["fs"]), int(r["N"]), int(r["series"])
        np.random.seed(int(r["seed"]))
        X = np.column_stack([generators[r["generator"]](alpha, N, fs) for _ in range(series)])
        assert X.shape == (N, series), (r["generator"], X.shape)
        np.savetxt(os.path.join(outdir, r["file"]), X, delimiter=",", fmt="%.17g")
    print("python generate: %d files" % len(rows))

def bestSegment(surrogates, x):
    # nolitsa's default length is the largest power of 2, 3, 5, 7 or 11 up to len(x); when that equals len(x) there is
    # (or nearly) only one segment and mismatch() fails, so take the next smaller such length.
    try:
        return surrogates.mismatch(x)
    except ValueError:
        n = len(x)
        lengths = sorted({p ** k for p in (2, 3, 5, 7, 11) for k in range(1, 40) if p ** k < n - 5}, reverse=True)   # mismatch() needs length + neigh(3) < len(x) - 1
        return surrogates.mismatch(x, length=lengths[0])

def surrogate(manifest, outdir):
    from nolitsa import surrogates
    methods = ["nolitsa_ft", "nolitsa_iaaft", "nolitsa_mismatch_ft"]
    for m in methods:
        os.makedirs(os.path.join(outdir, m), exist_ok=True)
    ends = []
    rows = readRows(manifest)
    for r in rows:
        x = np.loadtxt(os.path.join(os.path.dirname(manifest), r["file"]), delimiter=",").ravel()
        np.random.seed(int(r["pythonSeed"]))
        whole = surrogates.ft(x)
        iterated = surrogates.iaaft(x)[0]
        (i0, i1), d = bestSegment(surrogates, x)
        segment = surrogates.ft(x[i0:i1])
        ends.append((r["file"], i0 + 1, i1, d))    # 1-based first and last sample, for MATLAB
        for m, y in zip(methods, [whole, iterated, segment]):
            np.savetxt(os.path.join(outdir, m, r["file"]), y, fmt="%.17g")
    with open(os.path.join(outdir, "mismatch_ends.csv"), "w", newline="") as h:
        w = csv.writer(h)
        w.writerow(["source", "i0", "i1", "discontinuity"])
        w.writerows(ends)
    print("python surrogate: %d sources" % len(rows))

if __name__ == "__main__":
    {"generate": generate, "surrogate": surrogate}[sys.argv[1]](sys.argv[2], sys.argv[3])
