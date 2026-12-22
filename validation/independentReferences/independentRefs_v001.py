# independentRefs_v001.py  Python arm of runIndependentReferences_v001.m (fractal-noise validation).
# Usage:  python independentRefs_v001.py generate  <manifest.csv> <outdir>
#         python independentRefs_v001.py surrogate <sourcedir>    <outdir>
# generate: one CSV per manifest row and generator (N rows x reps columns).
#   colorednoise.powerlaw_psd_gaussian(alpha, N)      Timmer & Koenig (1995), from the exponent only
#   neurodsp.sim.sim_powerlaw(exponent=-alpha)        spectral rotation of white noise
#   neurodsp.sim.sim_frac_brownian_motion(exponent)   only where -3 < -alpha < -1 (its own range)
# surrogate: for each source CSV (one column), nolitsa.surrogates ft and iaaft of the whole series, and ft of the
#   segment nolitsa.surrogates.mismatch picks (default length, or the next smaller one when the default is the whole
#   series; Ehlers et al. 1998); the segment's ends go to mismatch_ends.csv.
# Seeds: numpy's global generator, seeded per manifest row and generator, and per source (from the file name).
# colorednoise ignores that generator unless given random_state, so it gets one drawn from it.
import sys, os, csv, warnings, zlib
import numpy as np
warnings.filterwarnings("ignore")

def generate(manifest, outdir):
    import colorednoise as cn
    from neurodsp.sim import sim_powerlaw, sim_frac_brownian_motion
    os.makedirs(outdir, exist_ok=True)
    rows = list(csv.DictReader(open(manifest)))
    for r in rows:
        a, fs, N, reps, seed = float(r["alpha"]), float(r["fs"]), int(r["N"]), int(r["reps"]), int(r["seed"])
        gens = {"colorednoise": lambda: cn.powerlaw_psd_gaussian(a, N, random_state=np.random.randint(2**31)),   # draws its own seed from the seeded global generator
                "neurodsp_powerlaw": lambda: sim_powerlaw((N + 2) / fs, fs, exponent=-a)[:N]}
        if 1 < a < 3:
            gens["neurodsp_fbm"] = lambda: sim_frac_brownian_motion((N + 2) / fs, fs, exponent=-a)[:N]
        for k, (name, g) in enumerate(gens.items()):
            np.random.seed((seed + 1000 * k) % 2**32)
            X = np.column_stack([g() for _ in range(reps)])
            assert X.shape == (N, reps), (name, X.shape)
            np.savetxt(os.path.join(outdir, "%s__%s.csv" % (name, r["cell"])), X, delimiter=",", fmt="%.17g")
    print("python generate: %d cells" % len(rows))

def bestSegment(surrogates, x):
    # nolitsa's default length is the largest power of 2, 3, 5, 7 or 11 up to len(x); when that equals len(x) there is
    # (or nearly) only one segment and mismatch() fails, so take the next smaller such length.
    try:
        return surrogates.mismatch(x)
    except ValueError:
        n = len(x)
        lengths = sorted({p ** k for p in (2, 3, 5, 7, 11) for k in range(1, 40) if p ** k < n - 5}, reverse=True)   # mismatch() needs length + neigh(3) < len(x) - 1
        return surrogates.mismatch(x, length=lengths[0])

def surrogate(srcdir, outdir):
    from nolitsa import surrogates
    os.makedirs(outdir, exist_ok=True)
    ends = []
    files = sorted(f for f in os.listdir(srcdir) if f.endswith(".csv"))
    for f in files:
        x = np.loadtxt(os.path.join(srcdir, f), delimiter=",").ravel()
        np.random.seed(zlib.crc32(f.encode()) % 2**32)
        out = {"nolitsa_ft": surrogates.ft(x), "nolitsa_iaaft": surrogates.iaaft(x)[0]}
        (i0, i1), d = bestSegment(surrogates, x)
        out["nolitsa_mismatch_ft"] = surrogates.ft(x[i0:i1])
        ends.append((f, i0 + 1, i1, d))            # 1-based first and last sample, for MATLAB
        for m, y in out.items():
            os.makedirs(os.path.join(outdir, m), exist_ok=True)
            np.savetxt(os.path.join(outdir, m, f), y, fmt="%.17g")
    with open(os.path.join(outdir, "mismatch_ends.csv"), "w", newline="") as h:
        w = csv.writer(h); w.writerow(["source", "i0", "i1", "discontinuity"]); w.writerows(ends)
    print("python surrogate: %d sources" % len(files))

if __name__ == "__main__":
    {"generate": generate, "surrogate": surrogate}[sys.argv[1]](sys.argv[2], sys.argv[3])
