# compareBand1to10_v001.py  Paired comparison of the known-truth shapeNoise grids at exponent band 1-10 Hz against 1-20 Hz (exact references only). Prints tables.  Run: python3 compareBand1to10_v001.py
# fail = share of series with no surrogate (any error, or no accepted draw). sd, bias: estimateWhittleAlpha on the reference against the band-effective alpha.
import csv, os, statistics as st
H = os.path.dirname(os.path.abspath(__file__))
rd = lambda p: [r for r in csv.DictReader(open(os.path.join(H, p, 'cells.csv'))) if r.get('generator', 'exact') == 'exact']
F = lambda r, k: float(r[k]) if r.get(k) not in ('', 'NaN', None) else float('nan')
def fail(r):   # high grid: outcome classes are saved; low grid: shapeNoise errors plus no accepted draw
    return 1 - F(r, 'okDefault') / F(r, 'nRep') if 'okDefault' in r else (F(r, 'errShapeNoise') + F(r, 'nNoAcceptedDraw')) / F(r, 'nRep')
for lab in ('low', 'high'):
    a = {(r['fs'], r['N'], r['alpha']): r for r in rd('out_%sAlpha_minL120_v001' % lab)};  b = {(r['fs'], r['N'], r['alpha']): r for r in rd('out_%sAlpha_band1to10_v001' % lab)}
    assert a.keys() == b.keys()
    for grp, lo, hi in (('fs 120-133', 119, 134), ('fs 240-300', 239, 301)):
        print('\n%s alpha, %s: alpha | fail%% 1-20, 1-10 | sd 1-20, 1-10 | bias 1-20, 1-10 (mean over cells)' % (lab, grp))
        for al in sorted({k[2] for k in a}, key=float):
            k = [q for q in a if q[2] == al and lo < float(q[0]) < hi];  m = lambda d, f: st.mean(f(d[q]) for q in k)
            print('%5s | %5.1f %5.1f | %.2f %.2f | %+.2f %+.2f' % (al, 100 * m(a, fail), 100 * m(b, fail), m(a, lambda r: F(r, 'sdAlpha')), m(b, lambda r: F(r, 'sdAlpha')), m(a, lambda r: F(r, 'biasEffective')), m(b, lambda r: F(r, 'biasEffective'))))
    for nm, d in (('1-20', a), ('1-10', b)):
        for fs in ('100', '120', '133', '240', '300'):
            c = [r for k, r in d.items() if k[0] == fs]
            if c: w = max(c, key=lambda r: abs(F(r, 'biasEffective')));  print('%s band %s fs %s: largest |bias| %.3f (alpha %s, N %s); sd N1000 %.2f, N3000 %.2f' % (lab, nm, fs, abs(F(w, 'biasEffective')), w['alpha'], w['N'], st.mean(F(r, 'sdAlpha') for r in c if r['N'] == '1000'), st.mean(F(r, 'sdAlpha') for r in c if r['N'] == '3000')))
