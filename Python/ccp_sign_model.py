# ccp_sign_model.py -- end-to-end Falcon signing model around the CCP fixed-point datapath.
# Software (float64/bignum): key generation (NTRUGen), verification.
# Bit-accurate (Python big ints) mirrors of the RTL: butterfly (fwd/inv), FFT schedule, SamplerZ, ffSampling.
import hashlib, math, random
import numpy as np
from mpmath import mp, mpf, cos as mcos, sin as msin, pi as mpi
mp.dps = 50
q = 12289
W, F, TF = 64, 42, 62
M64 = (1 << 64) - 1

# ------------------------------------------------------------------ parameters
def brev(k, bits):
    r = 0
    for _ in range(bits):
        r = (r << 1) | (k & 1); k >>= 1
    return r
def sigmin_of(n, eps_inv=2.0**36.5):
    return (1/math.pi)*math.sqrt(math.log(2*n*(1+eps_inv))/2)
def sigma_sig(n):  # calibrated on Falcon-512 (165.7366171829776)
    return sigmin_of(n) * 1.17*math.sqrt(q) * (165.7366171829776/(sigmin_of(512)*1.17*math.sqrt(q)))
def sigmin(n): return sigmin_of(n)*(1.2778336969128337/sigmin_of(512))
def beta2(n): return int((1.1*sigma_sig(n))**2*2*n)

# ------------------------------------------------------------------ twiddles / FFT (float and fixed)
_gm_cache = {}
def GMf(n):
    if n not in _gm_cache:
        lg = n.bit_length()-1
        _gm_cache[n] = [complex(math.cos(math.pi*brev(k,lg)/n), math.sin(math.pi*brev(k,lg)/n)) for k in range(n)]
    return _gm_cache[n]
_gmx_cache = {}
def GMx(n):  # Q2.62 pairs, computed at 50 digits
    if n not in _gmx_cache:
        lg = n.bit_length()-1; out = []
        for k in range(n):
            a = mpi*brev(k,lg)/n
            out.append((int(mp.nint(mcos(a)*2**62)), int(mp.nint(msin(a)*2**62))))
        _gmx_cache[n] = out
    return _gmx_cache[n]

def fft(f):
    n = len(f); m = n//2; a = [complex(f[j], f[j+m]) for j in range(m)]
    if m == 1: return a
    GM = GMf(n); t = m; mm = 2
    while t > 1:
        ht = t//2; hm = mm//2
        for i1 in range(hm):
            s = GM[mm+i1]; j1 = i1*t
            for j in range(j1, j1+ht):
                x = a[j]; y = a[j+ht]*s; a[j] = x+y; a[j+ht] = x-y
        t = ht; mm *= 2
    return a
def ifft(a):
    m = len(a); n = 2*m; a = list(a)
    if m > 1:
        GM = GMf(n); L = m.bit_length()-1
        for s in reversed(range(L)):
            t = m >> s; ht = t//2; hm = 1 << s; mm = 2*hm
            for i1 in range(hm):
                w = GM[mm+i1].conjugate(); j1 = i1*t
                for j in range(j1, j1+ht):
                    x = a[j]; y = a[j+ht]; a[j] = (x+y)/2; a[j+ht] = (x-y)*w/2
    return [z.real for z in a] + [z.imag for z in a]
def split_f(a, n):
    h = len(a)
    if h == 1: return [complex(a[0].real, 0)], [complex(a[0].imag, 0)]
    GM = GMf(n); f0 = []; f1 = []
    for u in range(h//2):
        x = a[2*u]; y = a[2*u+1]; t = GM[h+u]
        f0.append((x+y)/2); f1.append((x-y)*t.conjugate()/2)
    return f0, f1
def merge_f(f0, f1, n):
    h2 = len(f0)
    if h2 == 1 and n == 2: return [complex(f0[0].real, f1[0].real)]
    GM = GMf(n); a = []
    for u in range(h2):
        t = GM[2*h2+u]; a += [f0[u]+t*f1[u], f0[u]-t*f1[u]]
    return a
# NOTE: split/merge use the ring degree n of the *parent* polynomial (h = n/2 points); GM[h+u].

# ------------------------------------------------------------------ NTRUGen (software, float/bignum)
def pmul(a, b):
    n = len(a); r = [0]*n
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b):
            k = i+j
            if k < n: r[k] += x*y
            else: r[k-n] -= x*y
    return r
def field_norm(f):
    n = len(f); fm = [(-c if i & 1 else c) for i, c in enumerate(f)]
    p = pmul(f, fm); return p[0::2]
def lift(p): 
    r = [0]*(2*len(p)); r[0::2] = p; return r
def gconj(f): return [(-c if i & 1 else c) for i, c in enumerate(f)]
def xgcd(a, b):
    x0, x1, y0, y1 = 1, 0, 0, 1
    while b:
        qq, a, b = a//b, b, a % b
        x0, x1 = x1, x0-qq*x1; y0, y1 = y1, y0-qq*y1
    return a, x0, y0
def reduce_fg(f, g, Fp, Gp):
    n = len(f)
    bs = lambda L: max(abs(x) for x in L).bit_length()
    size = max(53, bs(f), bs(g))
    fa = fft([x >> (size-53) for x in f]); ga = fft([x >> (size-53) for x in g])
    den = [x*x.conjugate()+y*y.conjugate() for x, y in zip(fa, ga)]
    while True:
        Size = max(53, bs(Fp), bs(Gp))
        if Size < size: break
        Fa = fft([x >> (Size-53) for x in Fp]); Ga = fft([x >> (Size-53) for x in Gp])
        k = ifft([(A*x.conjugate()+B*y.conjugate())/d for A, B, x, y, d in zip(Fa, Ga, fa, ga, den)])
        k = [int(round(v)) for v in k]
        if not any(k): break
        fk = pmul(f, k); gk = pmul(g, k)
        for i in range(n):
            Fp[i] -= fk[i] << (Size-size); Gp[i] -= gk[i] << (Size-size)
    return Fp, Gp
def ntru_solve(f, g):
    n = len(f)
    if n == 1:
        d, u, v = xgcd(f[0], g[0])
        if d not in (1, -1): return None
        if d == -1: u, v = -u, -v
        return [-q*v], [q*u]
    r = ntru_solve(field_norm(f), field_norm(g))
    if r is None: return None
    Fp, Gp = r
    Fn = pmul(gconj(g), lift(Fp)); Gn = pmul(gconj(f), lift(Gp))
    return reduce_fg(f, g, Fn, Gn)

_ntt = {}
def ntt_mats(n):
    if n not in _ntt:
        gen = next(x for x in range(2, q) if all(pow(x, (q-1)//p, q) != 1 for p in (2, 3)))
        psi = pow(gen, (q-1)//(2*n), q); ipsi = pow(psi, q-2, q); ninv = pow(n, q-2, q)
        V = np.array([[pow(psi, (2*i+1)*j, q) for j in range(n)] for i in range(n)], dtype=np.int64)
        Vi = np.array([[ninv*pow(ipsi, (2*i+1)*j, q) % q for i in range(n)] for j in range(n)], dtype=np.int64)
        _ntt[n] = (V, Vi)
    return _ntt[n]
def mulq(a, b):
    n = len(a); V, Vi = ntt_mats(n)
    A = V @ (np.array(a, dtype=np.int64) % q) % q; B = V @ (np.array(b, dtype=np.int64) % q) % q
    return [int(x) for x in (Vi @ (A*B % q) % q)]
def divq(g, f):
    n = len(f); V, Vi = ntt_mats(n)
    A = V @ (np.array(g, dtype=np.int64) % q) % q; B = V @ (np.array(f, dtype=np.int64) % q) % q
    if any(int(x) == 0 for x in B): return None
    Bi = np.array([pow(int(x), q-2, q) for x in B], dtype=np.int64)
    return [int(x) for x in (Vi @ (A*Bi % q) % q)]

def keygen(n, rng):
    sd = 1.17*math.sqrt(q/(2*n))
    while True:
        f = [int(round(rng.gauss(0, sd))) for _ in range(n)]; g = [int(round(rng.gauss(0, sd))) for _ in range(n)]
        nf = sum(x*x for x in f)+sum(x*x for x in g)
        if nf > (1.17**2)*q*1.0: continue          # ||(f,g)|| <= 1.17 sqrt(q) (spec: ||(g,-f)||)
        ff, gg = fft(f), fft(g)
        gs2 = max(q*q*1.0/ (abs(a)**2+abs(b)**2)*(abs(a)**2+abs(b)**2)/ (abs(a)**2+abs(b)**2) if False else q*q/(abs(a)**2+abs(b)**2) for a, b in zip(ff, gg))
        if max(q*q/(abs(a)**2+abs(b)**2) for a, b in zip(ff, gg)) > (1.17**2)*q*1.0 *1.0 and False: continue
        if max(q/math.sqrt(abs(a)**2+abs(b)**2) for a, b in zip(ff, gg)) > 1.17*math.sqrt(q): continue
        h = divq(g, f)
        if h is None: continue
        r = ntru_solve(f, g)
        if r is None: continue
        Fp, Gp = r
        if max(abs(x) for x in Fp+Gp) > 127: continue
        chk = [a-b for a, b in zip(pmul(f, Gp), pmul(g, Fp))]
        if chk != [q]+[0]*(n-1): continue
        return dict(n=n, f=f, g=g, F=Fp, G=Gp, h=h)

# ------------------------------------------------------------------ ffLDL tree (float), then quantisation
def ffldl(g00, g01, g11, n):
    h = len(g00)
    l10 = [b.conjugate()/a for a, b in zip(g00, g01)]
    d11 = [c - l*b for c, l, b in zip(g11, l10, g01)]
    d00 = g00
    if h == 1:
        return dict(l10=l10, left=d00[0].real, right=d11[0].real)
    a0, a1 = split_f(d00, n); b0, b1 = split_f(d11, n)
    return dict(l10=l10, left=ffldl(a0, a1, a0, n//2), right=ffldl(b0, b1, b0, n//2))
def build_tree(sk):
    n = sk['n']; f, g, Fp, Gp = (fft(sk[k]) for k in ('f', 'g', 'F', 'G'))
    c = lambda x: x.conjugate()
    g00 = [a*c(a)+b*c(b) for a, b in zip(g, f)]
    g01 = [a*c(c_)+b*c(d) for a, c_, b, d in zip(g, Gp, f, Fp)]
    g11 = [a*c(a)+b*c(b) for a, b in zip(Gp, Fp)]
    T = ffldl(g00, g01, g11, n)
    sg = sigma_sig(n)
    def norm(t):
        if isinstance(t, dict): return dict(l10=t['l10'], left=norm(t['left']), right=norm(t['right']))
        return sg/math.sqrt(t)
    return norm(T)
LFRAC = 62
def quantise_tree(t, stats):
    if isinstance(t, dict):
        l = []
        for z in t['l10']:
            re, im = int(round(z.real*2**LFRAC)), int(round(z.imag*2**LFRAC))
            stats['maxl'] = max(stats['maxl'], abs(z))
            if not (-2**63 <= re < 2**63 and -2**63 <= im < 2**63): stats['ovf'] += 1
            l.append((sx(re, 64), sx(im, 64)))     # hardware wraps to 64 bits
        return dict(l10=l, left=quantise_tree(t['left'], stats), right=quantise_tree(t['right'], stats))
    stats['smin'] = min(stats['smin'], t); stats['smax'] = max(stats['smax'], t)
    return int(round(2**64/t))        # 1/sigma' in Q0.64  (unsigned, < 2^64)

# ------------------------------------------------------------------ SamplerZ integer model (mirror of samplerz.v)
T_CDT = [3024686241123004913674,1564742784480091954057,636254429462080897542,199560484645026482922,47667343854657281909,
 8595902006365044068,1163297957344668393,117656387352093662,8867391802663980,496969357462636,20680885154302,638331848993,
 14602316185,247426748,3104126,28824,198,1]
C0 = 2782968946271683606; LN2 = 49946518145322874; INVLN2 = 6653256548922161246
SIGMIN62 = 5892967794330279211
COEF = [6822431942,-110272142501,1264936312875,-12704218773933,114374961279448,-915016320376526,6405119293969450,
 -38430716792376592,192153584098310699,-768614336404393347,2305843009213688562,-4611686018427387837,4611686018427387904]
def sx(v, b):  # to signed b bits
    v &= (1 << b)-1; return v-(1 << b) if v >> (b-1) else v
class Rnd:
    def __init__(self, seed):
        self.buf = hashlib.shake_256(seed).digest(1 << 22); self.p = 0; self.words = 0
    def word(self):
        w = int.from_bytes(self.buf[self.p:self.p+18], 'big') & ((1 << 137)-1); self.p += 18; self.words += 1; return w
def samplerz(mu, isig, rnd, st=None):
    s_int = mu >> 42; r_frac = mu & ((1 << 42)-1)
    isig2 = (isig*isig) >> 64
    ccs = min((isig*SIGMIN62) >> 62, M64)
    it = 0
    while True:
        it += 1
        w = rnd.word(); u72 = w >> 65; b = (w >> 64) & 1; u64 = w & M64
        z0 = sum(1 for T in T_CDT if u72 < T)
        zz = z0+1 if b else -z0
        d = sx((zz << 42) - r_frac, 64)
        d2 = ((d*d) >> 42) & M64
        x1 = ((d2*isig2) >> 51) & M64
        x2 = ((z0*z0*C0) >> 8) & M64
        x = x1-x2 if x1 > x2 else 0
        sq = ((x*INVLN2) >> 118) & 0xFF
        rr0 = x - (((sq*LN2)) & ((1 << 65)-1))
        rr = (rr0+LN2) & M64 if rr0 < 0 else ((rr0-LN2) & M64 if rr0 >= LN2 else rr0 & M64)
        adj = sq-1 if rr0 < 0 else (sq+1 if rr0 >= LN2 else sq)
        se = 63 if adj > 63 else adj & 63
        r62 = (rr & ((1 << 56)-1)) << 6
        y = COEF[0]
        for k in range(1, 13): y = sx(COEF[k] + ((r62*y) >> 62), 64)
        yc = 0 if y < 0 else min(y, 1 << 62)
        acc = min((ccs*yc) >> 62, M64)
        if u64 < (acc >> se):
            if st is not None: st['iters'] += it; st['samples'] += 1
            return sx(zz + s_int, 32)

# ------------------------------------------------------------------ fixed-point butterflies (mirror of fxp_butterfly_ki.v)
class Ovf: flag = False
def chk(v, ovf):
    if not (-2**63 <= v < 2**63): ovf.flag = True
    return sx(v, 64)
def fwd_bf(A, Bv, w, ovf, TF=TF):
    P_re = w[0]*Bv[0]-w[1]*Bv[1]; P_im = w[0]*Bv[1]+w[1]*Bv[0]
    mr = (P_re + (1 << (TF-1))) >> TF; mi = (P_im + (1 << (TF-1))) >> TF
    for v in (mr, mi): chk(v, ovf)
    mr, mi = sx(mr, 64), sx(mi, 64)
    return ((chk(A[0]+mr, ovf), chk(A[1]+mi, ovf)), (chk(A[0]-mr, ovf), chk(A[1]-mi, ovf)))
def inv_bf(A, Bv, w, ovf):
    dr, di = A[0]-Bv[0], A[1]-Bv[1]
    if not (-2**63 <= dr < 2**63 and -2**63 <= di < 2**63): ovf.flag = True
    dr, di = sx(dr, 64), sx(di, 64)
    X = (((A[0]+Bv[0]+1) >> 1), ((A[1]+Bv[1]+1) >> 1))
    wr, wi = w[0], -w[1]
    Pr = wr*dr-wi*di; Pi = wr*di+wi*dr
    Y = ((Pr + (1 << TF)) >> (TF+1), (Pi + (1 << TF)) >> (TF+1))
    for v in (Y[0], Y[1]): chk(v, ovf)
    return (X, (sx(Y[0], 64), sx(Y[1], 64)))
def fft_fx(a, n, ovf):           # forward, schedule of fft_core (native: m = n/2 points)
    a = list(a); m = len(a); GM = GMx(n); t = m; mm = 2
    while t > 1:
        ht = t//2; hm = mm//2
        for i1 in range(hm):
            for j in range(i1*t, i1*t+ht):
                a[j], a[j+ht] = fwd_bf(a[j], a[j+ht], GM[mm+i1], ovf)
        t = ht; mm *= 2
    return a
def ifft_fx(a, n, ovf):
    a = list(a); m = len(a); GM = GMx(n); L = m.bit_length()-1
    for s in reversed(range(L)):
        t = m >> s; ht = t//2; hm = 1 << s; mm = 2*hm
        for i1 in range(hm):
            for j in range(i1*t, i1*t+ht):
                a[j], a[j+ht] = inv_bf(a[j], a[j+ht], GM[mm+i1], ovf)
    return a
def split_fx(a, n, ovf):
    h = len(a)
    if h == 1: return [(a[0][0], 0)], [(a[0][1], 0)]
    GM = GMx(n); f0 = []; f1 = []
    for u in range(h//2):
        X, Y = inv_bf(a[2*u], a[2*u+1], GM[h+u], ovf); f0.append(X); f1.append(Y)
    return f0, f1
def merge_fx(f0, f1, n, ovf):
    h2 = len(f0)
    if h2 == 1 and n == 2: return [(f0[0][0], f1[0][0])]
    GM = GMx(n); a = []
    for u in range(h2):
        X, Y = fwd_bf(f0[u], f1[u], GM[2*h2+u], ovf); a += [X, Y]
    return a
def to_fx(z): return (int(round(z.real*2**42)), int(round(z.imag*2**42)))

# ------------------------------------------------------------------ ffSampling (fixed-point, mirror of ffsampling.v) and float reference
def ffs_fx(t0, t1, T, n, rnd, ovf, st):
    if not isinstance(T, dict):
        return [(samplerz(t0[0][0], T, rnd, st), 0)], [(samplerz(t1[0][0], T, rnd, st), 0)]
    # leaf level: children are leaves
    t10, t11 = split_fx(t1, n, ovf)
    z10, z11 = ffs_fx(t10, t11, T['right'], n//2, rnd, ovf, st)
    z10 = [(a << 42, 0) if isinstance(T['right'], int) else (a, b) for a, b in z10] if False else z10
    z1 = merge_fx([(a[0] << 42, 0) if isinstance(T['right'], int) else a for a in z10],
                  [(a[0] << 42, 0) if isinstance(T['right'], int) else a for a in z11], n, ovf)
    t0p = []
    for A, B, Z, w in zip(t0, t1, z1, T['l10']):
        dre, dim = B[0]-Z[0], B[1]-Z[1]
        if not (-2**63 <= dre < 2**63 and -2**63 <= dim < 2**63): ovf.flag = True
        t0p.append(fwd_bf(A, (sx(dre, 64), sx(dim, 64)), w, ovf, LFRAC)[0])
    t00, t01 = split_fx(t0p, n, ovf)
    z00, z01 = ffs_fx(t00, t01, T['left'], n//2, rnd, ovf, st)
    z0 = merge_fx([(a[0] << 42, 0) if isinstance(T['left'], int) else a for a in z00],
                  [(a[0] << 42, 0) if isinstance(T['left'], int) else a for a in z01], n, ovf)
    return z0, z1

# ================================================================== clean overrides / remaining flow
_SIG = {512: (165.7366171829776, 1.2778336969128337, 34034726), 1024: (168.388571447, 1.298280334344292, 70265242)}
def sigma_sig(n):
    if n in _SIG: return _SIG[n][0]
    return sigmin_of(n)*1.17*math.sqrt(q)*(165.7366171829776/(sigmin_of(512)*1.17*math.sqrt(q)))
def sigmin(n): return _SIG[n][1] if n in _SIG else sigmin_of(n)*(1.2778336969128337/sigmin_of(512))
def beta2(n): return _SIG[n][2] if n in _SIG else int((1.1*sigma_sig(n))**2*2*n)

def keygen(n, rng):
    sd = 1.17*math.sqrt(q/(2*n))
    while True:
        f = [int(round(rng.gauss(0, sd))) for _ in range(n)]; g = [int(round(rng.gauss(0, sd))) for _ in range(n)]
        if sum(x*x for x in f)+sum(x*x for x in g) > 1.17**2*q: continue
        ff, gg = fft(f), fft(g)
        if (q*q/(n//2))*sum(1/(abs(a)**2+abs(b)**2) for a, b in zip(ff, gg)) > 1.17**2*q: continue
        h = divq(g, f)
        if h is None: continue
        r = ntru_solve(f, g)
        if r is None: continue
        Fp, Gp = r
        if max(abs(x) for x in Fp+Gp) > 127: continue
        if [a-b for a, b in zip(pmul(f, Gp), pmul(g, Fp))] != [q]+[0]*(n-1): continue
        return dict(n=n, f=f, g=g, F=Fp, G=Gp, h=h)

def ffs_fx(t0, t1, T, n, rnd, ovf, st):
    if not isinstance(T, dict):      # leaf: two samples with the same sigma (z0 first, then z1)
        return [(samplerz(t0[0][0], T, rnd, st), 0)], [(samplerz(t1[0][0], T, rnd, st), 0)]
    lift_ = lambda zs, leaf: [(a[0] << 42, 0) for a in zs] if leaf else zs
    t10, t11 = split_fx(t1, n, ovf)
    z10, z11 = ffs_fx(t10, t11, T['right'], n//2, rnd, ovf, st)
    z1 = merge_fx(lift_(z10, not isinstance(T['right'], dict)), lift_(z11, not isinstance(T['right'], dict)), n, ovf)
    t0p = []
    for A, B, Z, w in zip(t0, t1, z1, T['l10']):
        dre, dim = B[0]-Z[0], B[1]-Z[1]
        if not (-2**63 <= dre < 2**63 and -2**63 <= dim < 2**63): ovf.flag = True
        t0p.append(fwd_bf(A, (sx(dre, 64), sx(dim, 64)), w, ovf, LFRAC)[0])
    t00, t01 = split_fx(t0p, n, ovf)
    z00, z01 = ffs_fx(t00, t01, T['left'], n//2, rnd, ovf, st)
    z0 = merge_fx(lift_(z00, not isinstance(T['left'], dict)), lift_(z01, not isinstance(T['left'], dict)), n, ovf)
    return z0, z1

def isleaf(T): return not isinstance(T, dict)
def ffs_float(t0, t1, T, n, rnd, st):   # float64 reference, same integer sampler, centres rounded to Q22.42, sigma from the quantised 1/sigma'
    if isleaf(T):
        return [complex(samplerz(int(round(t0[0].real*2**42)), T, rnd, st))], [complex(samplerz(int(round(t1[0].real*2**42)), T, rnd, st))]
    t10, t11 = split_f(t1, n)
    z10, z11 = ffs_float(t10, t11, T['right'], n//2, rnd, st)
    z1 = merge_f(z10, z11, n)
    t0p = [a + (b-z)*l for a, b, z, l in zip(t0, t1, z1, T['l10'])]
    t00, t01 = split_f(t0p, n)
    z00, z01 = ffs_float(t00, t01, T['left'], n//2, rnd, st)
    return merge_f(z00, z01, n), z1

# ------------------------------------------------------------------ hash-to-point, encoding, verification (spec)
def hash_to_point(nonce_msg, n):
    buf = hashlib.shake_256(nonce_msg).digest(16*n+64); c = []; p = 0
    while len(c) < n:
        t = (buf[p] << 8) | buf[p+1]; p += 2
        if t < 5*q: c.append(t % q)
    return c
def compress(s, nbytes):
    bits = []
    for v in s:
        a = abs(v); bits.append(1 if v < 0 else 0)
        bits += [(a >> i) & 1 for i in range(6, -1, -1)] + [0]*(a >> 7) + [1]
    if len(bits) > 8*nbytes: return None
    bits += [0]*(8*nbytes-len(bits))
    return bytes(int(''.join(map(str, bits[i:i+8])), 2) for i in range(0, len(bits), 8))
def decompress(b, n):
    bits = ''.join(f'{x:08b}' for x in b); p = 0; s = []
    for _ in range(n):
        if p+8 > len(bits): return None
        sg = bits[p]; lo = int(bits[p+1:p+8], 2); p += 8; k = 0
        while True:
            if p >= len(bits): return None
            if bits[p] == '1': p += 1; break
            k += 1; p += 1
            if k > 15: return None
        v = (k << 7) | lo
        if sg == '1' and v == 0: return None
        if v > 2047: return None
        s.append(-v if sg == '1' else v)
    if any(ch == '1' for ch in bits[p:]): return None
    return s
def sig_nbytes(n): return {512: 666, 1024: 1280}.get(n, 41+int(1.5*n)+8)
def verify(pk_h, msg, sig, n):
    lg = n.bit_length()-1
    if len(sig) != sig_nbytes(n) or sig[0] != 0x30+lg: return False
    nonce = sig[1:41]; s2 = decompress(sig[41:], n)
    if s2 is None: return False
    c = hash_to_point(nonce+msg, n)
    hs2 = mulq(s2, pk_h)
    s1 = [((ci-x+q//2) % q)-q//2 for ci, x in zip(c, hs2)]
    return sum(x*x for x in s1)+sum(x*x for x in s2) <= beta2(n)

# ------------------------------------------------------------------ complete signing flow around the fixed-point datapath
SC = 11   # FFT(f),FFT(g),FFT(F),FFT(G) are loaded divided by 2^SC so that |w| < 2 (Q2.62)
class Signer:
    def __init__(self, sk):
        self.sk = sk; n = self.n = sk['n']; self.m = n//2
        self.tree_f = build_tree(sk); self.stats = dict(maxl=0.0, ovf=0, smin=9e9, smax=0.0)
        self.tree_x = quantise_tree(self.tree_f, self.stats)
        Fs = {k: fft(sk[k]) for k in ('f', 'g', 'F', 'G')}
        self.maxfft = max(abs(z) for v in Fs.values() for z in v)
        qz = lambda z, s: (int(round(z.real*s*2**62)), int(round(z.imag*s*2**62)))
        self.wt0 = [qz(z, -1/q) for z in Fs['F']]; self.wt1 = [qz(z, 1/q) for z in Fs['f']]
        k = 2.0**-SC
        self.wf = [qz(z, -k) for z in Fs['f']]; self.wF = [qz(z, -k) for z in Fs['F']]   # s2' = -(x0 f + x1 F)/2^SC
        self.wg = [qz(z, k) for z in Fs['g']]; self.wG = [qz(z, k) for z in Fs['G']]     # s1' =  (x0 g + x1 G)/2^SC
    def sign_once(self, msg, nonce, rnd, ovf, st):
        n, m = self.n, self.m
        c = hash_to_point(nonce+msg, n)
        C = fft_fx([(c[j] << 42, c[j+m] << 42) for j in range(m)], n, ovf)
        zero = (0, 0)
        t0 = [fwd_bf(zero, C[j], self.wt0[j], ovf)[0] for j in range(m)]
        t1 = [fwd_bf(zero, C[j], self.wt1[j], ovf)[0] for j in range(m)]
        z0, z1 = ffs_fx(t0, t1, self.tree_x, n, rnd, ovf, st)
        x0 = [(sx(a[0]-b[0], 64), sx(a[1]-b[1], 64)) for a, b in zip(t0, z0)]
        x1 = [(sx(a[0]-b[0], 64), sx(a[1]-b[1], 64)) for a, b in zip(t1, z1)]
        mac = lambda wa, wb: [fwd_bf(fwd_bf(zero, x0[j], wa[j], ovf)[0], x1[j], wb[j], ovf)[0] for j in range(m)]
        S2 = ifft_fx(mac(self.wf, self.wF), n, ovf); S1 = ifft_fx(mac(self.wg, self.wG), n, ovf)
        rd = lambda r: (r + (1 << (42-SC-1))) >> (42-SC)       # Q.(42-SC) -> integer
        s2 = [rd(a[0]) for a in S2]+[rd(a[1]) for a in S2]; s1 = [rd(a[0]) for a in S1]+[rd(a[1]) for a in S1]
        return c, s1, s2, z0, z1
    def sign(self, msg, seed):
        n = self.n; rnd = Rnd(seed+b'rnd'); ovf = Ovf(); st = dict(iters=0, samples=0, tries=0)
        rng = random.Random(seed); 
        while True:
            st['tries'] += 1
            nonce = bytes(rng.getrandbits(8) for _ in range(40))
            c, s1, s2, z0, z1 = self.sign_once(msg, nonce, rnd, ovf, st)
            if sum(x*x for x in s1)+sum(x*x for x in s2) > beta2(n): continue
            comp = compress(s2, sig_nbytes(n)-41)
            if comp is None: continue
            self.last = dict(c=c, s1=s1, s2=s2, ovf=ovf.flag, st=st)
            return bytes([0x30+n.bit_length()-1])+nonce+comp


# ------------------------------------------------------------------ centred hash target (Q22.42 range) and exact constants
from mpmath import mpc
def fft_mp(f):
    n = len(f); m = n//2; lg = n.bit_length()-1
    a = [mpc(f[j], f[j+m]) for j in range(m)]
    if m == 1: return a
    GM = [mpc(mcos(mpi*brev(k, lg)/n), msin(mpi*brev(k, lg)/n)) for k in range(n)]
    t = m; mm = 2
    while t > 1:
        ht = t//2; hm = mm//2
        for i1 in range(hm):
            sw = GM[mm+i1]
            for j in range(i1*t, i1*t+ht):
                x = a[j]; y = a[j+ht]*sw; a[j] = x+y; a[j+ht] = x-y
        t = ht; mm *= 2
    return a
CB = 6144    # c is centred (c - CB) before the FFT; CB*FFT(1+x+..+x^(n-1)) is added back inside the pointwise MAC

class Signer2(Signer):
    def __init__(self, sk):
        super().__init__(sk); n = self.n; m = self.m
        qzm = lambda z: (int(mp.nint(z.real*2**62)), int(mp.nint(z.imag*2**62)))
        Fm = {k: fft_mp(sk[k]) for k in ('f', 'F')}; Um = fft_mp([1]*n)
        self.wt0 = [qzm(-z/q) for z in Fm['F']]; self.wt1 = [qzm(z/q) for z in Fm['f']]
        tau = lambda w, u: tuple(int(mp.nint(v*2**42)) for v in ((mpf(w[0])*u.real-mpf(w[1])*u.imag)/2**62*CB, (mpf(w[0])*u.imag+mpf(w[1])*u.real)/2**62*CB))
        self.tau0 = [tau(w, u) for w, u in zip(self.wt0, Um)]; self.tau1 = [tau(w, u) for w, u in zip(self.wt1, Um)]
    def sign_once(self, msg, nonce, rnd, ovf, st):
        n, m = self.n, self.m
        c = hash_to_point(nonce+msg, n)
        C = fft_fx([((c[j]-CB) << 42, (c[j+m]-CB) << 42) for j in range(m)], n, ovf)
        st['maxC'] = max(st.get('maxC', 0), max(max(abs(a), abs(b)) for a, b in C))
        t0 = [fwd_bf(self.tau0[j], C[j], self.wt0[j], ovf)[0] for j in range(m)]
        t1 = [fwd_bf(self.tau1[j], C[j], self.wt1[j], ovf)[0] for j in range(m)]
        z0, z1 = ffs_fx(t0, t1, self.tree_x, n, rnd, ovf, st)
        zero = (0, 0)
        x0 = [(sx(a[0]-b[0], 64), sx(a[1]-b[1], 64)) for a, b in zip(t0, z0)]
        x1 = [(sx(a[0]-b[0], 64), sx(a[1]-b[1], 64)) for a, b in zip(t1, z1)]
        mac = lambda wa, wb: [fwd_bf(fwd_bf(zero, x0[j], wa[j], ovf)[0], x1[j], wb[j], ovf)[0] for j in range(m)]
        S2 = ifft_fx(mac(self.wf, self.wF), n, ovf); S1 = ifft_fx(mac(self.wg, self.wG), n, ovf)
        rd = lambda r: (r + (1 << (42-SC-1))) >> (42-SC)
        s2 = [rd(a[0]) for a in S2]+[rd(a[1]) for a in S2]; s1 = [rd(a[0]) for a in S1]+[rd(a[1]) for a in S1]
        return c, s1, s2, z0, z1
    def sign(self, msg, seed, maxtries=40):
        n = self.n; rnd = Rnd(seed+b'rnd'); ovf = Ovf(); st = dict(iters=0, samples=0, tries=0)
        rng = random.Random(seed)
        while st['tries'] < maxtries:
            st['tries'] += 1
            nonce = bytes(rng.getrandbits(8) for _ in range(40))
            c, s1, s2, z0, z1 = self.sign_once(msg, nonce, rnd, ovf, st)
            self.last_norm = sum(x*x for x in s1)+sum(x*x for x in s2)
            if self.last_norm > beta2(n): continue
            comp = compress(s2, sig_nbytes(n)-41)
            if comp is None: continue
            self.last = dict(c=c, s1=s1, s2=s2, ovf=ovf.flag, st=st)
            return bytes([0x30+n.bit_length()-1])+nonce+comp
        self.last = dict(c=None, s1=None, s2=None, ovf=ovf.flag, st=st); return None
