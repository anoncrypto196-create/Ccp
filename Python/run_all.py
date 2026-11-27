# run_all.py -- reproduces every number reported in the paper's new Section 5.10
import random, math, time, sys, json, ccp_sign_model as M
out = open('results.txt', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.write(s+'\n'); out.flush()
def run(n, L, nsig, keyseed):
    M.LFRAC = L; t = time.time()
    sk = M.keygen(n, random.Random(1234+n+keyseed)); S = M.Signer2(sk)
    ok = fail = tr = it = sm = ov = 0; mc = 0; sizes = []; ratios = []
    for i in range(nsig):
        msg = b'msg %d' % i; sig = S.sign(msg, b'seed %d' % i); st = S.last['st']; mc = max(mc, st.get('maxC', 0))
        if sig is None: fail += 1; continue
        ok += M.verify(sk['h'], msg, sig, n); tr += st['tries']; it += st['iters']; sm += st['samples']; ov += S.last['ovf']
        ratios.append(S.last_norm/(2*n*M.sigma_sig(n)**2))
    P('n=%d key#%d l10 Q%d.%d: max|l10|=%.2f  max|FFT(f,g,F,G)|=%.0f  l10 words out of range=%d  sigma\' in [%.3f,%.3f]' % (n, keyseed, 64-L, L, S.stats['maxl'], S.maxfft, S.stats['ovf'], S.stats['smin'], S.stats['smax']))
    P('   signatures verified by the Falcon verifier: %d/%d (no signature in 40 attempts: %d), datapath ovf flag raised: %d, attempts/sig %.2f, iters/sample %.3f' % (ok, nsig, fail, ov, tr/max(nsig-fail, 1), it/max(sm, 1)))
    if ratios: P('   ||(s1,s2)||^2/(2n sigma_sig^2): mean %.3f  max %.3f (bound beta^2/(2n sigma^2)=%.3f);  max|FFT(c-6144)|=2^%.2f (Q22.42 limit 2^21);  %.0fs' % (sum(ratios)/len(ratios), max(ratios), M.beta2(n)/(2*n*M.sigma_sig(n)**2), math.log2(max(mc, 1)/2**42), time.time()-t))
    return sk, S
P('== paper format Q2.62 for l10 (real key) =='); run(512, 62, 10, 0)
P('== Q6.58 for l10 =='); 
for n, ns, keys in ((16, 100, [0]), (64, 100, [0]), (128, 50, [0]), (512, 50, [0, 1, 2, 3, 4]), (1024, 20, [0, 1])):
    for k in keys: run(n, 58, ns, k)
# float64 cross-check of ffSampling on the real tree (same integer sampler, same random words)
M.LFRAC = 58; n = 512; sk = M.keygen(n, random.Random(1234+n)); S = M.Signer2(sk); m = n//2
def deq(T):
    if isinstance(T, dict): return dict(l10=[complex(a/2**58, b/2**58) for a, b in T['l10']], left=deq(T['left']), right=deq(T['right']))
    return T
Tf = deq(S.tree_x); same = tot = 0
for i in range(20):
    ovf = M.Ovf(); st = dict(iters=0, samples=0); c = M.hash_to_point(b'x%d' % i, n)
    C = M.fft_fx([((c[j]-M.CB) << 42, (c[j+m]-M.CB) << 42) for j in range(m)], n, ovf)
    t0 = [M.fwd_bf(S.tau0[j], C[j], S.wt0[j], ovf)[0] for j in range(m)]; t1 = [M.fwd_bf(S.tau1[j], C[j], S.wt1[j], ovf)[0] for j in range(m)]
    z0, z1 = M.ffs_fx(t0, t1, S.tree_x, n, M.Rnd(b'cc%d' % i), ovf, st)
    f0, f1 = M.ffs_float([complex(a/2**42, b/2**42) for a, b in t0], [complex(a/2**42, b/2**42) for a, b in t1], Tf, n, M.Rnd(b'cc%d' % i), dict(iters=0, samples=0))
    zi = lambda z: [round(v) for v in M.ifft([complex(a/2**42, b/2**42) for a, b in z])]
    zf = lambda z: [round(v) for v in M.ifft(z)]
    same += (zi(z0) == zf(f0)) and (zi(z1) == zf(f1)); tot += 1
P('float64 ffSampling vs fixed-point model on the real tree (n=512, same random words): identical integer vectors on %d/%d targets' % (same, tot))
