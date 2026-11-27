# Python mirrors of the two NEW RTL blocks (shake256_h2p.v, sig_post.v), written to follow the Verilog line by line.
# They check the ALGORITHM against hashlib / the signing model; they do NOT check the Verilog text (no simulator available).
import hashlib, random, ccp_sign_model as M
M64 = (1 << 64)-1
RC = [0x1,0x8082,0x800000000000808A,0x8000000080008000,0x808B,0x80000001,0x8000000080008081,0x8000000000008009,0x8A,0x88,
      0x80008009,0x8000000A,0x8000808B,0x800000000000008B,0x8000000000008089,0x8000000000008003,0x8000000000008002,
      0x8000000000000080,0x800A,0x800000008000000A,0x8000000080008081,0x8000000000008080,0x80000001,0x8000000080008008]
RHO = [0,1,62,28,27, 36,44,6,55,20, 3,10,43,25,39, 41,45,15,21,8, 18,2,61,56,14]
rol = lambda x, r: x if r == 0 else ((x << r) | (x >> (64-r))) & M64
def kround(A, r):                       # same structure as function kround in shake256_h2p.v
    C = [A[x]^A[x+5]^A[x+10]^A[x+15]^A[x+20] for x in range(5)]
    D = [C[(x+4) % 5] ^ rol(C[(x+1) % 5], 1) for x in range(5)]
    A = [A[i] ^ D[i % 5] for i in range(25)]
    B = [0]*25
    for x in range(5):
        for y in range(5): B[y+5*((2*x+3*y) % 5)] = rol(A[x+5*y], RHO[x+5*y])
    A2 = [0]*25
    for y in range(5):
        for x in range(5): A2[x+5*y] = B[x+5*y] ^ (~B[(x+1) % 5+5*y] & B[(x+2) % 5+5*y]) & M64
    A2[0] ^= RC[r]; return A2
def h2p_mirror(data, n):                # FSM of shake256_h2p.v
    st = bytearray(200); st[:len(data)] = data; st[len(data)] ^= 0x1F; st[135] ^= 0x80
    out = []; first = True
    while True:
        A = [int.from_bytes(st[8*i:8*i+8], 'little') for i in range(25)]
        for r in range(24): A = kround(A, r)
        st = bytearray(b''.join(a.to_bytes(8, 'little') for a in A))
        bp = 0
        while True:
            t = (st[bp] << 8) | st[bp+1]
            if t < 61445:
                out.append(t - 4*M.q if t >= 4*M.q else t - 3*M.q if t >= 3*M.q else t - 2*M.q if t >= 2*M.q else t - M.q if t >= M.q else t)
                if len(out) == n: return out
            if bp == 134: break
            bp += 2
def post_mirror(s1raw, s2raw, SH, beta2, nmax):      # arithmetic of sig_post.v
    acc = 0; big = False; bad = False; buf = 0; bl = 0; out = []
    for a, b in zip(s1raw, s2raw):
        v1 = (a + (1 << (SH-1))) >> SH; v2 = (b + (1 << (SH-1))) >> SH
        big |= abs(v1) > 16383 or abs(v2) > 16383
        a2 = abs(v2); sg = 1 if v2 < 0 else 0; bad |= (abs(v2) > 16383 or a2 > 2047)
        k = (a2 >> 7) & 15; lo = a2 & 127; cl = 9+k
        cw = (sg << (8+k)) | (lo << (1+k)) | 1
        acc += v1*v1 + v2*v2
        buf = ((buf << cl) | cw) & ((1 << 48)-1); bl += cl
        while bl >= 8:
            out.append((buf >> (bl-8)) & 255); bl -= 8
    if bl: out.append((buf << (8-bl)) & 255)
    bad |= len(out) > nmax
    return out[:nmax], (not big) and acc <= beta2, not bad
rng = random.Random(7)
# 1) Keccak/SHAKE-256 + hash-to-point
for n in (16, 512, 1024):
    for L in (41, 60, 135):
        data = bytes(rng.getrandbits(8) for _ in range(L))
        assert h2p_mirror(data, n) == M.hash_to_point(data, n), (n, L)
print('shake256_h2p mirror == hashlib hash-to-point for n in (16,512,1024) and lengths 41/60/135: OK')
# 2) sig_post
SH = 31
for n in (512, 1024):
    for trial in range(200):
        s2 = [int(round(rng.gauss(0, 165))) for _ in range(n)]; s1 = [int(round(rng.gauss(0, 165))) for _ in range(n)]
        r1 = [(v << SH) + rng.randrange(-(1 << 30)+1, 1 << 30) for v in s1]; r2 = [(v << SH) + rng.randrange(-(1 << 30)+1, 1 << 30) for v in s2]
        nm = M.sig_nbytes(n)-41
        out, nok, cok = post_mirror(r1, r2, SH, M.beta2(n), nm)
        ref = M.compress(s2, nm)
        assert cok == (ref is not None), (n, trial)
        if ref is not None: assert bytes(out + [0]*(nm-len(out))) == ref
        assert nok == (sum(x*x for x in s1)+sum(x*x for x in s2) <= M.beta2(n))
print('sig_post mirror == compress()/norm test of the model (400 random vectors, n=512/1024): OK')
