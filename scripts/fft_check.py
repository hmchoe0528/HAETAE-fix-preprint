# Exact integer emulation of ref/src/fft.c, checked against the bound of Lemma 9 (Sec. 6.1).
import numpy as np, math, random
n=256
w=np.exp(-1j*np.pi*np.arange(256)/256)
RQ=[(int(round(65536*z.real)),int(round(65536*z.imag))) for z in w]
brv=[int(f"{t:08b}"[::-1],2) for t in range(256)]
def mulrnd16(x,y): return (x*y+(1<<15))>>16
def fft_fp(c):
    d=[None]*n
    for i in range(n): d[brv[i]]=(c[i]*RQ[i][0], c[i]*RQ[i][1])
    for r in range(1,9):
        m=1<<r; md2=m>>1
        for s0 in range(0,n,m):
            for k in range(md2):
                e=s0+k; o=e+md2; a,b=RQ[k<<(8-r+1)]; x,y=d[o]
                t=(mulrnd16(a,x)-mulrnd16(b,y), mulrnd16(a,y)+mulrnd16(b,x)); u=d[e]
                d[e]=(u[0]+t[0],u[1]+t[1]); d[o]=(u[0]-t[0],u[1]-t[1])
    return np.array([complex(x,y)/65536 for x,y in d])
def fft_ex(c):
    return np.array([sum(c[i]*np.exp(-1j*np.pi*i*(2*brvj+1)/256) for i in range(n)) for brvj in range(n)])
# index convention: find the permutation matching fp outputs to exact evaluation points
c0=[random.choice([-1,0,1]) for _ in range(n)]
F=fft_fp(c0); pts=[sum(c0[i]*np.exp(-1j*np.pi*i*(2*j+1)/256) for i in range(n)) for j in range(n)]
perm=[int(np.argmin([abs(F[k]-p) for p in pts])) for k in range(n)]
assert sorted(perm)==list(range(n))
W=np.array([[np.exp(-1j*np.pi*i*(2*perm[k]+1)/256) for i in range(n)] for k in range(n)])   # exact map
Linf=2**-8.45; rho=2**-9.52
worst={1:0.0,2:0.0}
for cb in (1,2):
    for _ in range(300):
        c=[random.randint(-cb,cb) for _ in range(n)]
        worst[cb]=max(worst[cb], np.abs(fft_fp(c)-W@np.array(c)).max())
    # adversarial: align signs with the quantization error of one output row
    Wq=np.array([fft_fp([1 if i==j else 0 for i in range(n)]) for j in range(n)]).T      # fp map on unit vectors
    Lm=Wq-W
    for k in range(0,n,8):
        for ph in np.exp(1j*np.linspace(0,np.pi,8,endpoint=False)):
            c=[cb*(1 if (Lm[k,i]*ph).real>=0 else -1) for i in range(n)]
            worst[cb]=max(worst[cb], np.abs(fft_fp(c)-W@np.array(c)).max())
    print(f"|c|<={cb}: max observed |fp - exact| = {worst[cb]:.5f}   lemma bound E_s = {Linf*cb+rho:.5f}   ->", "OK" if worst[cb]<=Linf*cb+rho else "VIOLATED")
print("measured ||L||_inf from unit vectors (includes rounding on unit inputs):", np.abs(Lm).sum(axis=1).max())
