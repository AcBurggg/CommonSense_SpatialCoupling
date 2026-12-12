# Entropy targets for the first message: y = Poi(mu_b) - Poi(mu_a) per counter (B\A minus A\B).
# H(y), H(y mod 8) = H0 + H1 + H2 (multilevel chain), H(y mod 4), per counter and in KB over l counters.
import math, sys
def pois(mu, K=60):
    p=[math.exp(-mu)]
    for i in range(1,K): p.append(p[-1]*mu/i)
    return p
def skellam(mb, ma):
    pb, pa = pois(mb), pois(ma); d={}
    for i,x in enumerate(pb):
        for j,z in enumerate(pa):
            d[i-j]=d.get(i-j,0)+x*z
    return d
def H(d): return -sum(p*math.log2(p) for p in d.values() if p>0)
def fold(d,q):
    o={}
    for y,p in d.items(): o[y%q]=o.get(y%q,0)+p
    return o
def run(k, ratio, dA=1000, dB=1000):
    l = ratio*(dA+dB); mb=k*dB/l; ma=k*dA/l
    d=skellam(mb,ma); h=H(d); h8=H(fold(d,8)); h4=H(fold(d,4)); h2=H(fold(d,2))
    return l, h, h8, h2, h4-h2, h8-h4, h4
if __name__=="__main__":
    dA=int(sys.argv[1]) if len(sys.argv)>1 else 1000; dB=int(sys.argv[2]) if len(sys.argv)>2 else 1000
    print("k ratio l | H(y) H(y%8) H0 H1 H2 bits/ctr | KB: H(y) H(y%8) H(y%4)")
    for k in [3,4,5,6,7]:
        for r in [3.0,3.5,4.0,4.5,5.0,5.5,6.0,6.5,7.0,7.5]:
            l,h,h8,h0,h1,h2,h4=run(k,r,dA,dB)
            print(f"{k} {r:.1f} {int(l)} | {h:.4f} {h8:.4f} {h0:.4f} {h1:.4f} {h2:.4f} | {l*h/8000:.3f} {l*h8/8000:.3f} {l*h4/8000:.3f}")
