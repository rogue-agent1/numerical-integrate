#!/usr/bin/env python3
"""Numerical integration: trapezoidal, Simpson's, Gauss-Legendre."""
import sys,math
def trapezoid(f,a,b,n=1000):
    h=(b-a)/n;s=f(a)+f(b)
    for i in range(1,n): s+=2*f(a+i*h)
    return s*h/2
def simpson(f,a,b,n=1000):
    if n%2: n+=1
    h=(b-a)/n;s=f(a)+f(b)
    for i in range(1,n):
        s+=(4 if i%2 else 2)*f(a+i*h)
    return s*h/3
def gauss_legendre(f,a,b,n=5):
    # 5-point GL
    nodes=[-0.9061798,-0.5384693,0,0.5384693,0.9061798]
    weights=[0.2369269,0.4786287,0.5688889,0.4786287,0.2369269]
    mid=(b+a)/2;half=(b-a)/2
    return half*sum(w*f(mid+half*x) for x,w in zip(nodes,weights))
def main():
    funcs=[("∫sin(x) [0,π]",math.sin,0,math.pi,2.0),
           ("∫x² [0,1]",lambda x:x**2,0,1,1/3),
           ("∫e^x [0,1]",math.exp,0,1,math.e-1)]
    for name,f,a,b,exact in funcs:
        t=trapezoid(f,a,b);s=simpson(f,a,b);g=gauss_legendre(f,a,b)
        print(f"{name} (exact={exact:.6f}):")
        print(f"  Trapezoid: {t:.6f} (err={abs(t-exact):.2e})")
        print(f"  Simpson:   {s:.6f} (err={abs(s-exact):.2e})")
        print(f"  Gauss-5pt: {g:.6f} (err={abs(g-exact):.2e})")
if __name__=="__main__": main()
