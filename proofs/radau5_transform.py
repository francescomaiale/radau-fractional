"""Outward fixed-point interval check of A.11's EXACT normalized transform.
No solver trajectory; rounded literals are comparison data, never exact eigenvectors.
"""
from fractions import Fraction as F
from math import isqrt
import json
import sympy as sp
from ivr import R, ONE, tableau_interval
if not __debug__: raise RuntimeError('Do not use -O')
def sqrt(x):
    assert x.lo >= 0
    a=isqrt(x.lo*ONE); b=isqrt(x.hi*ONE)
    return R(a,b+(b*b<x.hi*ONE))
def det(a):
    if len(a)==1:return a[0][0]
    return sum(((-1)**j*a[0][j]*det([r[:j]+r[j+1:] for r in a[1:]]) for j in range(len(a))),R.q(0))
def inverse(a):
    d=det(a); assert d.pos() or d.neg()
    n=len(a)
    return [[(-1)**(i+j)*det([r[:i]+r[i+1:] for k,r in enumerate(a) if k!=j])/d for j in range(n)] for i in range(n)]
def mm(a,b):return [[sum((a[i][k]*b[k][j] for k in range(len(b))),R.q(0)) for j in range(len(b[0]))] for i in range(len(a))]
def cs(a,b):return (a[0]-b[0],a[1]-b[1])
def cm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cd(a,b):
    d=b[0]*b[0]+b[1]*b[1]
    return ((a[0]*b[0]+a[1]*b[1])/d,(a[1]*b[0]-a[0]*b[1])/d)
def solve2(b,r):
    d=cs(cm(b[0][0],b[1][1]),cm(b[0][1],b[1][0]))
    return [cd(cs(cm(r[0],b[1][1]),cm(b[0][1],r[1])),d),cd(cs(cm(b[0][0],r[1]),cm(r[0],b[1][0])),d)]
p=lambda x:x**3-9*x*x+36*x-60
lo,hi=F(3),F(4)
for _ in range(240):
    mid=(lo+hi)/2
    if p(mid)<0:lo=mid
    else:hi=mid
assert p(lo)<0<p(hi)
g=R.span(lo,hi); al=(9-g)/2; be=sqrt(60/g-al*al)
A=tableau_interval('radau',3); Ai=inverse(A); z=R.q(0)
t31=R.q(F('0.96604818261509293619'))
breal=[[(Ai[i][j]-(g if i==j else z),z) for j in range(2)] for i in range(2)]
v=solve2(breal,[(-Ai[i][2]*t31,z) for i in range(2)])
bcomplex=[[(Ai[i][j]-(al if i==j else z),be if i==j else z) for j in range(2)] for i in range(2)]
w=solve2(bcomplex,[(-Ai[i][2],z) for i in range(2)])
T=[[v[i][0],w[i][0],w[i][1]] for i in range(2)]+[[t31,R.q(1),z]]
assert det(T).pos() or det(T).neg()
Lambda=[[g,z,z],[z,al,-be],[z,be,al]]
AT=mm(Ai,T); TL=mm(T,Lambda)
assert all((AT[i][j]-TL[i][j]).lo<=0<=(AT[i][j]-TL[i][j]).hi for i in range(3) for j in range(3))
G=[[sqrt(A[2][i])*AT[i][j] for j in range(3)] for i in range(3)]
c1=sqrt(sum((G[i][0]*G[i][0] for i in range(3)),z))
a=sum((G[i][1]*G[i][1] for i in range(3)),z);d=sum((G[i][2]*G[i][2] for i in range(3)),z);b=sum((G[i][1]*G[i][2] for i in range(3)),z)
cc=sqrt((a+d+sqrt((a-d)*(a-d)+4*b*b))/2)
assert F(c1.hi,ONE)<F('1.3454') and F(cc.hi,ONE)<F('1.6266')
# Exact characteristic equation justifies the third row once the first two
# and the chosen normalization are solved; the interval pivots above are nonzero.
s6=sp.sqrt(6);x=sp.symbols('x')
As=sp.Matrix([[(88-7*s6)/360,(296-169*s6)/1800,(-2+3*s6)/225],[(296+169*s6)/1800,(88+7*s6)/360,(-2-3*s6)/225],[(16-s6)/36,(16+s6)/36,sp.Rational(1,9)]])
assert sp.simplify(As.inv().charpoly(x).as_expr()-(x**3-9*x*x+36*x-60))==0
assert sp.Poly(x**3-9*x*x+36*x-60,x).is_irreducible
out={'passed':True,'normalization':'real eigenvector third entry = exact 0.96604818261509293619; complex eigenvector for alpha-i beta third entry = 1; T=[v,Re w,Im w]', 'c1_interval_rational':[str(F(c1.lo,ONE)),str(F(c1.hi,ONE))],'cc_interval_rational':[str(F(cc.lo,ONE)),str(F(cc.hi,ONE))],'c1_display':float(c1),'cc_display':float(cc),'certified_upper_constants':['1.3454','1.6266'],'literal_scope':'Finite radau5.f literals approximate T; no floating-point residual-map enclosure asserted.'}
print(json.dumps(out,indent=2))
print('A11 EXACT TRANSFORM CONSTANTS CERTIFIED')
