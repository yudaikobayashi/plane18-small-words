import pickle, sympy as sp
from math import comb
h,U,Aw=pickle.load(open('gleason_h.pkl','rb'))
ow=pickle.load(open('ow.pkl','rb'))
O=sp.symbols('o28 o32 o36 o40 o44 o48 o52 o56')
var=[h]+list(U)+list(O)
for w in (60,64):
    o=ow[w]; A=Aw[w//4]; e=sp.expand(A-o)
    for name,ex in (('A',A),('o',o),('e',e)):
        c0=ex.subs({v:0 for v in var})
        print(w,name,'const',c0,' coeffs:',[(str(v),float(ex.coeff(v))) for v in var if ex.coeff(v)!=0])
print('trivial bound C(343,11)/C(20,11)=',comb(343,11)/comb(20,11))
