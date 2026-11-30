import json,os,glob,math
def M(a):
 a=sorted(a);n=len(a);return a[n//2]if n&1 else(a[n//2-1]+a[n//2])/2
def F(n,sx,sy,xx,xy,yy):
 d=n*xx-sx*sx
 if d<=1e-12:return yy-sy*sy/n,0,sy/n
 s=(n*xy-sx*sy)/d;c=(sy-s*sx)/n
 return yy-c*sy-s*xy,s,c
def C(t,v):
 y=[math.log10(x)for x in v];n=len(y);m=M(y)
 E={i for i in range(n)if y[i]<m-.45}
 z=sorted(y);g=0;b=-1
 for i in range(n-1):
  if z[i+1]-z[i]>g and i+1>=2 and n-i-1>=4:g=z[i+1]-z[i];b=i
 if b>=0 and g>=.3:
  w=[i for i in range(n)if y[i]<(z[b]+z[b+1])/2]
  if len(w)<=.55*n or M([v[i]for i in w])<.12:E|=set(w)
 k=list(range(n))
 if E and len(E)<n-3:
  w=sorted(E);h=[i for i in range(n)if i not in E]
  a=[t[i]for i in h];q=[t[i]for i in w]
  if min(a)<max(q) and max(a)>min(q)or M([v[i]for i in w])<.2 or len(w)<6 or(max(q)-min(q)if len(q)>1 else 0)<10:k=h
 a=[t[i]for i in k];y=[y[i]for i in k];A=len(a)
 if A<15 or a[-1]-a[0]<14:return"insufficient_data",None
 o=[1]*A
 for i in range(A):
  L=y[max(0,i-3):i];R=y[i+1:i+4]
  if len(L)>=2 and len(R)>=2:
   u,w=M(L),M(R)
   if abs(y[i]-u)>.35 and abs(y[i]-w)>.35 and abs(u-w)<.25:o[i]=0
 c=[a[i]for i in range(A)if o[i]];y=[y[i]for i in range(A)if o[i]];m=len(c)
 if m<15:return"insufficient_data",None
 d=sorted(abs(y[i+1]-y[i])for i in range(m-1))
 G=max(.015,1.4826*M(d)/1.4142)if d else.03
 B=5;nb=(m+B-1)//B;bm=[];bt=[]
 for b in range(nb):
  u=y[b*B:(b+1)*B];bm.append(M(u));bt.append(c[b*B])
 q=G/math.sqrt(B);h=max(.05,4*q)
 A=M(bm);p=max(range(nb),key=lambda b:bm[b])
 if p>=3:A=M(bm[:p])
 elif nb-p-3>=3:A=M(bm[p+3:])
 if bm[p]-A>h and 1<=p<=nb-3:
  e=M(bm[-2:])
  if e-A<max(.4*(bm[p]-A),2.5*G):
   l=max(0,p*B-5);r=min(m,(p+1)*B+5)
   ev=[i for i in range(l,r)if y[i]-A>h]
   if len(ev)>=5 and c[ev[-1]]-c[ev[0]]>=2:
    rn=[];u=[];g=0
    for i in range(m):
     if y[i]-A>h:u.append(i);g=0
     else:
      g+=1
      if g>2 and u:rn.append(u);u=[]
    if u:rn.append(u)
    bg=max((len(x)for x in rn),default=0);te=sum(len(x)for x in rn)
    if bg>=5 and bg>=.6*te:
     T=bm[p];md=(A+T)/2;ll=A+.25*(T-A);hl=A+.75*(T-A);f=None
     for i in range(max(0,p*B-10),m):
      if y[i]>=hl:f=i;break
     if f is None:f=p*B
     lb=None
     for i in range(f,max(-1,f-25),-1):
      if y[i]<=ll:lb=i;break
     return"spike_recovery",.5*(c[lb]+c[f])if lb is not None else c[f]
 P=[0.];Q=[0.];X=[0.];Y=[0.];Z=[0.]
 for x,yy in zip(bt,bm):
  P.append(P[-1]+x);Q.append(Q[-1]+yy);X.append(X[-1]+x*x);Y.append(Y[-1]+x*yy);Z.append(Z[-1]+yy*yy)
 def S(a,b):return b-a,P[b]-P[a],Q[b]-Q[a],X[b]-X[a],Y[b]-Y[a],Z[b]-Z[a]
 e1,_,_=F(*S(0,nb));bs=None
 for s in range(2,nb-1):
  e=F(*S(0,s))[0]+F(*S(s,nb))[0]
  if bs is None or e<bs[0]:bs=(e,s)
 if bs is None:return"no_change",None
 T,s=bs
 _,sl,ic=F(*S(0,s));_,sl2,ic2=F(*S(s,nb))
 pi=s*B;pn=m-pi;ps=c[-1]-c[pi]if pn else 0
 gn=(e1-T)/e1 if e1>1e-12 else 0
 pf=M(bm[s:min(nb,s+3)])if nb-s>=1 else bm[-1];pl=M(bm[:s]);el=M(bm[-2:])
 cf=pn>=7 and ps>=14 and gn>.1 and(pf-pl>h or(el-pl>h and gn>.4))
 if not cf:
  if m>=12:
   bs2=M(y[:-8]);tl=y[-5:]
   if len(tl)>=2 and all(x-bs2>h for x in tl):
    f=None
    for i in range(m-5,m):
     if y[i]-bs2>h:f=i;break
    if f is not None and m-f<=5:
     pa=[x for x in a if x<c[f]];lp=pa[-1]if pa else c[f]
     if a[-1]-.5*(lp+c[f])<7:return"insufficient_data",None
  return"no_change",None
 pl=M(bm[:s]);po=M(bm[s:]);pk=max(bm[s:]);em=M(bm[-2:])
 hi=pl+max(h,.6*(pk-pl));lo=pl+.5*max(h,.6*(pk-pl));up=0;u=0;g=0
 for i in range(m):
  if y[i]>hi:u+=1;g=0
  elif y[i]<lo:
   g+=1
   if g>=5:
    if u>=5:up+=1
    u=0;g=0
  else:g=0
 if up>=2:return"no_change",None
 rc=em-pl<max(.4*(pk-pl),2.5*G) and pk-pl>h
 sp=0
 if rc:
  f=None
  for i in range(max(0,pi-25),m):
   if i+5<=m and M(y[i:i+5])-pl>h:f=i;break
  if f is not None:
   ev=[i for i in range(f,m)if y[i]-pl>h]
   if len(ev)>=5 and c[ev[-1]]-c[ev[0]]>=2:
    rn=[];u=[];g=0
    for i in range(f,m):
     if y[i]-pl>h:u.append(i);g=0
     else:
      g+=1
      if g>2 and u:rn.append(u);u=[]
    if u:rn.append(u)
    bg=max((len(x)for x in rn),default=0)
    if bg>=5 and bg>=.6*len(ev):sp=1
 def L2(xx,yy):
  mx=sum(xx)/len(xx);my=sum(yy)/len(yy);nu=sum((x-mx)*(z-my)for x,z in zip(xx,yy));de=sum((x-mx)**2 for x in xx);sl=nu/de if de else 0
  return sl,my-sl*mx
 b0=None
 for b in range(3,nb-3):
  a1,b1=L2(bt[b-3:b],bm[b-3:b]);a2,b2=L2(bt[b:b+3],bm[b:b+3]);sp2=bt[b+2]-bt[b];se=q*1.5/max(sp2,1)*math.sqrt(2)
  if a2-a1>max(.008,4*se) and a2>.010:
   if b2+a2*bt[b+2]-(b1+a1*bt[b+2])>max(h,.08):
    a3,b3=L2(bt[b-2:b+1],bm[b-2:b+1]);a4,b4=L2(bt[b+1:b+4],bm[b+1:b+4])
    if a4-a3>max(.008,4*se) and a4>.010:b0=b;break
 rs=0
 if b0 is not None and not sp:
  x2=bt[b0+2:];y2=bm[b0+2:]
  if len(x2)>=3:
   slx,_=L2(x2,y2)
   rs=slx*(x2[-1]-x2[0])>max(.12,5*G)
 if not rs and not sp:
  ct2=s+(nb-s)*2//3;x3=bt[ct2:];y3=bm[ct2:]
  if len(x3)>=3:
   slx,icx=L2(x3,y3)
   if slx*(x3[-1]-x3[0])>max(.12,5*G):rs=1;b0=None
 def ON(bst):
  T=pk if sp else po;md=(pl+T)/2;ll=pl+.25*(T-pl);hl=pl+.75*(T-pl);f=None
  for i in range(max(0,bst*B-10),m):
   if y[i]>=hl:f=i;break
  if f is None:f=bst*B
  lb=None
  for i in range(f,max(-1,f-25),-1):
   if y[i]<=ll:lb=i;break
  return .5*(c[lb]+c[f])if lb is not None else c[f]
 if sp:
  md=(pl+pk)/2;bs2=None
  for b in range(s,nb):
   if bm[b]>md and b+1<nb and bm[b+1]>md:bs2=b;break
  return"spike_recovery",ON(bs2 if bs2 is not None else s)
 if rs:
  if b0 is not None:return"sustained_rise",bt[b0]
  ct2=s+(nb-s)//3;ct3=s+2*(nb-s)//3;x3=bt[ct2:ct3];y3=bm[ct2:ct3]
  if len(x3)<3:
   ct2=s+(nb-s)*2//3;x3=bt[ct2:];y3=bm[ct2:]
  slx,icx=L2(x3,y3)
  if s>=6:
   a1=M(bm[:3]);t1=M(bt[:3]);a2=M(bm[s-3:s]);t2=M(bt[s-3:s]);slr=(a2-a1)/(t2-t1)if t2>t1 else 0;icr=a1-slr*t1
  else:slr,icr=sl,ic
  if abs(slx-slr)>1e-9:
   o=(icr-icx)/(slx-slr);o=min(max(o,bt[0]),bt[s])
  else:o=bt[s]
  return"sustained_rise",o
 md=(pl+po)/2;bs2=None
 for b in range(s,nb):
  if bm[b]>md and(b+1>=nb or bm[b+1]>md):bs2=b;break
 return"step_stable",ON(bs2 if bs2 is not None else s)
def R(i,o):
 d=json.load(open(i))
 try:l,oo=C(d['timestamps'],d['values'])
 except Exception:l,oo="no_change",None
 t=d['timestamps']
 if l in('sustained_rise','step_stable','spike_recovery'):oo=min(max(oo,t[0]),t[-1])
 json.dump({'label':l,'onset_time':round(oo,4)if oo is not None else None},open(o,'w'))
if __name__=='__main__':
 i=os.environ.get('MAKEFUN_INPUT_DIR','/input');o=os.environ.get('MAKEFUN_OUTPUT_DIR','/output');os.makedirs(o,exist_ok=True)
 for f in sorted(glob.glob(os.path.join(i,'*.in'))):
  R(f,os.path.join(o,os.path.basename(f)[:-3]+'.out'))
