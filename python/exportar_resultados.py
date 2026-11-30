"""Copia en Python del script MATLAB (mismos algoritmos) para generar resultados.js y
verificar los números sin MATLAB. Al correr proyecto11_colas.m, el resultados.js de MATLAB lo reemplaza."""
import numpy as np, json, csv
from scipy.integrate import solve_ivp
import os
AQUI=os.path.dirname(os.path.abspath(__file__))
rows=list(csv.DictReader(open(os.path.join(AQUI,"..","matlab","trafico_blackfriday.csv"))))
nombres=["Electronica","Moda","Hogar"]; tp=[10,14,20]; mu0=[250,150,100]; Bmax=[1400,1300,1250]; tau=[20,30,40]; g=[.20,.15,.10]
margen,rafaga,band,dt=2,25,2,1.0
def regresion(x,y):
    n=len(x);sx=sy=sxy=sxx=0
    for i in range(n): sx+=x[i];sy+=y[i];sxy+=x[i]*y[i];sxx+=x[i]**2
    m=(n*sxy-sx*sy)/(n*sxx-sx**2); b=(sy-m*sx)/n; yb=sy/n
    sse=sum((y[i]-(m*x[i]+b))**2 for i in range(n)); sst=sum((y[i]-yb)**2 for i in range(n)); return m,b,1-sse/sst
def escalon(a,b,c,F,t):
    disc=b*b-4*a*c; yp=F/c; z0=-yp; tol=1e-9*(b*b+4*abs(a*c))
    if disc>tol:
        r1=(-b+disc**.5)/(2*a); r2=(-b-disc**.5)/(2*a); C1=-r2*z0/(r1-r2); C2=r1*z0/(r1-r2); return yp+C1*np.exp(r1*t)+C2*np.exp(r2*t)
    if abs(disc)<=tol:
        r=-b/(2*a); return yp+(z0-r*z0*t)*np.exp(r*t)
    al=-b/(2*a); be=(-disc)**.5/(2*a); C2=-al*z0/be; return yp+np.exp(al*t)*(z0*np.cos(be*t)+C2*np.sin(be*t))
def asent(t,y,yp,bd):
    o=np.where(np.abs(y-yp)>bd/100*abs(yp))[0]; return float(t[o[-1]]) if len(o) else 0.0
def lam_por_paso(h,lam,tpk,N):
    hh=np.arange(N)*dt/3600; l=np.interp(hh,h,lam); l[(hh>=tpk)&(hh<tpk+0.5)]+=rafaga; return l
def simular(lamg,m0,B,ta,gg,d,modo):
    N=len(lamg); paso=int(60/dt); n=N//paso; q=0.0; mu=m0; perd=0.0; qmax=0.0; wmax=0.0
    Q=[];MU=[];L=[];TM=[]
    for i in range(N):
        lam=lamg[i]
        if modo==1: perd+=max(0,lam-m0)*dt
        elif modo==2:
            q=max(q+(lam-m0)*dt,0)
            if q>B: perd+=q-B; q=B
            mu=m0
        else:
            qd=lam-mu; mut=m0+gg*q+d*qd; q=max(q+qd*dt,0); mu=max(mu+(mut-mu)/ta*dt,0)
            if q>B: perd+=q-B; q=B
        qmax=max(qmax,q); wmax=max(wmax,q/max(mu,1e-9))
        if (i+1)%paso==0 and len(Q)<n: Q.append(round(q,2));MU.append(round(mu,2));L.append(round(lam,2));TM.append((i+1)*dt/60)
    return dict(t_min=TM,lambda_=L,q=Q,mu=MU,perdidos=perd,q_max=qmax,espera_max=wmax)
S=dict(config=dict(archivo="trafico_blackfriday.csv",margen_h=margen,rafaga=rafaga,banda_pct=band,dt=dt),tenants=[])
tt=np.arange(0,1201,1.0)
for k,nm in enumerate(nombres):
    r=[x for x in rows if x["tenant"]==nm]; h=np.array([float(x["hora"]) for x in r]); lam=np.array([float(x["msgs_por_s"]) for x in r])
    ven=np.where(h<=tp[k]-margen)[0]; m,b,R2=regresion(h[ven],lam[ven]); lamhat=m*tp[k]+b
    lampico=float(lam[np.where(h==tp[k])[0][0]]); F=lamhat-mu0[k]; yp=F/g[k]
    ds=np.round(np.arange(0,101)*0.1,1); zs=[];pk=[];ts=[];mejor=-1
    for j,d in enumerate(ds):
        bb=1+d; zs.append(bb/(2*(tau[k]*g[k])**.5)); y=escalon(tau[k],bb,g[k],F,tt); pk.append(float(y.max())); ts.append(asent(tt,y,yp,band))
        if pk[j]<=Bmax[k] and (mejor<0 or ts[j]<ts[mejor]): mejor=j
    dsel=float(ds[mejor]); lamg=lam_por_paso(h,lam,tp[k],86400)
    sims={nmm:simular(lamg,mu0[k],Bmax[k],tau[k],g[k],d,md) for nmm,d,md in (("api",0,1),("cola",0,2),("auto0",0,3),("auto_sel",dsel,3))}
    pf=np.polyfit(h[ven],lam[ven],1); bsel=1+dsel
    sol=solve_ivp(lambda t,Y:[Y[1],(F-bsel*Y[1]-g[k]*Y[0])/tau[k]],[0,1200],[0,0],rtol=1e-8,atol=1e-8,dense_output=True)
    to=np.linspace(0,1200,400); ya=escalon(tau[k],bsel,g[k],F,to); err_ode=float(np.max(np.abs(ya-sol.sol(to)[0]))/abs(yp)*100)
    def lim(s): s=dict(s); s["lambda"]=s.pop("lambda_"); return s
    full=lim(sims["cola"]); simd=dict(t_min=full["t_min"],lambda_=None)
    simd=dict(t_min=full["t_min"],**{"lambda":full["lambda"]})
    for nmm in sims:
        s=lim(sims[nmm]); s.pop("t_min"); s.pop("lambda"); simd[nmm]=s
    S["tenants"].append(dict(nombre=nm,hora=h.tolist(),lambda_=lam.tolist(),
        reg=dict(m=m,b=b,R2=R2,ventana_fin=tp[k]-margen,lambda_est=lamhat,lambda_pico_real=lampico,error_pico_pct=abs(lamhat-lampico)/lampico*100),
        modelo=dict(tp=tp[k],mu0=mu0[k],Bmax=Bmax[k],tau=tau[k],g=g[k],F=F,yp=yp,d_sel=dsel,zeta_sel=zs[mejor],pico_sel=pk[mejor],ts_sel=ts[mejor]),
        escaneo=dict(d=ds.tolist(),zeta=zs,pico=pk,ts=ts),sim=simd,
        validacion=dict(err_m_pct=abs(m-pf[0])/abs(pf[0])*100,err_b_pct=abs(b-pf[1])/abs(pf[1])*100,err_ode45_pct=err_ode)))
    print(nm,"m=%.3f b=%.2f R2=%.4f lamhat=%.1f F=%.1f yp=%.1f d=%.1f z=%.2f pico=%.0f ts=%.0f"%(m,b,R2,lamhat,F,yp,dsel,zs[mejor],pk[mejor],ts[mejor]),
      "| perd api/cola/a0/asel: %d/%d/%d/%d"%tuple(sims[x]["perdidos"] for x in ("api","cola","auto0","auto_sel")),"| ode err %.1e"%err_ode)
txt=json.dumps(S).replace('"lambda_":','"lambda":')
open(os.path.join(AQUI,"..","web","resultados.js"),"w").write("const RESULTADOS = "+txt+";\n"); print("ok",len(txt)//1024,"KB")
