from pathlib import Path
import numpy as np, pandas as pd
def expit(x): return 1/(1+np.exp(-np.clip(x,-700,700)))

import argparse
parser = argparse.ArgumentParser()
parser.add_argument("external_workbook", type=Path)
parser.add_argument("primary_results", type=Path)
parser.add_argument("output_directory", type=Path)
args = parser.parse_args()
formal = args.primary_results
out = args.output_directory
out.mkdir(parents=True, exist_ok=True)
d = pd.read_excel(args.external_workbook)
d.columns=d.columns.str.lower().str.strip()
y=d.rename(columns={'k-p':'kp'}).kp.to_numpy(float)
X=np.column_stack([np.ones(len(y)),d[['day','crp','surgery','cholecystitis']]])
lp=X@pd.read_csv(formal/'original_model_coefficients.csv').Coefficient
assert len(y)==202 and y.sum()==131 and np.allclose(lp,pd.read_csv(formal/'external_predictions.csv').lp)
X[:,1:3]/=[20,100]
n=len(y)
rng=np.random.default_rng(20261204)
def fit(w,Z,offset=0):
    b=np.zeros((len(w),Z.shape[-1]))
    for _ in range(75):
        p=expit((Z*b[:,None,:]).sum(-1)+offset)
        g=((w*(y-p))[:,:,None]*Z).sum(1)
        H=np.einsum('bni,bn,bnj->bij',np.broadcast_to(Z,(len(w),n,Z.shape[-1])),w*p*(1-p),np.broadcast_to(Z,(len(w),n,Z.shape[-1])))
        step=(np.linalg.pinv(H,hermitian=True,rcond=1e-13)@g[:,:,None])[:,:,0]
        b+=step
        if np.max(abs(step))<1e-7:break
    bad=(np.max(abs(step),axis=1)>1e-7)|(np.max(abs(b),axis=1)>25)|(np.linalg.matrix_rank(H)<Z.shape[-1]); b[bad]=np.nan
    return (Z*b[:,None,:]).sum(-1)+offset,b
def evalset(w,test):
    ans=[]
    one=np.ones((1,n,1))
    for Z,offset in [(one,lp),(np.column_stack([np.ones(n),lp])[None,:,:],0),(X[None,:,:],0)]:
        s,b=fit(w,Z,offset)
        pair=[]
        for v in [w,test]:
            v=np.broadcast_to(v,w.shape)
            ix=np.argsort(s,axis=1); pos=np.take_along_axis(v*y,ix,1); neg=np.take_along_axis(v*(1-y),ix,1)
            # Exact ties: weighted rank calculated in groups
            ordered=np.take_along_axis(s,ix,1)
            k=np.arange(n)[None,:]; first=np.maximum.accumulate(np.where(np.diff(ordered,prepend=-np.inf)!=0,k,0),1)
            last=np.minimum.accumulate(np.where(np.diff(ordered,append=np.inf)!=0,k,n-1)[:,::-1],1)[:,::-1]
            cum=neg.cumsum(1); mid=(np.take_along_axis(cum-neg,first,1)+np.take_along_axis(cum,last,1))/2
            auc=(pos*mid).sum(1)/(pos.sum(1)*neg.sum(1))
            _,cal=fit(v,np.stack([np.ones_like(s),np.nan_to_num(s)],-1)); auc[~np.isfinite(s[:,0])]=np.nan
            pair.append(np.stack([auc,(v*(expit(s)-y)**2).sum(1)/n,cal[:,1]],1))
        ans.append(pair)
    return np.array(ans).transpose(1,2,0,3)
def corrected(v,B):
    app=evalset(v,v)[0,0]; dif=[]
    for j in range(0,B,50):
        w=rng.multinomial(n,v[0]/n,size=min(50,B-j))
        a,t=evalset(w,v);dif.extend(a-t)
    return np.stack([app,app-np.nanmean(dif,axis=0)])
v=np.ones((1,n))
point=corrected(v,1000)
draws=[]
for i in range(1000):
    draws.append(corrected(rng.multinomial(n,v[0]/n,size=1),100))
lo,hi=np.nanquantile(draws,[.025,.975],axis=0)
prev=pd.read_csv(formal/'performance_with_95CI.csv').set_index('Metric')
rows=[]
for metric in ['AUC','Brier_score','Calibration_slope']:
    r=prev.loc[metric]; rows.append(['Original','External',metric,r.External,r.External_CI_lower,r.External_CI_upper])
for i,m in enumerate(['Intercept only','Logistic recalibration','Full revision']):
    for j,e in enumerate(['Apparent','Optimism-corrected']):
        for k,metric in enumerate(['AUC','Brier_score','Calibration_slope']):
            p,l,h=[a[j,i,k] for a in [point,lo,hi]]
            if j==0 and i>0 and k==2:l=h=np.nan
            rows.append([m,e,metric,p,l,h])
df=pd.DataFrame(rows,columns=['Model','Evaluation','Metric','Estimate','Lower','Upper'])
df.to_csv(out/'S11.csv',index=False)
print(df.to_string(index=False))


