# Shared statistics for binary AD classification (used by 15_auc.py and 17_baseline.py)
import numpy as np, pandas as pd, scipy.stats as st, statsmodels.api as sm
from sklearn.model_selection import StratifiedKFold
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, roc_curve, average_precision_score, brier_score_loss

def delong(y,s1,s2=None):
    y=np.asarray(y); pos=y==1; neg=~pos
    def comp(s):
        X=s[pos]; Y=s[neg]; m,n=len(X),len(Y)
        allr=st.rankdata(np.r_[X,Y]); rx=st.rankdata(X); ry=st.rankdata(Y)
        auc=(allr[:m].sum()-m*(m+1)/2)/(m*n)
        return auc,(allr[:m]-rx)/n,1-(allr[m:]-ry)/m
    a1,v10a,v01a=comp(np.asarray(s1))
    if s2 is None:
        se=np.sqrt(np.var(v10a,ddof=1)/len(v10a)+np.var(v01a,ddof=1)/len(v01a))
        return a1,a1-1.96*se,a1+1.96*se,2*st.norm.sf(abs((a1-0.5)/se))
    a2,v10b,v01b=comp(np.asarray(s2))
    S=np.cov(np.vstack([v10a,v10b]))/len(v10a)+np.cov(np.vstack([v01a,v01b]))/len(v01a)
    se=np.sqrt(S[0,0]+S[1,1]-2*S[0,1]); d=a1-a2
    return d,d-1.96*se,d+1.96*se,2*st.norm.sf(abs(d/se))

def class_metrics(y,p):
    """Out-of-fold predicted probabilities -> discrimination + classification metrics (Youden-optimal cut)."""
    a,lo,hi,pv=delong(y,p)
    fpr,tpr,thr=roc_curve(y,p); k=np.argmax(tpr-fpr); cut=thr[k]
    yh=(p>=cut).astype(int); TP=((yh==1)&(y==1)).sum(); TN=((yh==0)&(y==0)).sum(); FP=((yh==1)&(y==0)).sum(); FN=((yh==0)&(y==1)).sum()
    sens=TP/(TP+FN); spec=TN/(TN+FP); ppv=TP/(TP+FP) if TP+FP else np.nan; npv=TN/(TN+FN) if TN+FN else np.nan
    return dict(AUC=a,AUC_lo=lo,AUC_hi=hi,AUC_p=pv,PR_AUC=average_precision_score(y,p),Brier=brier_score_loss(y,p),
                Youden_cut=cut,Sensitivity=sens,Specificity=spec,PPV=ppv,NPV=npv,Accuracy=(TP+TN)/len(y),
                Balanced_acc=(sens+spec)/2,F1=2*TP/(2*TP+FP+FN),TP=int(TP),TN=int(TN),FP=int(FP),FN=int(FN))

def logit_full(y,X):
    """Full-sample logistic model: OR (95% CI, p) per term + model fit statistics."""
    f=sm.Logit(y,sm.add_constant(X)).fit(disp=0); n=len(y)
    r2n=(1-np.exp(2*(f.llnull-f.llf)/n))/(1-np.exp(2*f.llnull/n))
    out=dict(LR_chi2=f.llr,LR_df=f.df_model,LR_p=f.llr_pvalue,McFadden_R2=f.prsquared,Nagelkerke_R2=r2n,AIC=f.aic,BIC=f.bic)
    ci=f.conf_int()
    for c in X.columns:
        out[f'OR_{c}']=np.exp(f.params[c]); out[f'ORlo_{c}']=np.exp(ci.loc[c,0]); out[f'ORhi_{c}']=np.exp(ci.loc[c,1])
        out[f'beta_{c}']=f.params[c]; out[f'SE_{c}']=f.bse[c]; out[f'p_{c}']=f.pvalues[c]
    return out

def cv_oof(d,y,cols,ths=None,seed=42,k=5):
    """5-fold stratified CV. If 'PRS' in cols, the PRS p-threshold is chosen inside each training fold."""
    skf=StratifiedKFold(k,shuffle=True,random_state=seed); oof=np.zeros(len(d)); fa=[]; chosen=[]
    for tr,te in skf.split(d,y):
        dd=d
        if 'PRS' in cols:
            aucs={t:abs(roc_auc_score(y[tr],d[t].values[tr])-0.5) for t in ths}; bt=max(aucs,key=aucs.get); chosen.append(bt)
            dd=d.assign(PRS=d[bt])
        lr=LogisticRegression(penalty=None,max_iter=5000).fit(dd.iloc[tr][cols],y[tr])
        p=lr.predict_proba(dd.iloc[te][cols])[:,1]; oof[te]=p; fa.append(roc_auc_score(y[te],p))
    return oof,fa,chosen

def run_model(name,d,y,cols,ths=None):
    oof,fa,ch=cv_oof(d,y,cols,ths)
    row=dict(model=name,terms='+'.join(cols),N=len(y),cases=int(y.sum()),controls=int((y==0).sum()))
    row.update(class_metrics(y,oof)); row.update(AUC_fold_mean=np.mean(fa),AUC_fold_sd=np.std(fa,ddof=1),AUC_folds=','.join(f'{a:.3f}' for a in fa))
    X=d[[c for c in cols if c!='PRS']]
    if 'PRS' in cols:
        best=max(set(ch),key=ch.count); X=d[[c for c in cols if c!='PRS']].assign(PRS=d[best]); row.update(thr_folds=','.join(ch),thr_full=best)
    row.update(logit_full(y,X))
    return row,oof
