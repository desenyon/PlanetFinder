"""Generate the evidence panel and the three-run scenario summary for Kepler-1618."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from kpair import dest as R
import batman
import numpy as np
import pandas as pd
names=['known','inner','outer']
labels=['Kepler-1618 b','11-day signal','18-day signal']
inks=['#5c6a7c','#126587','#06776d']
ink='#16283e'
def summarize():
    out=[]
    for name in names:
        for seed in [21,22,23]:
            path=R/f'{name}_1000000_{seed}.csv'
            a=pd.read_csv(path)
            assert np.isclose(a.prob.sum(),1.)
            target=a.prob[a.scenario.isin(['TP','PTP','DTP'])].sum()
            other=a.prob[a.scenario.isin(['NTP','BTP','STP'])].sum()
            eb=a.prob[a.scenario.str.contains('EB')].sum()
            near=a.prob[a.scenario.str.startswith('N')].sum()
            assert np.isclose(target+other+eb,1.)
            out.append([name,seed,1-target,near,target,other,eb])
    f=pd.DataFrame(out,columns='key seed fpp nfpp target other_planet binary'.split())
    f.to_csv(R/'validation.csv',index=False)
    return f
def model(v,x):
    z=batman.TransitParams()
    z.t0=0.;z.per=v.p;z.a=4.2083*1.41**(1/3)*v.p**(2/3)/1.65
    z.limb_dark="quadratic";z.u=[.32,.28];z.ecc=0;z.w=90.;z.rp=v.k
    z.inc=np.degrees(np.arccos(v.b/z.a))
    return 1.e6*(batman.TransitModel(z,x/24,exp_time=.49043/24,supersample_factor=17).light_curve(z)-1)
if __name__=='__main__':
    stats=summarize()
    f=pd.read_csv(R/'fits.csv').query('rs==1.65').set_index('key')
    d=pd.read_csv(R/'direct.csv').query('order==1 and col=="SAP_FLUX"')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'axes.labelcolor':'#485e76','xtick.color':'#485e76','ytick.color':'#485e76','axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':'#c6d1dc','axes.titleweight':'bold','axes.titlelocation':'left','axes.titlepad':11})
    fig=plt.figure(figsize=(13,8),facecolor='white')
    g=fig.add_gridspec(2,3,left=.072,right=.976,bottom=.146,top=.77,height_ratios=[1.32,1],hspace=.65,wspace=.21)
    fig.text(.058,.94,'KEPLER   /   KIC 9412623                                         ONE KNOWN PLANET   •   TWO UNCONFIRMED SIGNALS',fontsize=10,color=inks[1],weight='bold')
    fig.text(.058,.874,'Two additional transit signals near Kepler-1618',fontsize=23,weight='bold')
    fig.text(.058,.834,'Each panel folds the same star’s light at a different period. Observations near overlapping transits are excluded.',fontsize=11,color=inks[0])
    for i,name in enumerate(names):
        a=fig.add_subplot(g[0,i])
        v=f.loc[name]
        color=inks[i]
        b=pd.read_csv(R/f'{name}_bins.csv')
        a.set_title(f'{labels[i]}   ·   {v.p:.4f} d',color=color,fontsize=12)
        a.axhline(0,color='#bdc8d5',lw=1)
        a.errorbar(b.x,b.y,b['sem'],fmt='o',color=color,ms=4,ecolor='#8daabe',elinewidth=1,zorder=3)
        x=np.linspace(-6.,6.,400)
        a.plot(x,model(v,x),color='#d17437',lw=2)
        a.set(ylim=(-145,93),xlim=(-6,6),xticks=[-6,-3,0,3,6],xlabel='Hours from fitted center')
        if i==0:a.set_ylabel('Relative flux (ppm)')
        else:a.set_yticklabels([])
        a.tick_params(length=0,pad=5)
        a=fig.add_subplot(g[1,i])
        if i==0:a.set_title('Depth at fixed timing',fontsize=12)
        for j,(part,title) in enumerate([('early','Q1–13'),('late','Q14–17'),('all','All quarters')]):
            r=d[(d.key==name)&(d.part==part)].iloc[0]
            a.errorbar(r.dep,2-j,xerr=r.err,fmt='o',color=color,capsize=3,lw=1.7)
            a.text(127,2-j,f'{r.dep:.0f} ± {r.err:.0f}',ha='right',va='center',size=9)
        a.axvline(0,color='#bacbda',lw=1)
        a.set(xlim=(-3,130),xticks=[0,25,50,75,100],yticks=[0,1,2],yticklabels=['All quarters','Q14–17','Q1–13'] if i==0 else [],ylim=(-.52,2.51),xlabel='Dip depth (ppm)')
        a.tick_params(length=0,pad=5)
    fig.text(.058,.053,'Top panels show 30-minute bins with standard errors and a circular transit fit in orange. Bottom panels use aperture flux and event-based errors.',size=9.5,color=inks[0])
    fig.text(.058,.025,'The two proposed periods were selected using Q1–13. Q14–17 were reserved for timing checks. The known planet is included as a comparison.',size=9.5,color=inks[0])
    fig.savefig(R/'kepler1618.png',dpi=170)
    fig.savefig(R/'preview.png',dpi=77)
