"""Reproduce Figure 3 numerical panels from archived aggregate data."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
PKG=Path(__file__).resolve().parent.parent
P=PKG/'Data'
D=PKG/'figures'
D.mkdir(exist_ok=True)
m=pd.read_csv(P/'fixed_population_metrics.csv')
co=pd.read_csv(P/'reselected_cohort_metrics.csv')
# Four panels make the measurement/selection distinction explicit.
plt.rcParams.update({'font.family':'Arial','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42,'axes.linewidth':.7})
fig,axs=plt.subplots(2,2,figsize=(7.2,6.0))
colors={'mean':'#427CA8','last':'#D58A4A','median':'#6D9D90'}
xs=np.arange(5);ks=[1,5,15,30,60]
for ax,exp,title in [(axs[0,0],'thinning','Exposure agreement after thinning'),(axs[0,1],'trailing_aggregation','Retention under trailing summaries')]:
    for op in colors:
        metric='agreement' if exp=='thinning' else 'reduction_retention'
        z=m[(m.experiment==exp)&(m.operator==op)&(m.metric==metric)&(m.population=='dense')].set_index('interval').loc[ks]
        y=z.phase_averaged_estimate.to_numpy()*100
        ax.errorbar(xs,y,yerr=np.array([y-z.ci_low.to_numpy()*100,z.ci_high.to_numpy()*100-y]),color=colors[op],marker={'mean':'o','last':'s','median':'^'}[op],ms=3,lw=1,capsize=2,label={'mean':'Mean','last':'Last valid value','median':'Median'}[op])
    ax.set_title(title,loc='left',fontsize=8,fontweight='bold',pad=10);ax.set_ylabel('Exposure-class agreement (%)' if exp=='thinning' else 'Conditional reduction retention (%)');ax.set_ylim(0,103);ax.set_yticks([0,25,50,75,100])
ax=axs[1,0]
for op in colors:
    z=m[(m.experiment=='trailing_aggregation')&(m.operator==op)&(m.metric=='low88_prevalence')&(m.population=='dense')].set_index('interval').loc[ks]
    y=z.phase_averaged_estimate.to_numpy()*100
    ax.errorbar(xs,y,yerr=np.array([y-z.ci_low.to_numpy()*100,z.ci_high.to_numpy()*100-y]),marker={'mean':'o','last':'s','median':'^'}[op],ms=3,lw=1,capsize=2,color=colors[op])
ax.set_title('Low saturation under trailing summaries',loc='left',fontsize=8,fontweight='bold',pad=10);ax.set_ylabel('Six-hour recorded prevalence (%)');ax.set_ylim(bottom=0)
ax=axs[1,1]
for op in colors:
    z=co[(co.experiment=='thinning')&(co.operator==op)].groupby('interval').jaccard.agg(['mean','min','max']).loc[ks]*100
    y=z['mean'].to_numpy();ax.errorbar(xs,y,yerr=np.array([y-z['min'].to_numpy(),z['max'].to_numpy()-y]),marker={'mean':'o','last':'s','median':'^'}[op],ms=3,lw=1,capsize=2,color=colors[op])
ax.set_title('Cohort overlap after thinning',loc='left',fontsize=8,fontweight='bold',pad=10);ax.set_ylabel('Cohort Jaccard overlap (%)');ax.set_ylim(0,103);ax.set_yticks([0,25,50,75,100])
for ax in axs.flat:
    ax.set_xticks(xs,ks);ax.set_xlabel('Sampling interval (min)' if ax in [axs[0,0],axs[1,1]] else 'Trailing window (min)');ax.grid(axis='y',color='#E5E5E5',lw=.4);ax.set_axisbelow(True)

for label, ax in zip('ABCD', axs.flat):
    ax.text(-0.15, 1.08, label, transform=ax.transAxes, fontweight='bold', fontsize=10)
fig.legend(*axs[0,0].get_legend_handles_labels(),loc='upper center',ncol=3,bbox_to_anchor=(.5,1.005),frameon=False)
fig.subplots_adjust(top=.90,bottom=.09,left=.10,right=.98,hspace=.49,wspace=.37)
fig.savefig(D/'Figure_3.svg')
fig.savefig(D/'Figure_3.pdf')
fig.savefig(D/'Figure_3.png',dpi=300)
fig.savefig(D/'Figure_3.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
plt.close(fig)

