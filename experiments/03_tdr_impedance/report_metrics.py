"""Run %run -i report_metrics.py in the notebook directory after Experiment 3.
Read existing arrays, without changing the notebook model or its parameters.
"""
def export_metrics(data):
    import csv
    from pathlib import Path
    import numpy as np
    import matplotlib.pyplot as plt

    out = Path('results')
    out.mkdir(exist_ok=True)
    x = data['distance_mm']
    bare = data['z_bare_lossy']
    da = data['dz_A']
    # A wave reflected inside the RDL passes the TX transition twice.
    delay_ps = 2.0
    dx = data['v_mm_ps'] * delay_ps / 2
    estimate = np.interp(x - dx, x, bare) - bare
    mid = data['length_mm'] / 2
    shown = (x >= -2.5) & (x <= 7.5)
    inside = (x >= 0) & (x <= 5)
    residual = 1e3 * (da - estimate)
    print('Midpoint [ohm], A and delay estimate:',
          np.interp(mid, x, da), np.interp(mid, x, estimate))
    print('Max |residual| from 0 to 5 mm [mOhm]:', abs(residual[inside]).max())
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.8, 3.8), layout='constrained')
    for ax in a, b:
        ax.axhline(0, lw=0.8, color='#879aa3')
        for pos in [0,5]:
            ax.axvline(pos, ls=':', color='#71838c', lw=1)
        ax.set(xlabel='Equivalent distance from Port 1 (mm)', xlim=(-2.5,7.5))
        ax.grid(alpha=.16)
        ax.spines[['right','top']].set_visible(False)
    a.plot(x[shown],da[shown],lw=3.5,color='#007b77',label='Package A − bare')
    a.plot(x[shown],estimate[shown],lw=2,color='#df7825',ls='--',label='Bare delayed by 2 ps − bare')
    a.set(title='Does a 2 ps delay explain the dip?',ylabel='Impedance difference (Ω)',ylim=(-1.02,.14))
    a.legend(loc='upper center',frameon=False,fontsize=9)
    a.plot(mid,np.interp(mid,x,da),'o',color='#173444',ms=5)
    a.annotate('2.50 mm', xy=(mid,np.interp(mid,x,da)),xytext=(0,15),textcoords='offset points',ha='center')
    b.plot(x[shown],residual[shown],color='#345994',lw=2.25)
    b.set(title='Residual after subtracting the delay estimate',ylabel='Residual (mΩ)')
    fig.suptitle('Lossy RDL   |   Package A, 50 pH   |   25 ps target, 40 GHz cutoff',weight='bold')
    fig.savefig(out/'fig09b_delay_check.png',dpi=155,bbox_inches='tight')
    plt.close(fig)

    x, t = data['x3'], data['t3']
    def peak(y, centre):
        indices = np.flatnonzero(abs(x-centre) <= 1.5)
        return indices[np.argmax(y[indices])]

    with (out/'sweep_metrics.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['target_ps','cutoff_GHz','reconstructed_ps','incident_overshoot_pct',
                    'TX_dZ_ohm','TX_x_mm','RX_dZ_ohm','RX_x_mm',
                    'TX_Z_at_dZ_peak_ohm','RX_Z_at_dZ_peak_ohm'])
        for tr, bw in [(50,40),(25,40),(10,40),(1,40),(1,200),(1,500),(1,1000)]:
            edge,z,dz,rt = data['tdr3'](tr,bw)
            tx,rx = peak(dz,0),peak(dz,5)
            overshoot = (edge[(t>=0)&(t<=200)].max()-1)*100
            row = [rt,overshoot,dz[tx],x[tx],dz[rx],x[rx],z[tx],z[rx]]
            w.writerow([tr,bw]+[f'{v:.6f}' for v in row])

def package_figures(data):
    """Use the original sampled traces and identify Lb explicitly in both legends."""
    import numpy as np
    import matplotlib.pyplot as plt
    from pathlib import Path
    out = Path('results')
    x=data['distance_mm']
    v=(x>=-2.5)&(x<=7.5)
    shades=['#365E9D','#d66b19','#007870']
    def style(ax,ylabel):
        ax.grid(alpha=.15)
        ax.set(xlabel='Equivalent distance from Port 1 (mm)',ylabel=ylabel,xlim=(-2.5,7.5))
        for pos,side in [(0,'TX'),(5,'RX')]:
            ax.axvline(pos,color='#8293a0',ls=':',lw=1.1)
            ax.text(pos,.954,side,ha='center',va='center',transform=ax.get_xaxis_transform(),weight='bold',color='#364759',bbox={'color':'white','pad':1.1})
        ax.spines[['right','top']].set_visible(False)
        ax.margins(y=.2)
    fig,axes=plt.subplots(1,2,figsize=(12,4.6))
    fig.subplots_adjust(left=.075,right=.989,bottom=.15,top=.725,wspace=.24)
    for ax,suffix,title in zip(axes,['','_lossy'],['(a) Lossless RDL','(b) Lossy RDL']):
        for j,(k,label) in enumerate(zip(['z_bare','z_A','z_B'],['Bare RDL','A · 50 pH per micro-bump','B · 100 pH per micro-bump'])):
            ax.plot(x[v],data[k+suffix][v],color=shades[j],label=label,lw=[3.2,2.2,2.1][j],ls='--' if j==1 else '-')
        style(ax,'Apparent impedance (Ω)')
        ax.set_title(title,loc='left',weight='bold',fontsize=11)
    fig.suptitle('Module 02 π transitions at TX and RX   |   25 ps target, 40 GHz cutoff',weight='bold',y=.98)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,.926),ncol=3,frameon=False)
    fig.savefig(out/'fig08_rdl_loss.png',dpi=155,bbox_inches='tight')
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(10.5,4.4))
    ax.axhline(0,color='#8293a0',lw=.9)
    for j,(k,label) in enumerate([('dz_A','A (50 pH per micro-bump) − bare RDL'),('dz_B','B (100 pH per micro-bump) − bare RDL')]):
        ax.plot(x[v],data[k][v],color=shades[j+1],lw=2.1,label=label,ls='--' if j==0 else '-')
    style(ax,'Impedance difference (Ω)')
    ax.plot(2.5,np.interp(2.5,x,data['dz_A']),'o',ms=5,color=shades[1])
    ax.annotate('A at 2.50 mm: −0.88 Ω',xy=(2.5,-.8773),xytext=(2.5,-.44),ha='center',fontsize=10,color='#a64c0a',arrowprops={'arrowstyle':'->','color':shades[1]})
    fig.suptitle('Lossy RDL   |   Package minus bare   |   25 ps target, 40 GHz cutoff',weight='bold',y=1.02)
    fig.legend(*ax.get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,.977),ncol=2,frameon=False)
    fig.subplots_adjust(top=.824,left=.1,right=.985,bottom=.14)
    fig.savefig(out/'fig09_tdr_delta.png',dpi=155,bbox_inches='tight')
    plt.close(fig)

if __name__ == '__main__':
    export_metrics(globals())
    package_figures(globals())
