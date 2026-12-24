"""Build six additional figures for the extended study."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from advanced.inference import read
from advanced.experiments import CONTRASTS, LENGTHS

out = Path(sys.argv[1] if len(sys.argv)>1 else 'results')/'extended'
ink,teal,rust,blue = '#152c46','#007869','#b4471a','#4355a5'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#aebbca','pdf.fonttype':42})


def pair():
    fig, (a,b) = plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
    for ax in [a,b]:
        ax.grid(alpha=.15)
    return fig,a,b


def save(fig,name):
    fig.savefig(out/(name+'.png'),dpi=170)
    plt.close(fig)


def atlas():
    table = read(out,'map')
    fig,a,b = pair()
    roots = table['root'].reshape(8,5)
    a.grid(False)
    a.imshow(roots,cmap='viridis',aspect='auto')
    a.set_xticks(range(5),LENGTHS)
    a.set_yticks(range(8),[f'{x:.2f}' for x in CONTRASTS])
    a.set(xlabel='Chain length',ylabel='Mass contrast')
    for i,j in np.ndindex(roots.shape):
        a.text(j,i,f'{roots[i,j]:.3f}',ha='center',va='center',
               color='white' if roots[i,j]<.6 else ink,fontsize=9)
    for n,c in [(16,rust),(128,blue),(256,teal)]:
        sub = table[table['n']==n]
        b.plot(sub['delta'],sub['root'],'o-',color=c,label=f'N = {n}')
        b.fill_between(sub['delta'],sub['lower'],sub['upper'],alpha=.15,color=c)
    b.set(xlabel='Mass contrast',ylabel='Crossover temperature')
    b.legend(frameon=False)
    save(fig,'atlas')


def defects():
    d = read(out,'defect_changes')
    fig,a,b = pair()
    for key,c,ax,label in [('resonance',teal,a,'Resonance'),('cold',blue,b,'0.10'),
                           ('mid',ink,b,'0.40'),('warm',rust,b,'0.80')]:
        z = d[d['metric']==key]
        x = z['broken']/64
        ax.plot(x,z['difference'],'o-',color=c,label=label,ms=4)
        ax.fill_between(x,z['lower'],z['upper'],alpha=.16,color=c)
        ax.set_xlabel('Fraction of mixed blocks')
    a.set_ylabel('Change in resonant transmission')
    b.set_ylabel('Change in normalized conductance')
    b.axhline(0,color=ink,lw=.7)
    b.legend(frameon=False,title='Temperature')
    save(fig,'damage')


def modes():
    m = read(out,'modes')
    fig,a,b = pair()
    z = np.load(out/'eigenvectors.npz')
    for name,c in [('random',rust),('dimer',teal)]:
        u = m[m['order']==name]
        a.scatter(u['omega'],u['pr'],color=c,alpha=.36,s=5,label=name)
        first = u[u['seed']==700]
        j = np.argmin(abs(first['omega']-np.sqrt(2/1.3)))
        v = z[name+'_vectors'][:,j]
        b.plot(np.arange(1,129),v**2,color=c,label=f"{name}   w = {first['omega'][j]:.3f}",lw=1.35)
    a.axvline(2,color=ink,ls='--',lw=.85)
    a.set(xlabel='Reduced frequency',ylabel='Participation ratio')
    a.legend(frameon=False,markerscale=3,loc='upper right')
    b.legend(frameon=False,fontsize=9)
    b.set(xlabel='Site',ylabel='Mass-weighted modal intensity')
    save(fig,'modes')


def attenuation():
    data = read(out,'attenuation')
    fig,a,b = pair()
    for name,c in [('random',rust),('dimer',teal)]:
        for ax,freq in [(a,1.),(b,np.sqrt(2/1.3))]:
            u = data[(data['order']==name)&np.isclose(data['omega'],freq)]
            x = np.unique(u['n'])
            parts = [-.5*u['log_tau'][u['n']==n] for n in x]
            mean = np.array([v.mean() for v in parts])
            sem = np.array([v.std(ddof=1)/np.sqrt(len(v)) for v in parts])
            ax.errorbar(x,mean,yerr=sem,fmt='o-',label=name,color=c,ms=4,capsize=3)
            ax.set(xlabel='Chain length',ylabel='Mean of −ln(transmission) / 2')
            ax.set_title(f'Reduced frequency {freq:.4f}',loc='left',weight='bold')
            ax.legend(frameon=False)
    save(fig,'attenuation')


def tail():
    d = read(out,'edge_curves')
    fig,a,b = pair()
    for ax in [a,b]:
        u = d[d['bins']==8192]
        ax.semilogx(u['theta'],u['mean'],color=teal,lw=2)
        ax.fill_between(u['theta'],u['lower'],u['upper'],color=teal,alpha=.18)
        ax.axhline(0,color=ink,lw=.9)
        ax.axvline(1.24,color=rust,ls='--')
        ax.set(xlabel='Reduced temperature',ylabel='Dimer minus random')
    a.set_xlim(.04,100)
    b.set(xlim=(.5,100),ylim=(-.013,.012))
    b.set_title('Near zero',loc='left',weight='bold')
    save(fig,'window')


def grid():
    d = read(out,'root_grid')
    fig,a,b = pair()
    for step,c in zip(np.unique(d['step']),[teal,blue,rust,ink]):
        sub=d[d['step']==step]
        a.plot(np.log2(sub['bins']),sub['root'],'o-',ms=4,c=c,label=f'{step:g}')
    a.set_xticks([11,12,13,14],['2048','4096','8192','16384'])
    a.set(xlabel='Frequency bins',ylabel='Crossover temperature')
    a.ticklabel_format(axis='y',useOffset=False)
    a.legend(frameon=False,fontsize=8,ncol=2,title='Temperature step')
    line = read(out,'map')
    r = line[(line['n']==256)&(line['delta']==.30)][0]
    base = read(out.parent,'threshold')[0]
    for i,(center,lower,upper) in enumerate([(base['estimate'],base['lower'],base['upper']),
                                           (r['root'],r['lower'],r['upper'])]):
        b.errorbar([center],[i],xerr=[[center-lower],[upper-center]],fmt='o',capsize=5,c=[ink,teal][i])
    b.set_yticks([0,1],['Original','New seeds'])
    b.set(xlabel='Crossover with 95% interval',ylim=(-.6,1.6))
    save(fig,'grid')


if __name__=='__main__':
    for function in [atlas,defects,modes,attenuation,tail,grid]:
        function()
