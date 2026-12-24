"""Render figures and the companion report for the reference experiment."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from textwrap import fill

root = Path(sys.argv[1] if len(sys.argv)>1 else 'results')
ink,green,orange,blue = '#193044','#087663','#bf491c','#4161ab'
colors = [blue,orange,green]
orders = ['alternating','random','dimer']
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#afbbc1','pdf.fonttype':42})


def read(name):
    return np.atleast_1d(np.genfromtxt(root/(name+'.csv'),delimiter=',',names=True,
                                     dtype=None,encoding='utf8'))


def panels():
    fig, axs = plt.subplots(1,2,figsize=(10,3.7),layout='constrained')
    for ax in axs:
        ax.grid(alpha=.15)
    return fig,axs


def save(fig,name):
    fig.savefig(root/(name+'.png'),dpi=175)
    plt.close(fig)


def charts():
    data = read('summary')
    bands = read('bands')
    fig,(a,b) = panels()
    for name,c in zip(orders,colors):
        x = data[(data['n']==256)&(data['order']==name)]
        a.semilogx(x['theta'],x['mean'],'o-',label=name,color=c,ms=4)
        a.fill_between(x['theta'],x['lower'],x['upper'],color=c,alpha=.2)
    a.set(xlabel='Reduced temperature',ylabel='Conductance / clean chain',ylim=(0,1.05))
    a.legend(frameon=False)
    b.axhline(0,color=ink,linewidth=.9)
    b.plot(bands['theta'],bands['average'],color=green,lw=2)
    b.fill_between(bands['theta'],bands['lower'],bands['upper'],color=green,alpha=.17)
    threshold = read('threshold')[0]
    b.axvline(threshold['estimate'],color=ink,ls='--')
    b.set(xlabel='Reduced temperature',ylabel='Dimer minus random, normalized')
    b.text(.05,.9,'N = 256',transform=b.transAxes)
    save(fig,'crossover')
    spectra = np.load(root/'spectra.npz')
    fig,(a,b) = panels()
    for name,c in zip(orders[1:],colors[1:]):
        a.plot(spectra['omega'],spectra[name+'_256'],label=name,color=c,lw=.9)
    a.axvline(np.sqrt(2/1.3),ls='--',color=ink,lw=1)
    a.set(xlabel='Reduced angular frequency',ylabel='Mean transmission',xlim=(0,2))
    a.legend(frameon=False,loc='upper center',bbox_to_anchor=(.385,1))
    for k,c,label in zip(['low','middle','high'],[orange,green,blue],['Below 1','1 to 1.5','Above 1.5']):
        b.plot(bands['theta'],bands[k],color=c,lw=2,label=label)
    b.axhline(0,color=ink,lw=.75)
    b.set(xlabel='Reduced temperature',ylabel='Contribution to conductance difference')
    b.legend(frameon=False,loc='lower right')
    save(fig,'spectral')
    fig,(a,b) = panels()
    for name,c in zip(orders,colors):
        x = data[(data['theta']==.4)&(data['order']==name)]
        a.plot(x['n'],x['mean'],'o-',color=c,label=name)
        a.fill_between(x['n'],x['lower'],x['upper'],color=c,alpha=.17)
        d = read('quadrature')
        x = d[(d['theta']==.4)&(d['order']==name)]
        b.loglog(x['bins'][:-1],abs(x['ratio'][:-1]-x['ratio'][-1]),'o-',color=c)
    a.legend(frameon=False)
    a.set(xlabel='Sites',ylabel='Normalized conductance')
    b.set(xlabel='Midpoint bins',ylabel='Absolute change vs 16,384 bins')
    save(fig,'resolution')


def sheet(pdf,num,title,subtitle,chart,blocks,total=3):
    fig=plt.figure(figsize=(8.27,11.69))
    def line(y,text,sz,color=ink,bold=False,x=.079):
        fig.text(x,y,text,va='top',fontsize=sz,color=color,linespacing=1.44,
                 weight='bold' if bold else 'normal')
    line(.95,'LATTICE DYNAMICS     /     THERMAL TRANSPORT',10,green,True)
    line(.893,title,21,ink,True)
    line(.844,fill(subtitle,81),11)
    ax=fig.add_axes([.055,.504,.89,.258])
    ax.imshow(plt.imread(root/(chart+'.png')))
    ax.axis('off')
    for y,(head,body) in zip([.473,.341,.209],blocks):
        line(y,head,12,green,True)
        line(y-.03,fill(body,87),10.5)
    line(.046,'AI-assisted numerical study   /   Synthetic binary lattices',9)
    line(.046,f'{num}   /   {total}',9,green,True,.865)
    pdf.savefig(fig)
    plt.close(fig)


def reference(pdf, total=3):
    t = read('threshold')[0]
    sheet(pdf,1,'When does atomic pairing help heat flow?',
          'Two chains can have the same masses, springs and length but conduct heat differently. Here the sign of that difference changes with temperature.',
          'crossover',[
          ('A comparison at fixed composition',
           'A 256-site device contains equal numbers of light and heavy atoms. In the random case we shuffle single sites. In the dimer case we shuffle identical-mass pairs. The alternating crystal is a deterministic control. Conductance is divided by that of a clean chain at the same temperature.'),
          ('A crossover with uncertainty',
           f"The first upward crossing occurs at reduced temperature {t['estimate']:.4f}. The 95% bootstrap interval is {t['lower']:.4f} to {t['upper']:.4f}. The band at right shows pointwise intervals for the difference. The root interval instead comes from locating a crossing in each of 4,000 resampled curves."),
          ('How large is the effect?',
           'At reduced temperature 0.10, paired chains conduct 8.75 percentage points less than shuffled chains relative to the clean reference. At 0.80 they conduct 4.44 points more. Alternation outperforms both on this temperature grid.')],total)
    sheet(pdf,2,'Where does the extra heat flow?',
          'The change in conductance is a weighted integral of the change in transmission. Dividing the spectrum into three windows shows which channels drive the reversal.',
          'spectral',[
          ('Low frequencies favor single-site shuffling',
           'At low temperature most high-frequency modes carry little heat. The paired chains transmit less across much of the low-frequency band. At reduced temperature 0.10, the band below frequency 1 contributes a difference of about −0.088.'),
          ('A transparent block need not give a transparent device',
           'At the dashed line, the transfer matrix of a heavy pair equals minus the identity. All permutations of a fixed number of pairs then give the same transmission. The remaining light sites and contacts still matter. At 256 sites the simulated transmission is about 0.935.'),
          ('The area matters more than a single peak',
           'At temperature 0.70, the middle band adds 0.063 and the upper band adds 0.018, outweighing a loss of 0.040 below frequency 1. A resonance at one frequency has zero integration measure. The finite width of enhanced transmission matters.')],total)
    sheet(pdf,3,'What survives numerical refinement?',
          'The left panel shows length dependence at reduced temperature 0.40. The right compares frequency grids for the longest chain at the same temperature.',
          'resolution',[
          ('Resolution and disorder sampling',
           'The main integral uses 4,096 frequency midpoints. Across three temperatures, deviations from 16,384 bins are below 0.00068 for the validation subset. This check uses four seeds per disordered case and one deterministic crystal. It does not bound all possible realizations.'),
          ('Verification against independent calculations',
           'The solver accumulates logarithms of complex pivots. Tests compare it with a dense outgoing-wave solution, a single mass defect and the clean limit. Other tests cover reversibility, flux conservation, dimer resonances and quantum and classical limits.'),
          ('Interpretation limits',
           'These results describe a harmonic one-dimensional channel with ideal leads. No anharmonic scattering, transverse modes or fitted force constants enter the calculation. The observable is two-terminal conductance. A bulk thermal conductivity or material-specific temperature would require additional physics.')],total)



def report():
    with PdfPages(root/'Phonon_Transport.pdf',metadata={'Title':'When does atomic pairing help heat flow?'}) as pdf:
        reference(pdf)


if __name__=='__main__':
    charts()
    report()
