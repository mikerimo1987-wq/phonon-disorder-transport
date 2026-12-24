"""Build the figures and four-page report directly from saved outputs."""
import csv
import sys
import textwrap
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(sys.argv[1] if len(sys.argv)>1 else 'results')
INK = '#142f45'
TEAL = '#00756d'
PALETTE = [INK, '#ce581f', TEAL, '#7751a8']
CASES = ['isotropic','transport','interface','competing']
TITLES = ['Isotropic', 'Fast y transport', 'High y cost', 'Both effects']
plt.rcParams.update({'font.size': 10, 'text.color':INK, 'axes.labelcolor':INK,
                     'axes.edgecolor':'#bac8ce','axes.spines.top':False,
                     'axes.spines.right':False, 'xtick.color':INK, 'ytick.color':INK,
                     'axes.titleweight':'bold','pdf.fonttype':42})


def read(name):
    with (ROOT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def save(fig, name):
    fig.savefig(ROOT/(name+'.png'), dpi=185, bbox_inches='tight', pad_inches=.14)
    plt.close(fig)


def matrix(history, label, key):
    series = [r for r in history if r['case']==label]
    times = sorted(set(float(r['time']) for r in series))
    return times, np.array([float(r[key]) for r in series]).reshape(-1,len(times))


def plots():
    fields = np.load(ROOT/'fields.npz')
    cmap = LinearSegmentedColormap.from_list('sites',['#153452','#2779a0','#f5f5ed','#f6b54b','#9c351d'])
    fig, axes = plt.subplots(3,4,figsize=(10,7.5))
    fig.subplots_adjust(wspace=.05,hspace=.07)
    for j, label in enumerate(CASES):
        for i, time in enumerate([4,12,36]):
            ax = axes[i,j]
            im = ax.imshow(fields[f'{label}_{time}'],origin='lower',vmin=.1,vmax=.9,
                           cmap=cmap,interpolation='nearest')
            ax.set(xticks=[],yticks=[])
            if i==0:
                ax.set_title(TITLES[j],size=11,pad=9)
            if j==0:
                ax.set_ylabel(f't = {time}',labelpad=10,weight='bold')
    cb = fig.colorbar(im,ax=axes,orientation='horizontal',fraction=.035,pad=.045,aspect=38)
    cb.set_label('Lithium site fraction   /   common scale')
    save(fig,'domains')

    hist = read('history')
    fig, axes = plt.subplots(2,2,figsize=(10,6),layout='constrained')
    for ax,(key,title) in zip(axes.flat,[('alignment','Orientation A'),('energy','Free energy density'),
                                        ('sd','Occupancy standard deviation'),('scale','Spectral length')]):
        for name, caption, color in zip(CASES,TITLES,PALETTE):
            times, data = matrix(hist,name,key)
            mean, spread = data.mean(0), data.std(0,ddof=1)
            ax.fill_between(times,mean-spread,mean+spread,color=color,alpha=.11)
            ax.plot(times,mean,label=caption,c=color,lw=2)
        ax.set_title(title,loc='left')
        ax.grid(alpha=.14)
        ax.set_xlim(0,36)
        ax.set_xlabel('Time')
    axes[0,1].legend(frameon=False,fontsize=8)
    save(fig,'kinetics')

    ref = read('refinement')
    fig, axes = plt.subplots(1,2,figsize=(10,3.4),layout='constrained')
    for ax, axis, title in zip(axes,['time','space'],['Time step at t = 8','Grid spacing at t = 24']):
        rows = [r for r in ref if r['axis']==axis]
        h = np.array([float(r['spacing']) for r in rows])
        err = np.array([float(r['rms']) for r in rows])
        ax.loglog(h,err,'o-',color=TEAL,lw=2,label='Field RMS error')
        if axis=='time':
            ax.loglog(h,err[1]*h/h[1],'--',color=INK,label='First order')
            ax.legend(frameon=False)
        ax.set_title(title,loc='left')
        ax.set_ylabel('RMS difference')
        ax.set_xlabel('Step size' if axis=='time' else 'Cell width')
        ax.grid(alpha=.2,which='both')
    save(fig,'refinement')

    from study import CASES as materials
    q = np.linspace(0,1.2,400)
    fig, axes = plt.subplots(1,2,figsize=(10,3.25),layout='constrained')
    for ax, axis in zip(axes,['x','y']):
        for label, title, color in zip(CASES,TITLES,PALETTE):
            p = materials[label]
            rate = p.rate(q,0) if axis=='x' else p.rate(0,q)
            if axis=='x' and label!='isotropic':
                continue
            ax.plot(q,rate,c=color,lw=2,label=title if axis=='y' else 'All four cases')
            r = [row for row in read('dispersion') if row['case']==label and row['axis']==axis]
            ax.scatter([float(a['q']) for a in r],[float(a['measured']) for a in r],s=18,color=color)
        ax.set(xlim=(0,1.2),ylim=(-.45,1.65),xlabel='Wave number q',ylabel='Growth rate')
        ax.set_title('Variation along '+axis,loc='left')
        ax.axhline(0,c=INK,lw=.7)
        ax.legend(fontsize=8,frameon=False,loc='upper left')
    save(fig,'rates')


def page(pdf, number, title, lead, art, height, sections):
    fig = plt.figure(figsize=(8.27,11.69))
    def text(x,y,s,**kwargs):
        fig.text(x,y,s,va='top',**kwargs)
    text(.075,.949,'COMPUTATIONAL MATERIALS    /    PHASE SEPARATION',weight='bold',color=TEAL,size=10)
    text(.075,.901,title,size=21,weight='bold')
    text(.075,.855,textwrap.fill(lead,85),size=11,linespacing=1.45)
    ax = fig.add_axes([.07,.78-height,.86,height])
    ax.imshow(plt.imread(ROOT/(art+'.png')))
    ax.axis('off')
    y = .75-height
    for heading,body in sections:
        text(.075,y,heading,size=12,color=TEAL,weight='bold')
        lines = textwrap.wrap(body,93)
        text(.075,y-.027,'\n'.join(lines),size=10.35,linespacing=1.4)
        y -= .047+.018*len(lines)
    assert y>.025, (number,y)
    text(.075,.046,'AI-assisted numerical study    /    Dimensionless simulations',size=9,color='#54697a')
    text(.86,.046,f'0{number}  /  04',size=9,weight='bold')
    pdf.savefig(fig)
    plt.close(fig)


def report():
    hist = read('history')
    align = [matrix(hist,x,'alignment')[1][:,-1] for x in CASES]
    count = len(align[0])
    means = ', '.join(f'{v.mean():+.3f}' for v in align)
    sens = [r for r in read('sensitivity') if r['metric']=='alignment']
    bound = max(abs(float(r['change'])) for r in sens if int(r['n'])==96)
    drift = max(float(r['max_drift']) for r in hist)
    discr = max(abs(float(r['measured'])-float(r['discrete'])) for r in read('dispersion'))
    with PdfPages(ROOT/'Phase_Separation.pdf',metadata={'Title':'Direction selection in an insertion solid'}) as pdf:
        page(pdf,1,'Which way do lithium domains grow?',
             'Transport and interfacial energetics can favor perpendicular patterns. A controlled numerical experiment separates their effects in an idealized insertion solid.',
             'domains',.46,[
             ('One starting field, four materials',
              'Columns change the y mobility, the y gradient penalty, or both by a factor of four. Blue is lithium-poor and amber lithium-rich. Each square spans 48 model units. All panels start from seed 101. The common color scale hides small early fluctuations.'),
             ('Read the direction of variation',
              'Fast transport along y favors rapid variation along y, creating horizontal bands. A high cost for gradients along y favors vertical bands. Combining the two gives a less ordered pattern. No crystallographic axis is assigned to x or y.')])
        page(pdf,2,'Separate kinetics from energetics',
             'Each Fourier mode probes a distinct combination of mobility and gradient energy. Growth above zero signals instability. Curves show the continuum prediction and dots the numerical one-step rates.',
             'rates',.25,[
             ('Model and boundary conditions',
              'The conserved scalar c is the fraction of occupied sites. The free energy combines ideal mixing, a regular-solution term with interaction strength 2.6, and a positive quadratic gradient cost. The square is periodic and initially half filled. There is no applied current.'),
             ('A falsifiable prediction',
              'At half filling the homogeneous curvature is -1.2. For an axial mode the rate is M q² (1.2 - K q²). Multiplying M by four quadruples the fastest growth rate but leaves its wave number fixed. Multiplying K by four halves the preferred wave number and quarters the maximum rate.'),
             ('Equal peak rates can coexist with directional bias',
              'When both coefficients increase together, the fastest modes lie on an ellipse. The two axial peaks have equal heights. The ellipse contains more wavevectors pointing near x than near y per unit polar angle, giving a positive orientation moment for a broad initial spectrum.'),
             ('Discrete check',
              f'Across 72 weak perturbations the largest absolute difference between measured growth rate and the discrete amplification prediction was {discr:.2e}. Strongly damped modes below the plotted range remain in dispersion.csv.')])
        page(pdf,3,'Measure orientation across seeds',
             f'The curves average {count} initial conditions per case. Shading spans one sample standard deviation. Every comparison uses the same initial field within a seed.',
             'kinetics',.38,[
             ('Orientation measures wavevectors, not stripe tangents',
              'A is the power-weighted mean of cos(2 angle) over nonzero modes. Positive A means stronger x variation. A near zero can also arise from two equally strong perpendicular families of stripes. Inspect the fields alongside this scalar.'),
             ('Observed differences',
              f'At time 36 the mean values in column order from page 1 are {means}. The contrast table gives paired differences relative to the isotropic case and approximate 95% intervals. These intervals describe initialization variability only.'),
             ('Why length and contrast matter',
              'The reported length is the inverse first spectral moment times two pi. A length shift can reflect a change in selected wavelength or subsequent domain merging. Comparisons at equal time do not imply equal stage of phase separation.')])
        page(pdf,4,'How much is numerical error?',
             'The refinement study holds the continuous initial condition fixed. Time and space are varied separately in the combined case. The two panels use different comparison times.',
             'refinement',.25,[
             ('Reference calculations',
              'Time refinements use a 96 by 96 mesh and a reference step of 0.00125. Spatial refinements use step 0.04 and a 384 by 384 reference sampled on nested nodes. These comparisons estimate discretization differences, not error against an exact nonlinear solution.'),
             ('Robustness at time 36',
              f'Halving the baseline step changes individual orientation values by at most {bound:.4f}. Maximum absolute mean occupancy drift across baseline runs is {drift:.2e}. The solver checks every accepted step for energy growth and occupation bounds. No clipping is applied.'),
             ('Limits of inference',
              'This bulk model omits elasticity, surface reactions, electrolyte dynamics and measured transport coefficients. It cannot predict voltage, particle fracture or cycle life. A larger domain and a rotated tensor study would help separate box effects from material anisotropy.'),
             ('Reading and reproducibility',
              'See docs/methods.md for derivations and references. The repository includes raw diagnostics, snapshots, unit tests and scripts for every figure. All data are simulated. The work is an AI-assisted demonstration with no experimental or publication claim.')])

if __name__ == '__main__':
    plots()
    report()
