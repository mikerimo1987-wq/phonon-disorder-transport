"""Generate the integrated nine-page report. Text describes the released configuration."""
from figures import root, sheet, reference, PdfPages


def full():
    with PdfPages(root/'Phonon_Atlas.pdf',metadata={'Title':'Atomic pairing and phonon transport | Extended study'}) as pdf:
        reference(pdf,9)
        def page(n,title,lead,art,blocks):
            sheet(pdf,n,title,lead,'extended/'+art,blocks,9)

        page(4,'How contrast changes the crossover',
             'The left map gives the first upward crossing of the mean conductance difference. The right plot compares three lengths. Shading shows conditional percentile intervals.',
             'atlas',[
             ('Separate the material and size effects',
              'Masses are 1 minus and 1 plus the contrast. The map spans eight contrasts and five lengths. Each cell uses 24 new seed pairs. Within a length, each seed retains its atomic sequence as the contrast changes.'),
             ('A stronger effect in longer devices',
              'At 16 sites, raising the contrast from 0.10 to 0.44 shifts the crossing from 0.159 to 0.215. At 256 sites it shifts from 0.184 to 1.003. The final value has much larger sampling uncertainty.'),
             ('Read the upper end with care',
              'The largest contrast and longest chain produced a crossing in only 1,057 of 1,500 bootstrap draws within the search window. The shaded interval includes those draws alone. The next page investigates the missing cases.')])
        page(5,'When a crossover is hard to locate',
             'The orange line marks the original search limit of 1.24. Extending the scan to 100 reveals late crossings. Both panels show 8,192 frequency bins, with a closer view at right.',
             'window',[
             ('A window can hide a sign change',
              'For 2,048 bins, 443 bootstrap draws lacked an upward crossing through 1.24. Extending the window resolved 377 of them. Repeating at 8,192 bins reduced the count from 452 to 68. These are outcomes of resampling, not additional physical devices.'),
             ('Check the endpoint independently',
              'At high temperature the thermal weight tends to one. The mean of the transmission difference over frequency therefore gives the limiting normalized contrast. On the fine grid the ensemble estimate is +0.00380.'),
             ('What remains uncertain',
              'All 68 unresolved fine-grid curves had nonpositive limiting differences. The signs alone cannot rule out a narrow intermediate crossing between grid points. A confidence interval that discards these curves understates the uncertainty of a finite root.')])
        page(6,'Breaking pairs without changing mass',
             'The 128-site chain has 64 aligned blocks. Turn equal numbers of light and heavy blocks into mixed pairs. Shading gives paired 95% bootstrap intervals across 48 starting chains.',
             'damage',[
             ('Why control the damage?',
              'Selecting blocks in opposite-mass pairs keeps the total mass and composition fixed. At each dose, exactly one random site in every selected block changes species. This creates nested sets of damaged sites.'),
             ('A sharp line and a broad integral respond differently',
              'Mixing just two blocks lowers mean resonant transmission from 0.970 to 0.654. At temperature 0.80 the average normalized conductance falls by 0.0378. At 0.10 it instead rises by 0.0030.'),
             ('More damage does not mean more randomness',
              'At the largest dose every block contains unlike neighbors. This produces short-range anticorrelation. Warm conductance recovers partially even as the resonance weakens further. A fully mixed set of blocks is a separate control, not a random-site chain.')])
        page(7,'Attenuation depends on frequency',
             'The ordinate is half the negative mean log transmission. A roughly linear increase with length is consistent with exponential decay of typical transmission. Bars show one standard error.',
             'attenuation',[
             ('Estimate a slope, retaining the intercept',
              'Six lengths from 32 to 1,024 sites allow a fit with a separate contact term. At frequency 1 the random slope is 0.01510 per site, compared with 0.00625 for dimers. This fit describes a finite range.'),
             ('Resonant transmission is exceptional',
              'At the heavy resonance the random slope is 0.02682 per site. For dimers the fitted slope is slightly negative, about −0.000013. Bounded oscillations with length are expected from the remaining light segment. A negative slope here is not evidence of amplification.'),
             ('Why the two error bars differ',
              'Every dimer arrangement at fixed composition gives the same transmission at this resonance. Resampling changes almost nothing. This small spread says nothing about uncertainty from the contacts, the chosen lengths or frequency detuning.')])
        page(8,'Which sites carry a vibration?',
             'A separate fixed-end eigenproblem reveals how many sites participate in each normal mode. The dashed line marks the upper cutoff of the open leads. The right panel uses seed 700.',
             'modes',[
             ('A complementary experiment',
              'The finite device has two springs attached to fixed walls. Its mass-weighted dynamical matrix is real and symmetric. The participation ratio is the inverse fourth moment of a normalized eigenvector divided by the number of sites.'),
             ('Two different distributions',
              'Across 16 chains of each disordered type, median participation is 0.165 for random sites and 0.411 for dimers. The right panel shows the mode nearest the heavy resonance in each example. The selected eigenfrequencies need not coincide.'),
             ('Do not equate participation with transmission',
              'About 22% of the dimer modes lie above the lead cutoff. Even an extended closed mode cannot transport energy through these ideal leads at an excluded frequency. Coupling to the boundaries matters throughout the band.')])
        page(9,'What changes under refinement?',
             'At contrast 0.30 and length 256, refine both integration and interpolation. The right panel compares two disorder ensembles with different grids. Its scale is much wider than the left panel.',
             'grid',[
             ('Numerical resolution',
              'With temperature step 0.002, the estimated crossing moves from 0.348472 at 4,096 frequency bins to 0.348383 at 16,384 bins. Coarsening the temperature step to 0.020 at 4,096 bins gives 0.348769.'),
             ('Replication with different seeds',
              'The original 32 pairs give 0.34847. The 24 new pairs give 0.34860 on their coarser grid. Their agreement supports repeatability at this parameter choice. Both intervals are much wider than the observed changes under grid refinement.'),
             ('The next experiment',
              'Test whether the crossover survives unequal contact masses and nonuniform force constants. Use a preselected contrast grid and report unresolved roots explicitly. The repository records the assumptions, raw arrays, tests and scripts needed to reproduce this study.')])

if __name__=='__main__':
    full()
