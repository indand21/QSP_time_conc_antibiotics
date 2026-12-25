"""Curated evidence for mechanism, numeric support, and source context. See Audit.html."""
def cite(title,url,locator,context):
    return dict(title=title,url=url,locator=locator,context=context)

def pub(title,pmid,context):
    return cite(title,'https://pubmed.ncbi.nlm.nih.gov/'+str(pmid)+'/', 'Abstract',context)

sources={
 'P01':pub('Turnidge (1998). Pharmacodynamics of beta-lactams',9675443,'Review of exposure and antibacterial effects. Provides class context for time dependence.'),
 'P02':pub('Abel zur Wiesch et al. (2015). Reaction kinetics and antibiotic action',25972005,'Drug binding model and experimental comparisons in E. coli and V. cholerae. General kinetic rationale only.'),
 'P03':pub('Bryan and Kwan (1983). Bacterial uptake of streptomycin and gentamicin',6351731,'Experimental uptake physiology. The paper supports a link between ribosomal effects and uptake.'),
 'P04':cite('Mohamed et al. (2012). Gentamicin and adaptive resistance','https://pmc.ncbi.nlm.nih.gov/articles/PMC3256057/','Table 1, Figure 1 and equations 3–5','In vitro E. coli data with a susceptible and resting population. Resistance modifies maximal killing. The present model uses a saturable onset term and reduces uptake.'),
 'P05':cite('Bulitta et al. (2015). Two mechanisms of killing by tobramycin','https://pmc.ncbi.nlm.nih.gov/articles/PMC4356757/','Table 1 and pharmacodynamic model description','In vitro P. aeruginosa population model with multiple inocula and cellular pathways. Parameters are specific to those equations.'),
 'P06':pub('Odenholt-Tornqvist et al. (1995). Postantibiotic effects of respiratory macrolides',7695310,'Regrowth endpoints for azithromycin, clarithromycin and roxithromycin in respiratory organisms, including S. pneumoniae.'),
 'P07':pub('Variation in the postantibiotic effect of clindamycin (1996)',8726009,'The standard comparison across 21 S. aureus isolates from osteomyelitis cases found 0.4–3.9 h of regrowth delay. Exposure history also mattered.'),
 'P08':pub('Clindamycin interaction with functional ribosomes (2006)',16760473,'Cell-free E. coli ribosome system. Biphasic kinetics limit direct comparison with the single occupancy state for S. aureus.'),
 'P09':cite('Drlica et al. (2008). Quinolone-mediated bacterial death','https://pubmed.ncbi.nlm.nih.gov/17724149/','Review, PMID 17724149','Background on quinolone action. Mechanistic rationale only.'),
 'P10':pub('Lethal fragmentation of bacterial chromosomes by gyrase and quinolones (2006)',16803589,'Biochemical evidence for reversible cleavage complexes and fragmentation. No direct mapping to a quadratic power or a kill Hill slope.'),
 'P11':pub('Löwdin et al. (1998). In vitro pharmacodynamics of vancomycin',9756787,'Staphylococcal killing and regrowth after exposure. The viable-count postantibiotic effect varied by species.'),
 'P12':pub('Glycopeptide binding to model cell-wall precursors (2000)',10631517,'Biophysical context for glycopeptide recognition of terminal peptide motifs. Model substrates differ from the effective whole-cell state.'),
}
definitions={
 'daily_dose':'Reference daily amount of active component','infusion_duration':'Fixed infusion duration per simulated administration',
 'MIC':'Illustrative MIC used to set exposure and potency targets','CL':'Total systemic clearance','Vc':'Central volume','Vp':'Peripheral volume',
 'Q':'Intercompartmental clearance','fu':'Constant plasma fraction unbound','Vss':'Steady-state distribution volume','t12_beta':'Terminal disposition half-life',
 'kinact':'Effective PBP acylation coefficient','koff':'Effective recovery of available PBP','ksyn':'Cell wall recovery rate','kdeg':'Cell wall weakening rate',
 'klysis':'Lysis rate coefficient','Kcw':'Wall damage at half the lysis coefficient','n_lys':'Hill power for damage-mediated lysis',
 'gmax':'Maximum low-density net growth rate','Bmax':'Logistic carrying capacity','kup0':'Basal uptake rate coefficient',
 'alpha':'Damage-dependent uptake amplification','Csat':'External concentration scale for uptake saturation','kefflux':'Intracellular loss rate',
 'kdam':'Damage formation rate coefficient','Kdm':'Intracellular concentration at half the damage stimulus','n_d':'Hill power for damage formation',
 'krep':'Damage recovery rate','kar_on':'Maximal adaptive response onset rate','kar_off':'Adaptive response loss rate',
 'EC50_ar':'External concentration at half the onset rate','gamma_ar':'Fractional suppression of uptake at full adaptation',
 'kkill':'Damage-mediated killing rate coefficient','D50':'Ribosomal damage at half the killing coefficient','n_kill':'Hill power for damage-mediated killing',
 'kon':'Effective 50S binding coefficient','koff_slow':'Loss rate of effective ribosomal occupancy','kprot_inhib':'Protein synthesis suppression rate coefficient',
 'krep_prot':'Recovery rate of protein synthesis','kkill_slow':'Slow loss rate at complete synthesis suppression','kbind':'Effective gyrase complex formation coefficient',
 'kunbind':'Gyrase complex dissociation rate','kdna_gen':'DNA damage formation rate coefficient','kdna_rep':'DNA damage recovery rate',
 'H':'Hill power for DNA damage-mediated killing','Kdna':'DNA damage at half the killing coefficient',
 'kbind_cw':'Effective precursor binding coefficient','koff_cw':'Recovery of unblocked precursors','kstress':'Envelope stress formation rate coefficient',
 'kstress_rep':'Envelope stress recovery rate','kbact':'Stress-mediated killing rate coefficient','S50':'Stress at half the killing coefficient',
 'n_growth':'Growth suppression power'}
units={k:'h⁻¹' for k in definitions}
for unit,keys in [('1','fu Kcw n_lys alpha n_d gamma_ar D50 n_kill H Kdna S50 n_growth'),
                  ('mg/L','Csat Kdm EC50_ar MIC'),('CFU/mL','Bmax'),('L mg⁻¹ h⁻¹','kinact kon kbind kbind_cw'),
                  ('L','Vc Vp Vss'),('L/h','Q CL'),('h','infusion_duration t12_beta'),('mg/day','daily_dose')]:
    for k in keys.split():units[k]=unit
classes={'betalactam':'P01 P02','aminoglycoside':'P03 P04 P05','macrolide':'P02 P06',
         'fluoroquinolone':'P09 P10','vancomycin':'P11 P12'}
potency={'betalactam':'kinact','aminoglycoside':'Kdm','macrolide':'kon','fluoroquinolone':'kbind','vancomycin':'kbind_cw'}
locations={'betalactam':'491–497','aminoglycoside':'582–591','macrolide':'662–666','fluoroquinolone':'739–744','vancomycin':'819–824'}
reasons={
 'koff':'PBP regeneration and deacylation are combined. Regrowth delay cannot determine their joint rate.',
 'ksyn':'The recovery term represents several processes. The sources do not give a recovery curve for this state.',
 'kdeg':'Wall weakening is conditional on occupancy. A cell-count trajectory alone does not separate this coefficient from repair.',
 'klysis':'Wall damage cannot exceed one. The largest possible lysis rate is klysis / (1 + Kcw^n_lys).',
 'Kcw':'All four agents share a threshold on the model wall-damage scale. No direct measurement defines this scale.',
 'n_lys':'The Hill power shapes the stress or damage response. Its numerical value has no matched regression in the project.',
 'kup0':'Experiments motivate an uptake term. Intracellular exposure was not fitted here.',
 'alpha':'Uptake acceleration has a mechanistic basis. The chosen multiplier lacks a conversion from an experimental parameter.',
 'Csat':'The chosen saturation scale has no matching transport curve in the project.',
 'kefflux':'A single first-order loss term represents several intracellular processes.',
 'kdam':'Damage formation depends on a latent intracellular signal. The onset rate was specified with no separate damage data.',
 'n_d':'All three agents use the same Hill power. No matched damage-response fit is archived.',
 'krep':'Ribosomal recovery contributes to regrowth alongside exposure, uptake and adaptation. Regrowth delay alone cannot isolate repair.',
 'kar_on':'Onset saturates with external concentration. Mohamed et al. used a concentration-proportional rate, with different units.',
 'kar_off':'The same washout rate was reused across agents. The cited gentamicin model fixed a different rate for its own adaptation state.',
 'EC50_ar':'This concentration acts on onset. The cited AR50 is a dimensionless state affecting maximal killing.',
 'gamma_ar':'The model reduces uptake in proportion to adaptation. An inhibition fraction for maximal killing cannot directly supply this value.',
 'kkill':'The Hill function depends on a bounded damage state. The rate coefficient is neither a measured net slope nor the attained maximum.',
 'D50':'A common threshold is assumed on the latent ribosomal damage scale.',
 'n_kill':'The Hill power shapes the response to latent damage. A dose-response Hill slope would be a different parameter.',
 'koff_slow':'Regrowth delay also reflects protein synthesis recovery and growth. Its duration cannot identify an occupancy loss rate.',
 'kprot_inhib':'All three agents share a coefficient for a normalized protein synthesis state. No synthesis trajectory was fitted.',
 'krep_prot':'Protein synthesis recovery is a model process without a matched recovery assay.',
 'kkill_slow':'The small loss coefficient specifies weak killing. Its value was not estimated from viable counts.',
 'kunbind':'All three agents share one reversible complex loss rate. The mechanism does not establish this number.',
 'kdna_gen':'The quadratic dependence on occupancy and its time scale are modeling choices.',
 'kdna_rep':'The model collapses repair into one rate without a separate damage time series.',
 'H':'No observed damage-to-death curve was used to estimate this Hill power.',
 'Kdna':'The threshold is expressed on a normalized damage scale without a matched observation model.',
 'koff_cw':'The regrowth endpoint cannot uniquely determine dissociation of the effective precursor complex.',
 'kstress':'This rate defines an unmeasured envelope stress state.',
 'kstress_rep':'Recovery of the latent stress state lacks an independent time course.',
 'kbact':'The upper coefficient is chosen to represent slow killing. The cited experiment and simulation have different endpoints and conditions.',
 'S50':'Half response is defined on the assumed stress scale.',
 'n_growth':'A power law couples precursor blockade to growth. No direct estimate of the exponent was located.',
 'gmax':'The value is shared across several agents. No agent–isolate growth series was fitted.',
 'Bmax':'The same capacity fixes the eventual control density for all agents. It is a design choice.'}

def pd_record(name,d,k,one):
    typ=d['model_type']
    p=d['PD']
    ctx=classes[typ]
    if name=='Clindamycin':ctx='P07 P08'
    if k in ('gmax','Bmax'):ctx=''
    typ_name,rating,benchmark='Assumed','Low','No matched numerical estimate located.'
    note=reasons.get(k,'')
    if k==potency[typ]:
        typ_name='Calibrated'
        benchmark='Project target at 1× MIC over 24 h is −0.5 to +1.0 log₁₀ reduction.'
        note=f'Project-reported potency calibration. The stored value gives {one:+.4f} at the chosen MIC. No fit history or selection rule among acceptable values was found.'
        if name=='Tobramycin':note+=' The registry also names the target beside Kdm.'
        if name=='Piperacillin-Tazobactam':note+=' The registry mentions scaling to MIC without giving a scaling equation.'
        if name=='Moxifloxacin':note+=' This value also equals the ciprofloxacin setting.'
    if name=='Amikacin' and k in ('Csat','Kdm'):
        typ_name='Derived'
        rating='High'
        v=50 if k=='Csat' else 3.7
        upstream='assumption' if k=='Csat' else 'reported calibration'
        benchmark=f'Gentamicin {k} = {v:g} mg/L. The MIC ratio is 4/1.'
        note=f'The registry marks fourfold MIC scaling. {v:g} × 4 = {v*4:g} mg/L. Confidence covers the arithmetic. The gentamicin {upstream} and proportional transfer lack independent validation.'
    if name=='Amikacin' and k=='EC50_ar':
        note+=' This is also four times the gentamicin value. The registry does not state a transfer rule for this entry.'
    if typ=='aminoglycoside' and k in ('kar_on','kar_off','gamma_ar','EC50_ar','kkill'):
        benchmark={'kar_on':'Gentamicin k_on = 0.0426 L mg⁻¹ h⁻¹ (95% CI 0.0376–0.0478) for a linear concentration term in P04.',
          'kar_off':'P04 fixed k_off at 0.0139 h⁻¹ (about 50 h half-life). The model uses 0.09 h⁻¹ (7.70 h half-life).',
          'gamma_ar':'P04 estimated about 90% maximal suppression of killing. The registry uses 88% suppression of uptake at full adaptation.',
          'EC50_ar':'P04 AR50 = 0.113 (95% CI 0.0983–0.146) in units of a fractional state, incompatible with mg/L.',
          'kkill':'P04 gentamicin Emax(0) = 51 h⁻¹ (95% CI 44.6–61.6) on a susceptible subpopulation. Different response variable.'}[k]
        if name!='Gentamicin':note+=' P04 concerns gentamicin only.'
    if k=='koff_slow' and name=='Clindamycin':
        benchmark='P07 reports 0.4–3.9 h of postantibiotic effect across isolates. This endpoint has units of time.'
    if k=='koff_cw':
        benchmark='P11 reports a 1.2 h viable-count postantibiotic effect for reference S. aureus. A different endpoint from precursor recovery.'
    if k=='kbact':
        benchmark='P11 reports ≥3 log₁₀ reduction at 24 h across tested strains. Model reductions at 4× and 16× MIC are 1.96 and 2.37.'
    if k=='gmax':
        import math
        note+=f' The implied doubling time in the low-density limit is {math.log(2)/p[k]*60:.1f} min.'
    if k=='Bmax':
        note+=' With 10⁶ CFU/mL initially, the limiting control reduction is −3 log₁₀.'
    if k in ('koff','koff_slow','koff_cw','kunbind','krep','krep_prot','kdna_rep','kstress_rep','kefflux'):
        note+=f' For isolated first-order decay, 1/k = {1/p[k]:.2f} h.'
    if k in ('kinact','kon','kbind','kbind_cw'):
        reverse={'kinact':'koff','kon':'koff_slow','kbind':'kunbind','kbind_cw':'koff_cw'}[k]
        note+=f' The model ratio {reverse}/{k} = {p[reverse]/p[k]:.3g} mg/L.'
    if not note: raise ValueError((name,k))
    return typ_name,rating,benchmark,note,ctx


