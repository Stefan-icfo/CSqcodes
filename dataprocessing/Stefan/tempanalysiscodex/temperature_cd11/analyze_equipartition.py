"""Relative thermal-area test. All inputs are cached read-only DB extracts."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import binary_dilation, median_filter
from scipy.optimize import least_squares
from scipy.signal import savgol_filter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from inspect_runs import OUT
from align_spectra import FOLDER, PDF_FOLDER, lorentzian

RESULTS=OUT/'equipartition'
RESULTS.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'font.family':'DejaVu Sans'})
NOMINAL=[30,50,100,200,400,700]
COLORS=dict(zip(NOMINAL,['#2878b5','#df8b1b','#35945a','#c63842','#8853a5','#845341']))

def group(t):
    return min(NOMINAL,key=lambda q:abs(q-t))

def bins(f,y,n=32):
    m=len(f)//n*n
    return f[:m].reshape(-1,n).mean(1),y[:m].reshape(-1,n).mean(1)

def background(f,p):
    b,fc,c=p
    return c+b/(1+(f/fc)**2)**3

def bg_fit(f,y,centres,gamma,lor=None,tau=8.1154e-6):
    x,z=bins(f,y)
    # Sidebands are fitted independently of the line. Subtract the current
    # fitted Lorentzian tails to avoid assigning their area to the background.
    mask=np.ones(len(x),bool)
    radius=max(1200,3*gamma)
    for centre in centres:
        mask &= np.abs(x-centre)>radius
    mask &= np.abs(x)>25
    local=median_filter(z,11)
    mask &= ~binary_dilation((z>5*local)&(z>5*np.median(z)),iterations=1)
    target=z if lor is None else z-lor(x)
    # Positive background; signed background-subtracted data are retained.
    scale=max(np.median(z[mask]),1e-17)
    xx,yy=x[mask],target[mask]/scale
    solutions=[]
    # The background cannot contain an arbitrarily narrow hidden bump beneath
    # the mechanical line. Its minimum corner is set by the recorded demodulator
    # time constant, allowing the documented factor-two axis convention.
    min_fc=.5/(2*np.pi*tau)
    weights=np.maximum(median_filter(z,31)[mask]/scale,.25)
    for fc in [min_fc*1.01,15000,50000]:
        def residual(q):
            return (background(xx,q)-yy)/weights
        fit=least_squares(residual,[.8,max(fc,min_fc*1.01),.2],bounds=([0,min_fc,0],[100,100000,100]),x_scale=[1,5000,1],loss='soft_l1',f_scale=.3,max_nfev=500)
        solutions.append((np.sum(residual(fit.x)**2),fit))
    fit=min(solutions,key=lambda v:v[0])[1]
    b,fc,c=fit.x
    return [float(b*scale),float(fc),float(c*scale)],mask,x,z

def corrected_fit(f,y,old,tau):
    # Mechanical parameters are refitted above a separately estimated
    # frequency-dependent floor. This does not alter prior alignment products.
    a0,g0,c0=old['amplitude_W_Hz'],old['gamma_HWHM_Hz'],old['centre_Hz']
    line=lambda x:lorentzian(x,a0,c0,g0,0)
    bp,mask,xb,yb=bg_fit(f,y,[c0],g0,line,tau)
    select=(np.abs(xb-c0)<max(1200,4*g0))&(np.abs(xb)>25)
    local=median_filter(yb,11)
    select &= ~binary_dilation((yb>5*local)&(yb>5*np.median(yb)),iterations=1)
    scale=max(a0,1e-17)
    bg=background(xb,bp)
    weights=np.maximum((line(xb[select])+bg[select])/scale,.2)
    def residual(q):
        model=lorentzian(xb[select],q[0],q[1],q[2],0)
        return (model-(yb[select]-bg[select])/scale)/weights
    fit=least_squares(residual,[a0/scale,c0,g0],bounds=([0,c0-400,10],[100,c0+400,1500]),x_scale=[1,100,200],max_nfev=1000)
    a,c,g=fit.x;a*=scale
    bp,mask,xb,yb=bg_fit(f,y,[c],g,lambda x:lorentzian(x,a,c,g,0),tau)
    bg=background(xb,bp)
    weights=np.maximum((lorentzian(xb[select],a,c,g,0)+bg[select])/scale,.2)
    fit=least_squares(residual,[a/scale,c,g],bounds=([0,c0-400,10],[100,c0+400,1500]),x_scale=[1,100,200],max_nfev=1000)
    a,c,g=fit.x;a*=scale
    return {'amplitude_W_Hz':float(a),'centre_Hz':float(c),'gamma_HWHM_Hz':float(g),'area_W':float(np.pi*a*g),'background_params':bp,'background_at_centre_W_Hz':float(background(c,bp)),'FWHM_Hz':float(2*g),'old_area_W':float(np.pi*a0*g0),'time_index':old['time_index'],'relative_area_change':float(a*g/(a0*g0)-1)}

def estimate_slope(cb,r):
    rid=r['conductance_run']
    x,v=cb[f'{rid}_gate'],cb[f'{rid}_voltage']*np.exp(1j*cb[f'{rid}_phase'])
    dx=float(np.median(np.diff(x)))
    vg=r['snapshot_ch06_V']
    slopes=[]
    for window in [7,11,21]:
        derivative=savgol_filter(v.real,window,3,deriv=1,delta=dx)+1j*savgol_filter(v.imag,window,3,deriv=1,delta=dx)
        slopes.append(float(abs(np.interp(vg,x,derivative.real)+1j*np.interp(vg,x,derivative.imag))))
    # Finite physical spans allow comparison of scans with different grid steps.
    physical=[]
    for width in [50e-6,100e-6,200e-6]:
        sel=np.abs(x-vg)<=max(width,3*dx)
        co=np.polynomial.polynomial.polyfit((x[sel]-vg)/1e-3,v[sel],3)
        physical.append(float(abs(co[1]/1e-3)))
    return slopes,physical

def compute():
    fits=json.loads((FOLDER/'aligned_report.json').read_text())
    details={r['run_id']:r for r in json.loads((OUT/'run_details.json').read_text())}
    readout=json.loads((OUT/'readout_snapshot_audit.json').read_text())
    records=[]
    with np.load(OUT/'conductance_calibration_cache.npz') as cb:
        for r in fits:
            if r['kind']!='Thermal':continue
            rid=r['spectrum_run'];good=[s for s in r['slice_fits'] if s['accepted']]
            base={k:r[k] for k in ['spectrum_number','spectrum_run','raw_run','T_spectrum_mK','conductance_run','snapshot_ch06_V','G_fraction','delta_time_s','accepted_time_slices']}
            sg,physical=estimate_slope(cb,r)
            base.update(nominal_mK=group(r['T_spectrum_mK']),voltage_slopes_SG_V_per_V=sg,voltage_slopes_physical_V_per_V=physical,slope_V_per_V=physical[1],cb_age_hours=abs(r['delta_time_s'])/3600)
            md=details[rid]['metadata'];sett=readout[str(rid)]
            base.update(probe_amp_instr_V=next(v for k,v in sett.items() if 'sigouts0_amplitudes0/' in k),gate_output_on=next(v for k,v in sett.items() if 'sigouts1/parameters/on' in k),demod_tau_s=next(v for k,v in sett.items() if 'demods3' in k and k.endswith('/timeconstant')),demod_rate_Hz=next(v for k,v in sett.items() if 'demods3' in k and k.endswith('/rate')))
            if not good:
                base.update(status='no resolved mechanical response',slice_background_fits=[])
                records.append(base);continue
            with np.load(OUT/'maps_cache'/f"raw_map_{r['raw_run']}.npz") as data:
                f=data['freq'];psd=data['voltage']**2/(50*r['rbw_Hz'])
            refits=[corrected_fit(f,psd[s['time_index']],s,base['demod_tau_s']) for s in good]
            area=np.array([s['area_W'] for s in refits]);oldareas=np.array([s['old_area_W'] for s in refits])
            centres=np.array([s['centre_Hz'] for s in good]);gamma=np.mean([s['gamma_HWHM_Hz'] for s in good])
            mean=psd.mean(0)
            # Direct all-eight integration includes weak slices, retaining signed
            # residuals. Lorentzian tails are corrected using the prior accepted
            # mean model; this is a sensitivity check, not independent thermometry.
            all_model=lambda xx:np.mean([lorentzian(xx,s['amplitude_W_Hz'],s['centre_Hz'],s['gamma_HWHM_Hz'],0) for s in good],axis=0)
            bp,mask,xb,yb=bg_fit(f,mean,centres,gamma,all_model,base['demod_tau_s'])
            direct=[]
            for halfwidth in [1500,2500]:
                centre=centres.mean();visible=(f>=centre-halfwidth)&(f<=centre+halfwidth)
                clean=mean.copy()
                bfx,bpy=bins(f,mean,8);local=median_filter(bpy,31)
                spur=(bpy>6*local)&(bpy>8*np.median(bpy))
                bad=np.abs(f)<10
                for freq in bfx[spur]:bad|=np.abs(f-freq)<5
                clean[bad]=np.interp(f[bad],f[~bad],clean[~bad])
                value=float(np.trapz((clean-background(f,bp))[visible],f[visible]))
                fraction=np.mean([(np.arctan((centre+halfwidth-s['centre_Hz'])/s['gamma_HWHM_Hz'])-np.arctan((centre-halfwidth-s['centre_Hz'])/s['gamma_HWHM_Hz']))/np.pi for s in good])
                direct.append(value/fraction)
            sensitivity=physical[1]
            proxy=50*area.mean()/sensitivity**2
            absf=md['probe_freq']+md['rlc_freq']+centres.mean()
            factor_f=(absf/121.894e6)**2
            base.update(status='analysed',slice_background_fits=refits,old_area_W=float(oldareas.mean()),area_W=float(area.mean()),area_slice_SD_W=float(area.std(ddof=1)),area_SEM_W=float(area.std(ddof=1)/np.sqrt(len(area))),area_relative_bg_change=float(area.mean()/oldareas.mean()-1),background_at_centre_W_Hz=float(np.mean([s['background_at_centre_W_Hz'] for s in refits])),peak_W_Hz=float(np.mean([s['amplitude_W_Hz'] for s in refits])),FWHM_Hz=float(np.mean([s['FWHM_Hz'] for s in refits])),equivalent_gate_variance_V2=float(proxy),stiffness_corrected_proxy_V2=float(proxy*factor_f),proxy_over_T_V2_per_K=float(proxy*factor_f/(r['T_spectrum_mK']/1000)),direct_all8_area_W=direct,all8_background_params=bp,absolute_frequency_Hz=float(absf),slice_numbers=[s['time_index']+1 for s in good])
            records.append(base)
            print('AREA',r['spectrum_number'],rid,'T',round(r['T_spectrum_mK'],2),'A_pW',round(area.mean()/1e-12,3),'old_pW',round(oldareas.mean()/1e-12,3),'bg_fW',round(base['background_at_centre_W_Hz']/1e-15,2),'R/T',round(base['proxy_over_T_V2_per_K']/1e-10,2),'direct_all8_pW',np.round(np.array(direct)/1e-12,2),flush=True)
    (RESULTS/'thermal_area_results.json').write_text(json.dumps(records,indent=2))
    fields=[k for k,v in records[0].items() if not isinstance(v,(dict,list))]
    for r in records:fields.extend(k for k,v in r.items() if k not in fields and not isinstance(v,(dict,list)))
    with (RESULTS/'thermal_area_summary.csv').open('w',newline='') as file:
        writer=csv.DictWriter(file,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(records)
    return records

if __name__=='__main__':
    compute()
