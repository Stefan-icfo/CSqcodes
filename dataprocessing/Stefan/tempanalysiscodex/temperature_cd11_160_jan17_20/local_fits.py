"""Narrow mechanical Lorentzian over an independently flexible smooth floor.

Fits use the saved offset-frequency axis. The background is a low-degree
Bernstein polynomial on the fit interval. No second compression is performed.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from math import comb


def basis(f,interval,degree):
    u=(np.asarray(f)-interval[0])/(interval[1]-interval[0])
    return np.column_stack([comb(degree,j)*u**j*(1-u)**(degree-j) for j in range(degree+1)])


def background(f,fit):
    return basis(f,fit['fit_window_Hz'],fit['background_degree'])@np.asarray(fit['background_controls_W_Hz'])


def lorentzian(f,fit):
    return fit['amplitude_W_Hz']/(1+((np.asarray(f)-fit['centre_Hz'])/fit['gamma_HWHM_Hz'])**2)


def model(f,fit):
    return lorentzian(f,fit)+background(f,fit)


def pooled_fit(f,y,hint=None,halfwidth=1500.,degree=2):
    f=np.asarray(f,float);y=np.asarray(y,float)
    mean=y.mean(axis=0) if y.ndim==2 else y
    if hint is None:hint=float(f[np.argmax(gaussian_filter1d(mean,2))])
    use=abs(f-hint)<=halfwidth
    x=f[use];z=mean[use];interval=[float(x[0]),float(x[-1])]
    B=basis(x,interval,degree);scale=float(np.median(z));zs=z/scale
    width_ref=120.;xx=(x-hint)/width_ref
    weights=1/np.maximum(gaussian_filter1d(zs,3),.1)
    floor=max(float(np.percentile(zs,15)),.01)
    height=max(float(zs.max())-floor,.1)
    lower=[0.,-3.,max(float(np.median(np.diff(f)))/2/width_ref,.02)]+[0.]*(degree+1)
    upper=[np.inf,3.,800./width_ref]+[np.inf]*(degree+1)

    def prediction(p):
        H,c,g=p[:3]
        return H/(1+((xx-c)/g)**2)+B@p[3:]

    def residual(p):return (prediction(p)-zs)*weights

    fits=[]
    for gamma in (60.,120.,240.):
        seed=[height,0.,gamma/width_ref]+[floor]*(degree+1)
        result=least_squares(residual,seed,bounds=(lower,upper),max_nfev=180,
                             ftol=1e-8,xtol=1e-8,gtol=1e-8)
        fits.append((float(result.fun@result.fun),result))
    score,result=min(fits,key=lambda pair:pair[0]);p=result.x
    gamma=float(p[2]*width_ref);H=float(p[0]*scale);centre=float(hint+p[1]*width_ref)
    covariance=np.linalg.pinv(result.jac.T@result.jac)*score/max(1,len(x)-len(p))
    area_error=float(np.sqrt(max(0.,(np.pi*scale*width_ref)**2*(p[2]**2*covariance[0,0]+p[0]**2*covariance[2,2]+2*p[0]*p[2]*covariance[0,2]))))
    flags=[]
    if np.any(result.active_mask):flags.append('one or more parameters at bound')
    return {'amplitude_W_Hz':H,'centre_Hz':centre,'gamma_HWHM_Hz':gamma,
            'area_W':float(np.pi*H*gamma),'area_error_W':area_error,
            'background_controls_W_Hz':(p[3:]*scale).tolist(),'background_degree':degree,
            'fit_window_Hz':interval,'fit_halfwidth_saved_Hz':halfwidth,
            'relative_residual_RMS':float(np.sqrt(np.mean(result.fun**2))),
            'success':bool(result.success),'quality_flags':flags,
            'nominal_covariance_note':'Fit covariance omits shared background choice and acquisition compression statistics; primary area SEM comes from independent40-frame blocks.'}


class ProjectedShape:
    """Signed linear H/background coefficients with two nonlinear shape terms."""
    def __init__(self,f,pooled):
        f=np.asarray(f,float);lo,hi=pooled['fit_window_Hz'];self.use=(f>=lo)&(f<=hi)
        self.f=f[self.use];self.seed=pooled;self.ref=pooled['gamma_HWHM_Hz']
        self.scale=float(np.median(model(self.f,pooled)))
        self.w=self.scale/np.maximum(model(self.f,pooled),self.scale*.1)
        self.B=basis(self.f,pooled['fit_window_Hz'],pooled['background_degree'])
        self.Bw=self.B*self.w[:,None];self.Q=np.linalg.qr(self.Bw,mode='reduced')[0]
        self.x=(self.f-pooled['centre_Hz'])/self.ref

    def fit(self,row):
        row=np.asarray(row,float)[self.use]
        z=row/self.scale*self.w;zperp=z-self.Q@(self.Q.T@z)
        def evaluate(p):
            ell=self.w/(1+((self.x-p[0])/np.exp(p[1]))**2)
            perp=ell-self.Q@(self.Q.T@ell)
            H=float(perp@zperp/max(float(perp@perp),1e-20))
            return zperp-H*perp,H,ell
        result=least_squares(lambda p:evaluate(p)[0],[0.,0.],
                             bounds=([-3.,np.log(.25)],[3.,np.log(min(4.,800/self.ref))]),
                             max_nfev=60,ftol=2e-6,xtol=2e-6,gtol=2e-6)
        _,H,ell=evaluate(result.x)
        coeff=np.linalg.lstsq(self.Bw,z-H*ell,rcond=None)[0]*self.scale
        gamma=float(self.ref*np.exp(result.x[1]));centre=float(self.seed['centre_Hz']+result.x[0]*self.ref)
        flags=[]
        if H<0:flags.append('negative signed diagnostic area')
        if np.any(result.active_mask):flags.append('shape at bound')
        if not result.success:flags.append('optimizer evaluation limit; estimate retained')
        return {'amplitude_W_Hz':float(H*self.scale),'centre_Hz':centre,'gamma_HWHM_Hz':gamma,
                'area_W':float(np.pi*H*self.scale*gamma),'background_controls_W_Hz':coeff.tolist(),
                'background_degree':self.seed['background_degree'],'fit_window_Hz':self.seed['fit_window_Hz'],
                'success':bool(result.success),'quality_flags':flags}

    def fixed_areas(self,rows,shape):
        rows=np.asarray(rows,float)[:,self.use]
        L=1/(1+((self.f-shape['centre_Hz'])/shape['gamma_HWHM_Hz'])**2)
        matrix=np.column_stack([L,self.B])*self.w[:,None]
        coeff=np.linalg.lstsq(matrix,(rows/self.scale*self.w).T,rcond=None)[0]*self.scale
        return coeff[0]*np.pi*shape['gamma_HWHM_Hz']

