#!/usr/bin/env python3
"""Exact weak-field reference for a hemispherical drop on a rigid reflector.

Mirror construction. A liquid hemisphere of radius a sits on a rigid plane
reflector (y = 0) at a pressure antinode of a plane standing wave
p_inc = P0 cos(k y). Without gravity and with a contact angle of 90 degrees
(contact line free to slide), the hemisphere and its mirror image form a
free sphere centred at the antinode of a standing wave in free space:

  acoustics  the rigid wall is the symmetry plane of the even field, so the
             total field is the fluid-sphere solution for the incident
             standing wave (multipole series, even orders only);
  statics    the liquid pressure is uniform; at the interface
             p_l - p_g = sigma kappa - Prad, so sigma kappa - Prad is
             constant, and the 90-degree contact angle is the smoothness of
             the even extension at the equator.

Prad is the normal radiation traction of the solver (radiationTraction.H,
normalMomentumFlux on):

  Prad = 1/4 (kappa_l - kappa_g)|P|^2 + 1/4 (rho_l - rho_g)|V_n|^2
       + 1/4 (1/rho_g - 1/rho_l)|grad_t P|^2/omega^2,

positive Prad pulling the interface into the gas. For a weak field the
surface r = a(1 + sum_l eps_l P_l(cos theta)), theta from the y axis, has

  eps_l = a Prad_l / ((l - 1)(l + 2) sigma),   l = 2, 4, ...,

with Prad = sum_l Prad_l P_l(cos theta) on the undeformed sphere; eps_0 = 0
(volume) and the odd orders vanish. The liquid moments
M_l = int_liquid r^l P_l(cos theta) dV of the hemisphere change by
dM_l = 2 pi a^(l+3) eps_l/(2l + 1). Both are first order in Prad, i.e. in
P0^2; the neglected terms are O(eps^2).

Convention exp(-i omega t), outgoing h_l = j_l + i y_l, as in
../../penetrableSpherePML/sphere_reference.py. |P|^2 and the traction do not
depend on the convention.
"""
import json
import numpy as np
from scipy.special import spherical_jn as jn, spherical_yn as yn, eval_legendre

# Water drop in air at the levitator frequency (caseParams.sh)
A, F, SIGMA = 1e-3, 25250.0, 0.072
RHOG, CG, RHOL, CL = 1.2, 343.0, 998.3, 1480.0
LMAX = 40


def hn(l, x, derivative=False):
    return jn(l, x, derivative) + 1j*yn(l, x, derivative)


def wavenumbers(f=F, cg=CG, cl=CL):
    w = 2*np.pi*f
    return w, w/cg, w/cl


def coefficients(P0, a=A, f=F, rhog=RHOG, cg=CG, rhol=RHOL, cl=CL, lmax=LMAX):
    """Incident (c_l), scattered (A_l) and interior (B_l) coefficients.

    P0 cos(k y) = sum_l c_l j_l(k r) P_l, c_l = P0 (2l+1) (-1)^(l/2) for even
    l. p and rho^-1 dp/dr are continuous at r = a.
    """
    _, kg, kl = wavenumbers(f, cg, cl)
    c = np.zeros(lmax + 1, complex)
    Al = np.zeros(lmax + 1, complex)
    Bl = np.zeros(lmax + 1, complex)
    for l in range(0, lmax + 1, 2):
        c[l] = P0*(2*l + 1)*(-1)**(l//2)
        M = np.array([[hn(l, kg*a), -jn(l, kl*a)],
                      [kg/rhog*hn(l, kg*a, True), -kl/rhol*jn(l, kl*a, True)]], complex)
        rhs = np.array([-c[l]*jn(l, kg*a), -c[l]*kg/rhog*jn(l, kg*a, True)], complex)
        Al[l], Bl[l] = np.linalg.solve(M, rhs)
    return c, Al, Bl


def pressure(points, P0, a=A, f=F, rhog=RHOG, cg=CG, rhol=RHOL, cl=CL, lmax=LMAX):
    """Total complex pressure at points (x, y, z); the axis is y."""
    _, kg, kl = wavenumbers(f, cg, cl)
    c, Al, Bl = coefficients(P0, a, f, rhog, cg, rhol, cl, lmax)
    pts = np.asarray(points, float)
    r = np.linalg.norm(pts, axis=1)
    mu = np.divide(pts[:, 1], r, out=np.ones_like(r), where=r > 0)
    inside = r < a
    p = np.zeros(len(r), complex)
    p[~inside] = P0*np.cos(kg*pts[~inside, 1])
    for l in range(0, lmax + 1, 2):
        P = eval_legendre(l, mu)
        p[~inside] += Al[l]*hn(l, kg*r[~inside])*P[~inside]
        p[inside] += Bl[l]*jn(l, kl*r[inside])*P[inside]
    if not np.isfinite(p).all():
        raise ValueError("non-finite reference pressure")
    return p


def surface(mu, P0, a=A, f=F, rhog=RHOG, cg=CG, rhol=RHOL, cl=CL, lmax=LMAX):
    """P, dP/dr and dP/dmu at r = a from the gas side."""
    _, kg, _ = wavenumbers(f, cg, cl)
    c, Al, _ = coefficients(P0, a, f, rhog, cg, rhol, cl, lmax)
    mu = np.asarray(mu, float)
    p = np.zeros(mu.shape, complex); dr = np.zeros(mu.shape, complex)
    dmu = np.zeros(mu.shape, complex)
    for l in range(0, lmax + 1, 2):
        rad = c[l]*jn(l, kg*a) + Al[l]*hn(l, kg*a)
        drad = kg*(c[l]*jn(l, kg*a, True) + Al[l]*hn(l, kg*a, True))
        P = eval_legendre(l, mu)
        # dP_l/dmu = l (mu P_l - P_{l-1})/(mu^2 - 1)
        dP = np.zeros_like(mu) if l == 0 else \
            l*(mu*P - eval_legendre(l - 1, mu))/np.where(abs(mu) < 1, mu**2 - 1, -1e-300)
        p += rad*P; dr += drad*P; dmu += rad*dP
    return p, dr, dmu


def traction(mu, P0, a=A, f=F, rhog=RHOG, cg=CG, rhol=RHOL, cl=CL, lmax=LMAX):
    """Normal radiation traction of radiationTraction.H on the sphere."""
    w, _, _ = wavenumbers(f, cg, cl)
    p, dr, dmu = surface(mu, P0, a, f, rhog, cg, rhol, cl, lmax)
    kapg, kapl = 1/(rhog*cg**2), 1/(rhol*cl**2)
    vn2 = abs(dr)**2/(w*rhog)**2
    gradt2 = (1 - np.asarray(mu)**2)*abs(dmu)**2/a**2
    return 0.25*((kapl - kapg)*abs(p)**2 + (rhol - rhog)*vn2
                 + (1/rhog - 1/rhol)*gradt2/w**2)


def legendre_even(fun, lmax=16, nq=200):
    """Coefficients f_l of an even function of mu, from mu in [0, 1]."""
    x, wq = np.polynomial.legendre.leggauss(nq)
    mu, wq = 0.5*(x + 1), 0.5*wq
    fv = fun(mu)
    return {l: (2*l + 1)*float(np.sum(wq*fv*eval_legendre(l, mu)))
            for l in range(0, lmax + 1, 2)}


def deformation(P0, a=A, sigma=SIGMA, lmax=16, **kw):
    """Linear static deformation: Prad_l, eps_l, dM_l and derived sizes."""
    pl = legendre_even(lambda m: traction(m, P0, a, **kw), lmax)
    eps = {l: (a*pl[l]/((l - 1)*(l + 2)*sigma) if l >= 2 else 0.0) for l in pl}
    dM = {l: 2*np.pi*a**(l + 3)*eps[l]/(2*l + 1) for l in eps}
    return dict(P0=P0, PradCoeffs=pl, eps=eps, dM=dM,
                dHeight=a*sum(eps.values()),
                dBaseRadius=a*sum(e*eval_legendre(l, 0.0) for l, e in eps.items()))


def amplitude_for(eps2, a=A, sigma=SIGMA, **kw):
    """P0 giving eps_2 (the deformation is proportional to P0^2)."""
    return float(np.sqrt(eps2/deformation(1.0, a, sigma, **kw)["eps"][2]))


def kappa_axisym(theta, r, a):
    """Sum of principal curvatures of the surface r(theta) (sphere: 2/a)."""
    dr = np.gradient(r, theta, edge_order=2)
    d2r = np.gradient(dr, theta, edge_order=2)
    s = np.sqrt(r**2 + dr**2)
    k1 = (r**2 + 2*dr**2 - r*d2r)/s**3
    # second curvature: normal curvature in the azimuthal direction
    k2 = (r*np.sin(theta) - dr*np.cos(theta))/(s*r*np.sin(theta))
    return k1 + k2


def self_check(P0=1000.0):
    w, kg, kl = wavenumbers()
    c, Al, Bl = coefficients(P0)
    mu = np.cos(np.linspace(0, np.pi, 91))
    out = {}
    # Interface conditions from both sides with analytic radial derivatives
    pe = sum((c[l]*jn(l, kg*A) + Al[l]*hn(l, kg*A))*eval_legendre(l, mu)
             for l in range(0, LMAX + 1, 2))
    pi = sum(Bl[l]*jn(l, kl*A)*eval_legendre(l, mu) for l in range(0, LMAX + 1, 2))
    ve = sum(kg/RHOG*(c[l]*jn(l, kg*A, True) + Al[l]*hn(l, kg*A, True))*eval_legendre(l, mu)
             for l in range(0, LMAX + 1, 2))
    vi = sum(kl/RHOL*Bl[l]*jn(l, kl*A, True)*eval_legendre(l, mu)
             for l in range(0, LMAX + 1, 2))
    out["pressureJump"] = float(np.max(abs(pe - pi))/np.max(abs(pe)))
    out["velocityJump"] = float(np.max(abs(ve - vi))/np.max(abs(ve)))
    # Incident expansion against P0 cos(k y) on a sphere of radius 2a
    r2 = 2*A
    inc = sum(c[l]*jn(l, kg*r2)*eval_legendre(l, mu) for l in range(0, LMAX + 1, 2))
    out["incidentExpansion"] = float(np.max(abs(inc - P0*np.cos(kg*r2*mu)))/P0)
    # Homogeneous limit (drop = gas): no scattering
    pts = np.c_[np.linspace(0, 3*A, 25), np.linspace(-3*A, 3*A, 25), np.zeros(25)]
    ph = pressure(pts, P0, rhol=RHOG, cl=CG)
    out["homogeneousLimit"] = float(np.max(abs(ph - P0*np.cos(kg*pts[:, 1])))/P0)
    # Rigid wall: dp/dy = 0 on y = 0 (finite difference across the plane)
    xs = np.linspace(1.05*A, 4*A, 20); dy = 1e-9
    pp = pressure(np.c_[xs, dy + 0*xs, 0*xs], P0)
    pm = pressure(np.c_[xs, -dy + 0*xs, 0*xs], P0)
    out["wallNormalGradient"] = float(np.max(abs(pp - pm))/(2*dy)/(kg*P0))
    # Truncation and quadrature
    q = np.c_[np.linspace(0, 4*A, 40), np.linspace(0, 4*A, 40), np.zeros(40)]
    out["truncation40vs60"] = float(np.max(abs(pressure(q, P0) - pressure(q, P0, lmax=60)))/P0)
    d1 = deformation(P0); d2 = deformation(P0, lmax=24)
    out["eps2_quadratureVsLmax"] = float(abs(d1["eps"][2] - d2["eps"][2])/abs(d1["eps"][2]))
    # Prad even in mu (mirror symmetry)
    m = np.linspace(0.01, 0.99, 50)
    out["tractionOddPart"] = float(np.max(abs(traction(m, P0) - traction(-m, P0)))
                                   / np.max(abs(traction(m, P0))))
    # Linear Young-Laplace: sigma kappa - Prad constant on the predicted shape
    th = np.linspace(0.02, np.pi/2, 4001)
    d = deformation(P0)
    def resid(scale):
        r = A*(1 + scale*sum(e*eval_legendre(l, np.cos(th)) for l, e in d["eps"].items()))
        g = SIGMA*kappa_axisym(th, r, A) - scale*traction(np.cos(th), P0)
        g = g[50:-50]
        return float(np.max(g) - np.min(g))
    # the residual must fall like scale^2 (second order); ratio ~ 4 for scale 2x
    out["youngLaplaceResidual_scale1"] = resid(1.0)
    out["youngLaplaceResidual_scale0.5"] = resid(0.5)
    out["youngLaplaceUnbalanced_scale1"] = float(np.ptp(traction(np.cos(th), P0)[50:-50]))
    return out


def summary(eps2=0.02):
    P0 = amplitude_for(eps2)
    d = deformation(P0)
    w, kg, _ = wavenumbers()
    return dict(ka=kg*A, P0=P0, incidentSPLdB=20*np.log10(P0/np.sqrt(2)/2e-5),
                eps={l: d["eps"][l] for l in (2, 4, 6, 8)},
                PradCoeffs={l: d["PradCoeffs"][l] for l in (0, 2, 4, 6)},
                dM={l: d["dM"][l] for l in (2, 4, 6)},
                dHeight=d["dHeight"], dBaseRadius=d["dBaseRadius"])


if __name__ == "__main__":
    print(json.dumps({"selfCheck": self_check(), "eps2=0.02": summary()}, indent=2))
