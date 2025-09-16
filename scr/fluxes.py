#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import numpy as np

# =========================================================
# AS_CONSTS: define constants as in bulk.m (as_consts)
# =========================================================
def as_consts():
    """
    Returns a dictionary with physical and meteorological constants
    following Fairall et al. (1996), Smith (1988), and COARE v2.0.

    Notes:
    - g: acceleration due to gravity [m/s^2]
    - sigmaSB: Stefan–Boltzmann constant [W/m^2/K^4]
    - eps_air: molecular weight ratio water/air
    - gas_const_R: gas constant for dry air [J/kg/K]
    - CtoK: conversion factor Celsius → Kelvin
    - kappa: von Kármán constant
    - Charnock_alpha: Charnock constant for open-ocean roughness length
    - R_roughness: limiting roughness Reynolds number for smooth flow
    - cpp: specific heat capacity of dry air [J/kg/K]
    - Ta_default, P_default: default values when inputs missing
    - Qsat_coeff: 0.98, reduces qsat by 2% over seawater
    - beta_conv: scaling constant for convective gustiness
    - CVB_depth: convective boundary layer depth [m]
    - min_gustiness: minimum gustiness [m/s]
    """
    return dict(
        g=9.8,
        sigmaSB=5.6697e-8,
        eps_air=0.62197,
        gas_const_R=287.04,
        CtoK=273.16,
        kappa=0.4,
        Charnock_alpha=0.011,
        R_roughness=0.11,
        cpp=1004.7,
        Ta_default=10,
        P_default=1020,
        Qsat_coeff=0.98,
        beta_conv=1.25,
        CVB_depth=600,
        min_gustiness=0.5,
    )

# =========================================================
# VISCAIR: kinematic viscosity of dry air
# Based on Andreas (1989), CRREL Report 89-11
# =========================================================
def viscair(Ta):
    return 1.326e-5 * (1 + 6.542e-3 * Ta + 8.301e-6 * Ta**2 - 4.84e-9 * Ta**3)

# =========================================================
# QSAT: specific humidity at saturation [kg/kg]
# Buck (1981), following COARE v2.5b formulation
# =========================================================
def qsat(Ta, Pa=None):
    const = as_consts()
    if Pa is None:
        Pa = const["P_default"]
    ew = 6.11210 * (1.0007 + 3.46e-6 * Pa) * np.exp(17.502 * Ta / (240.97 + Ta))
    return 0.62197 * ew / (Pa - 0.378 * ew)

# =========================================================
# CDNTC: neutral drag coefficient and u10
# Smith (1988), J. Geophys. Res., 93, 311–326
# =========================================================
def cdntc(sp, z, Ta=None):
    const = as_consts()
    if Ta is None:
        Ta = const["Ta_default"]

    visc = viscair(Ta)
    sp = sp + 0.1 * (sp == 0)  # avoid division by zero
    tol = 1e-5
    ustar_old = np.zeros_like(sp)
    ustar = 0.036 * sp

    # Iterative solution for z0 and ustar
    while np.any(np.abs(ustar - ustar_old) > tol):
        ustar_old = ustar.copy()
        z0 = const["Charnock_alpha"] / const["g"] * ustar_old**2 + const["R_roughness"] * visc / ustar_old
        ustar = sp * const["kappa"] / np.log(z / z0)

    sqrcd = const["kappa"] / np.log(10 / z0)
    cdrg = sqrcd**2
    u10 = ustar / sqrcd
    return cdrg, u10

# =========================================================
# PSIUTC & PSITTC: stability correction functions
# Following TOGA-COARE (Fairall et al. 1996), with Rogers weighting
# =========================================================
def psiutc(zet):
    """
    Velocity profile function ψ_m(z/L).

    Stable: ψ_m = -4.7·(z/L)
    Unstable: weighted combination of Dyer (1974) and free convection limit
    """
    c13 = 1 / 3
    sq3 = np.sqrt(3)
    y = -4.7 * zet
    jj = zet < 0
    if np.any(jj):
        zneg = zet[jj]
        x1 = (1 - 16 * zneg) ** 0.25
        y1 = 2 * np.log((1 + x1) / 2) + np.log((1 + x1**2) / 2) - 2 * np.arctan(x1) + np.pi / 2
        x2 = (1 - 12.87 * zneg) ** c13
        y2 = 1.5 * np.log(c13 * (x2**2 + x2 + 1)) - sq3 * np.arctan((2 * x2 + 1) / sq3) + np.pi / sq3
        F = 1 / (1 + zneg**2)
        y[jj] = F * y1 + (1 - F) * y2
    return y

def psittc(zet):
    """
    Temperature/humidity profile function ψ_h(z/L).

    Stable: ψ_h = -4.7·(z/L)
    Unstable: weighted combination of Dyer (1974) and free convection limit
    """
    c13 = 1 / 3
    sq3 = np.sqrt(3)
    y = -4.7 * zet
    jj = zet < 0
    if np.any(jj):
        zneg = zet[jj]
        x1 = (1 - 16 * zneg) ** 0.25
        y1 = 2 * np.log((1 + x1**2) / 2)
        x2 = (1 - 12.87 * zneg) ** c13
        y2 = 1.5 * np.log(c13 * (x2**2 + x2 + 1)) - sq3 * np.arctan((2 * x2 + 1) / sq3) + np.pi / sq3
        F = 1 / (1 + zneg**2)
        y[jj] = F * y1 + (1 - F) * y2
    return y

# =========================================================
# LKB: roughness Reynolds numbers for T and q
# Liu, Katsaros & Businger (1979), J. Atmos. Sci., 36, 1722–1735
# =========================================================
def LKB(Reu):
    Ret = 0.177 * np.ones_like(Reu)
    Req = 0.292 * np.ones_like(Reu)
    mask = (Reu > 0.11) & (Reu <= 0.825)
    Ret[mask] = 1.376 * Reu[mask] ** 0.929
    Req[mask] = 1.808 * Reu[mask] ** 0.826
    mask = (Reu > 0.825) & (Reu <= 3)
    Ret[mask] = 1.026 / Reu[mask] ** 0.599
    Req[mask] = 1.393 / Reu[mask] ** 0.528
    mask = (Reu > 3) & (Reu <= 10)
    Ret[mask] = 1.625 / Reu[mask] ** 1.018
    Req[mask] = 1.956 / Reu[mask] ** 0.87
    mask = (Reu > 10) & (Reu <= 30)
    Ret[mask] = 4.661 / Reu[mask] ** 1.475
    Req[mask] = 4.994 / Reu[mask] ** 1.297
    mask = Reu > 30
    Ret[mask] = 34.904 / Reu[mask] ** 2.067
    Req[mask] = 30.79 / Reu[mask] ** 1.845
    return Ret, Req

# =========================================================
# COOL_SKIN: correction for cool-skin effect (placeholder)
# =========================================================
def cool_skin(sal, Ts, rho, cpp, Pa, U_star, T_star, Q_star, dlw, dsw, nsw, delta, g, gas_const_R, CtoK, Qsat_coeff):
    # Placeholder: implements surface skin cooling correction
    # Normally based on Fairall et al. (1996), eqns. 23–28
    Dter = np.zeros_like(Ts)
    Dqer = np.zeros_like(Q_star)
    delta_out = delta
    return delta_out, Dter, Dqer

# =========================================================
# BULK_FLUXES: Python port of bulk.m (Fairall et al. 1996, COARE v2.0)
# =========================================================
def bulk_fluxes(ur, zr, Ta, zt, rh, zq, Pa, Ts, sal=None, dlw=None, dsw=None, nsw=None):
    """
    Computes surface fluxes using the bulk aerodynamic method.
    Python port of Fairall et al. (1996), TOGA-COARE v2.0 bulk.m.

    Output:
        A = [Hs Hl Hl_webb stress U_star T_star Q_star L zetu CD CT CQ RI (Dter)]
    Units:
        Hs, Hl, Hl_webb: W/m^2 (positive INTO ocean)
        stress: N/m^2
        U_star: m/s
        T_star: °C
        Q_star: kg/kg
        L: m
        CD, CT, CQ: nondimensional transfer coefficients
        RI: bulk Richardson number
        Dter: cool-skin temperature diff [°C] if enabled
    """
    # --- Convert inputs to arrays (as in MATLAB forcing column vectors)
    ur = np.atleast_1d(ur).astype(float).flatten()
    Ta = np.atleast_1d(Ta).astype(float).flatten()
    rh = np.atleast_1d(rh).astype(float).flatten()
    Ts = np.atleast_1d(Ts).astype(float).flatten()
    Pa = np.atleast_1d(Pa).astype(float).flatten()
    zr = np.atleast_1d(zr).astype(float).flatten()
    zt = np.atleast_1d(zt).astype(float).flatten()
    zq = np.atleast_1d(zq).astype(float).flatten()

    M = ur.size
    def expand(x): return x * np.ones(M) if x.size == 1 else x
    rh, Pa, zr, zt, zq = map(expand, [rh, Pa, zr, zt, zq])

    use_cool = sal is not None and dlw is not None and dsw is not None and nsw is not None
    if use_cool:
        sal = expand(np.atleast_1d(sal).flatten())
        dlw = expand(np.atleast_1d(dlw).flatten())
        dsw = expand(np.atleast_1d(dsw).flatten())
        nsw = expand(np.atleast_1d(nsw).flatten())

    # --- Constants
    const = as_consts()
    g, kappa, cpp = const["g"], const["kappa"], const["cpp"]
    eps_air, gas_const_R, CtoK = const["eps_air"], const["gas_const_R"], const["CtoK"]

    # --- Initial variables
    visc = viscair(Ta)
    Qsats = const["Qsat_coeff"] * qsat(Ts, Pa)
    Q = rh * 0.01 * qsat(Ta, Pa)  # specific humidity of air
    ii = Q == 0
    if np.any(ii):
        Q[ii] = 0.01 * rh[ii] * qsat(Ta[ii], Pa[ii])
    Tkelvin = Ta + CtoK
    Tv = Tkelvin * (1 + (1 / eps_air - 1) * Q)
    rho = 100 * Pa / (gas_const_R * Tv)
    Dt = (Ta + 0.0098 * zt) - Ts
    Dq = Q - Qsats

    # --- Initial neutral guess
    S = np.sqrt(ur**2 + const["min_gustiness"]**2)
    cdnhf, _ = cdntc(S, zr, Ta)
    z0t = 7.5e-5
    ctnhf = kappa / np.log(zt / z0t)
    z0q = z0t
    cqnhf = kappa / np.log(zq / z0q)
    U_star = cdnhf * S
    T_star = ctnhf * Dt
    Q_star = cqnhf * Dq
    Dter = np.zeros_like(Ts)
    Dqer = np.zeros_like(Q_star)
    delta = 0.001 * np.ones_like(Ts) if use_cool else None
    Reu = Ret = Req = np.zeros_like(U_star)

    # --- Iteration loop (up to 80 iterations, as in bulk.m)
    for it in range(80):
        ReuO, RetO, ReqO = Reu.copy(), Ret.copy(), Req.copy()

        # Monin-Obukhov length L
        o61 = 1 / eps_air - 1
        bs = g * (T_star * (1 + o61 * Q) + o61 * Tkelvin * Q_star) / Tv
        L = U_star**2 / (kappa * bs)
        stable_idx = (L < zr / 3) & (L > 0)
        L[stable_idx] = zr[stable_idx] / 3

        # Stability parameters
        zetu, zett, zetq = zr / L, zt / L, zq / L

        # Surface roughness length
        z0 = (const["Charnock_alpha"] / g) * U_star**2 + const["R_roughness"] * visc / U_star

        # Update U_star with stability corrections
        cdnhf = kappa / (np.log(zr / z0) - psiutc(zetu))
        U_star = cdnhf * S
        Reu = z0 * U_star / visc
        Ret, Req = LKB(Reu)

        # Temperature/humidity roughness
        z0t = visc * Ret / U_star
        z0q = visc * Req / U_star
        cthf = kappa / (np.log(zt / z0t) - psittc(zett))
        cqhf = kappa / (np.log(zq / z0q) - psittc(zetq))
        T_star = cthf * (Dt + Dter)
        Q_star = cqhf * (Dq + Dqer)

        # Gustiness
        x = -const["CVB_depth"] / (kappa * L)
        Ws = U_star * np.sign(x) * np.abs(x) ** (1 / 3)
        wg = const["min_gustiness"] * np.ones_like(Ws)
        unstable = zetu < 0
        wg[unstable] = np.maximum(const["min_gustiness"], const["beta_conv"] * Ws[unstable])
        S = np.sqrt(ur**2 + wg**2)

        # Cool-skin correction
        if use_cool:
            delta, Dter, Dqer = cool_skin(
                sal, Ts - Dter, rho, cpp, Pa, U_star, T_star, Q_star,
                dlw, dsw, nsw, delta, g, gas_const_R, CtoK, const["Qsat_coeff"]
            )

    # --- Convergence check
    tol = 0.001
    mask = (np.abs(Reu - ReuO) > tol) | (np.abs(Ret - RetO) > tol) | (np.abs(Req - ReqO) > tol)
    if np.any(mask):
        print(f"Warning: no convergence for {mask.sum()} values (indices {np.where(mask)[0]})")

    # --- Final fluxes
    Le = (2.501 - 0.00237 * (Ts - Dter)) * 1e6
    Hs = rho * cpp * U_star * T_star
    Hl = rho * Le * U_star * Q_star
    CD = (U_star / S) ** 2
    CT = U_star * T_star / (S * (Dt + Dter))
    CQ = U_star * Q_star / (S * (Dq + Dqer))
    stress = rho * CD * S * ur
    RI = g * zr * (Dt + Dter + (1 / eps_air - 1) * Tkelvin * (Dq + Dqer)) / (Tv * S**2)

    # Webb correction
    W = 1.61 * U_star * Q_star + (1 + 1.61 * Q) * U_star * T_star / Tkelvin
    Hl_webb = rho * Le * W * Q

    # --- Output
    if use_cool:
        A = np.vstack([Hs, Hl, Hl_webb, stress, U_star, T_star, Q_star, L, zetu, CD, CT, CQ, RI, Dter]).T
    else:
        A = np.vstack([Hs, Hl, Hl_webb, stress, U_star, T_star, Q_star, L, zetu, CD, CT, CQ, RI]).T
    return A
