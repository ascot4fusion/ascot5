/**
 * @file physlib.h
 * Methods to evaluate elementary physical quantities
 */
#ifndef PHYSLIB_H
#define PHYSLIB_H

#include "consts.h"
#include "defines.h"
#include "mathlib.h"
#include "parallel.h"
#include <math.h>

/**
 * Evaluate Lorentz factor from speed.
 *
 * \f$ \gamma = \sqrt{\frac{1}{1-v^2/c^2}}\f$
 *
 * where
 *
 * - \f$v\f$ is speed [m/s]
 */
#define physlib_gamma_vnorm(v)                                                 \
    (sqrt(1.0 / ((1.0 - (v) / CONST_C) * (1.0 + (v) / CONST_C))))

/**
 * Evaluate speed from Lorentz factor.
 *
 * \f$ v = \sqrt{1 - \frac{1}{\gamma^2}}c\f$
 *
 * where
 *
 * - \f$v\f$ is speed [m/s]
 */
#define physlib_vnorm_gamma(gamma)                                             \
    (sqrt((1.0 - 1.0 / (gamma)) * (1.0 + 1.0 / (gamma))) * CONST_C)

/**
 * Evaluate Lorentz factor from momentum norm.
 *
 * \f$\gamma = \sqrt{1 + \left(\frac{p}{mc}\right)^2}\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$p\f$ is momentum norm [kg m/s]
 */
#define physlib_gamma_pnorm(m, p)                                              \
    (sqrt(1.0 + ((p) * (p)) / ((m) * (m) * CONST_C2)))

/**
 * Evaluate momentum norm from Lorentz factor.
 *
 * \f$p = (\gamma^2 - 1)^{1/2} m c\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$\gamma\f$ is the Lorentz factor
 */
#define physlib_pnorm_gamma(m, gamma)                                          \
    (sqrt(((gamma) - 1.0) * ((gamma) + 1.0)) * (m) * CONST_C)

/**
 * Evaluate Lorentz factor from magnetic moment and parallel velocity.
 *
 * \f$\gamma = \sqrt{\frac{1 + (2\mu B/mc^2)}{1 - v_\parallel^2/c^2}}\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$\mu\f$ is magnetic moment [J/T]
 * - \f$v_\parallel\f$ is parallel velocity [m/s]
 * - \f$B\f$ is magnetic field norm [T]
 */
#define physlib_gamma_vpar(m, mu, vpar, B)                                     \
    (sqrt(                                                                     \
        (1.0 + (2.0 * (mu) * (B)) / ((m) * CONST_C2)) /                        \
        ((1.0 - (vpar) / CONST_C) * (1.0 + (vpar) / CONST_C))))

/**
 * Evaluate Lorentz factor from magnetic moment and parallel momentum.
 *
 * \f$\gamma = \sqrt{1 + 2\mu B/mc^2 + (p_\parallel/mc)^2}\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$\mu\f$ is magnetic moment [J/T]
 * - \f$p_\parallel\f$ is parallel momentum [kg m/s]
 * - \f$B\f$ is magnetic field norm [T]
 */
#define physlib_gamma_ppar(m, mu, ppar, B)                                     \
    (sqrt(1.0 + 2.0 * (mu) * (B) / ((m) * CONST_C2) +                          \
          ((ppar) / ((m) * CONST_C)) * ((ppar) / ((m) * CONST_C))))
/**
 * Evaluate kinetic energy [J] from Lorentz factor.
 *
 * \f$E_\mathrm{kin}=(\gamma - 1) * m c^2\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$\gamma\f$ is the Lorentz factor
 */
#define physlib_Ekin_gamma(m, gamma) (((gamma) - 1.0) * (m) * CONST_C2)

/**
 * Evaluate Lorentz factor from kinetic energy [J].
 *
 * \f$\gamma = \frac{E_\mathrm{kin}}{m c^2} + 1\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$\gamma\f$ is the Lorentz factor
 */
#define physlib_gamma_Ekin(m, ekin) ((ekin) / ((m) * CONST_C2) + 1.0)

/**
 * Evaluate kinetic energy [J] from momentum norm.
 *
 * \f$E_\mathrm{kin}=(\gamma(p) - 1) * m c^2\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$p\f$ is momentum norm [kg m/s]
 */
#define physlib_Ekin_pnorm(m, p)                                               \
    (((p) * (p)) / ((m) * (physlib_gamma_pnorm(m, p) + 1.0)))

/**
 * Evaluate kinetic energy [J] from magnetic moment and parallel momentum.
 *
 * \f$E_\mathrm{kin}=(\gamma(m, \mu, p_\parallel, B) - 1) * m c^2\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$\mu\f$ is the magnetic moment [J/T]
 * - \f$p_\parallel\f$ is parallel momentum [kg m/s]
 * - \f$B\f$ is the magnitude of magnetic flux density
 */
#define physlib_Ekin_ppar(m, mu, ppar, B)                                      \
    ((physlib_gamma_ppar(m, mu, ppar, B) - 1.0) * (m) * CONST_C2)

/**
 * Evaluate speed [m/s] from momentum norm.
 *
 * \f$v = p/\gamma(p)m\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$p\f$ is momentum norm [kg m/s]
 */
#define physlib_vnorm_pnorm(m, p)                                              \
    (((p) / (m)) / sqrt(1.0 + ((p) / ((m) * CONST_C)) * ((p) / ((m) *CONST_C))))

/**
 * Evaluate momentum norm [kg m/s] from speed.
 *
 * \f$p = \gamma(v)mv\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$v\f$ is speed [m/s]
 */
#define physlib_pnorm_vnorm(m, v) ((m) * (v) * physlib_gamma_vnorm(v))

/**
 * Evaluate guiding center parallel momentum [kg m/s] from momentum norm
 * and pitch.
 *
 * \f$p_\parallel = \xi p\f$
 *
 * where
 *
 * - \f$p\f$ is momentum norm [kg m/s]
 * - \f$\xi\f$ is pitch
 */
#define physlib_gc_ppar(p, xi) ((p) * (xi))

/**
 * Evaluate guiding center magnetic moment [J/T] from momentum norm and
 * pitch.
 *
 * \f$\mu = (1-\xi^2)p/(2mB)\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$p\f$ is momentum norm [kg m/s]
 * - \f$\xi\f$ is pitch
 * - \f$B\f$ is magnetic field norm [T]
 */
#define physlib_gc_mu(m, p, xi, B) \
    ((p) * (p) * (1.0 - (xi)) * (1.0 + (xi)) / (2 * (B) * (m)))

/**
 * Evaluate guiding center momentum norm [kg m/s] from parallel momentum
 * and magnetic moment.
 *
 * \f$p = \sqrt{\gamma(m,\mu,p_\parallel,B)^2 - 1} m c\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$\mu\f$ is magnetic moment [J/T]
 * - \f$p_\parallel\f$ is parallel momentum [kg m/s]
 * - \f$B\f$ is magnetic field norm [T]
 */
#define physlib_gc_p(m, mu, ppar, B) \
    (sqrt((ppar) * (ppar) + 2.0 * (m) * (mu) * (B)))

/**
 * Evaluate guiding center pitch from parallel momentum and magnetic
 * moment.
 *
 * \f$\xi = p_\parallel / p(m,\mu,p_\parallel,B) \f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$\mu\f$ is magnetic moment [J/T]
 * - \f$p_\parallel\f$ is parallel momentum [kg m/s]
 * - \f$B\f$ is magnetic field [T]
 */
#define physlib_gc_xi(m, mu, ppar, B) ((ppar) / physlib_gc_p(m, mu, ppar, B))

/**
 * Evaluate gyroradius [m] from momentum vector.
 *
 * \f$\rho_g = \frac{\sqrt{p^2-(\mathbf{p}\cdot\mathbf{B})^2}}{|q|B^2}\f$
 *
 * where
 *
 * - \f$q\f$ is charge [C]
 * - \f$\mathbf{p}\f$ is momentum vector [kg m/s]
 * - \f$\mathbf{B}\f$ is magnetic field vector [T]
 */
#define physlib_gyrolength_p(q, p, B)                                          \
    (sqrt( (math_dot(p,p)*math_dot(B,B) - math_dot(p, B)*math_dot(p, B) ) ) /  \
    (fabs(q) * math_dot(B, B)) )

/**
 * Evaluate gyroradius [m] from magnetic moment.
 *
 * \f$\rho_g = \frac{1}{|q|}\sqrt{\frac{2 m \mu}
 *             {B}}\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$q\f$ is charge [C]
 * - \f$\mu\f$ is magnetic moment [J/T]
 * - \f$B\f$ is magnetic field norm [T]
 */
#define physlib_gyrolength_mu(m, q, mu, B)                                     \
    (sqrt(2.0 * (m) * (mu) / (B)) / fabs(q))

/**
 * Evaluate gyrofrequency [rad/s] from momentum norm.
 *
 * \f$\omega_g = \frac{q B}{\gamma(p) m}\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$q\f$ is charge [C]
 * - \f$p\f$ is momentum norm [kg m/s]
 * - \f$B\f$ is magnetic field norm [T]
 */
#define physlib_gyrofreq_pnorm(m, q, p, B)                                     \
    (fabs(q) * (B) / ((m) * physlib_gamma_pnorm(m, p)))

/**
 * @brief Evaluate gyrofrequency [rad/s] from parallel momentum and magnetic
 * moment
 *
 * \f$\omega_g = \frac{q B}{\gamma(m, \mu, p_\parallel, B) m}\f$
 *
 * where
 *
 * - \f$m\f$ is mass [kg]
 * - \f$q\f$ is charge [C]
 * - \f$\mu\f$ is magnetic moment [J/T]
 * - \f$p_\parallel\f$ is parallel momentum [kg m/s]
 * - \f$B\f$ is magnetic field norm [T]
 */
#define physlib_gyrofreq_ppar(m, q, mu, ppar, B)                               \
    (fabs(q) * (B) / ((m) * physlib_gamma_ppar(m, mu, ppar, B)))

/**
 * @brief Evaluate toroidal canonical momentum for particle
 *
 * \f$\Pi_{\phi,fo} = Rp_{\phi} + q\psi\f$
 *
 * where
 *
 * \f$\Pi_{\phi,fo}\f$ is the canonical momentum conjugate to (the toroidal
 *                     angle) \f$\phi\f$ [J s/rad]
 * \f$R\f$ is the major radius [m]
 * \f$p_{\phi}\f$ is the toroidal momentum [kg m/s]
 * \f$q\f$ is the charge of the particle [C]
 * \f$\psi\f$ is the poloidal magnetic flux [Tm^2]
 */
#define physlib_ptoroid_fo(q, R, p_phi, psi) ((R) * (p_phi) + (q) * (psi))

/**
 * @brief Evaluate toroidal canonical momentum for guiding center
 *
 * \f$\Pi_{\phi,gc} = p_{\parallel}R\frac{B_{\phi}}{B} + q\psi\f$
 *
 * where
 *
 * \f$\Pi_{\phi,gc}\f$ is the canonical momentum conjugate to (the toroidal
 *                     angle) \f$\phi\f$ [J s/rad]
 * \f$p_{\parallel}\f$ is the parallel momentum [kg m/s]
 * \f$R\f$ is the major radius [m]
 * \f$B_{\phi}\f$ is the toroidal component of the magnetic flux density [T]
 * \f$B\f$ is the magnitude of the magnetic flux density [T]
 * \f$q\f$ is the charge of the particle [C]
 * \f$\psi\f$ is the poloidal magnetic flux [Tm^2]
 */
#define physlib_ptoroid_gc(q, R, ppar, psi, B, Bphi)                           \
    ((ppar) * (R) * ((Bphi) / (B)) + (q) * (psi))

/**
 * @brief Evaluate perpendicular speed from speed and parallel velocity for
 * guiding centre.
 *
 * \f$v_{\perp} = \sqrt{v^2 - v_{\parallel}^2}\f$
 *
 * where
 *
 * - \f$v_{\perp}\f$ is perpendicular speed [m/s]
 * - \f$v\f$ is speed [m/s]
 * - \f$v_{\parallel}\f$ is parallel velocity component [m/s]
 */
#define physlib_vperp_gc(v, vpar)                                              \
    sqrt(((v) - (vpar)) * ((v) + (vpar)))

/**
 * @brief Evaluate perpendicular momentum from momentum norm and parallel
 * momentum for guiding centre.
 *
 * \f$p_{\perp} = \sqrt{p^2 - p_{\parallel}^2}\f$
 *
 * where
 *
 * - \f$p_{\perp}\f$ is perpendicular momentum [kg m/s]
 * - \f$p\f$ is momentum [kg m/s]
 * - \f$p_{\parallel}\f$ is parallel momentum component [kg m/s]
 */
#define physlib_pperp_gc(p,ppar)                                               \
    sqrt(((p) - (ppar)) * ((p) + (ppar)))

/**
 * @brief Evaluate magnitude of parallel momentum from kinetic energy
 *
 * \f$abs(p_{\parallel}) = \sqrt{(\gamma^2 - 1)m^2c^2 - 2m\mu B}\f$
 *
 * where
 *
 * \f$abs(p_{\parallel})\f$ is the magnitude of the parallel momentum
 * \f$\gamma\f$ is the Lorentz factor [-]
 * \f$m\f$ is the mass of the particle [kg]
 * \f$c\f$ is the speed of light in vacuum [m/s]
 * \f$\mu\f$ is the magnetic moment of the particle [J/T]
 * \f$B\f$ is the magnitude of magnetic flux density [T]
 */
#define physlib_ppar_Ekin(m, ekin, mu, B)                                      \
    (sqrt(((physlib_gamma_Ekin((m), (ekin)) - 1.0) *                           \
           (physlib_gamma_Ekin((m), (ekin)) + 1.0)) *                          \
          (m) * (m) * CONST_C2 - \
          2.0 * (m) * (mu) * (B)))

/**
 * @brief Evaluates perpendicular speed based on the magnetic moment and gamma.
 *
 * \f$v_{\perp} = \frac{1}{\gamma}\sqrt{\frac{2\mu B}{m}}\f$
 *
 * where
 *
 * \f$v_{\perp}\f$ is the perpendicular speed [m/s]
 * \f$\mu\f$ is the magnetic moment [J/T]
 * \f$B\f$ is the magnitude of the magnetic flux density [T]
 * \f$m\f$ is the mass of the particle [kg]
 */
#define physlib_vperp_mu(m, mu, B, gamma)                                      \
    ((sqrt(2 * (mu) * (B) / (m)) ) / (gamma) )

/**
 * @brief  Evaluates magnitude of parallel momentum from magnetic moment and
 * gyrofrequency. Relative error ~one order of magnitude higher than with other
 * ppar formulas.
 *
 * \f$abs(p_{\parallel}) = mc\sqrt{\left(\frac{qB}{\Omega m}\right)^2 - \frac{2
 *                         \mu B}{mc^2} - 1}\f$
 *
 * where
 *
 * \f$abs(p_{\parallel})\f$ is the magnitude of the parallel component of
 *                           momentum
 * \f$m\f$ is the mass of the particle [kg]
 * \f$c\f$ is the speed of light in vacuum [m/s]
 * \f$q\f$ is the charge of the particle [C]
 * \f$B\f$ is the magnitude of the magnetic flux density [T]
 * \f$\Omega\f$ is the gyrofrequency [rad/s]
 * \f$\mu\f$ is the magnetic moment [J/T]
 */
#define physlib_ppar_mu(m, mu, B, q, gyrof)                                    \
    ((m) * CONST_C *                                                           \
     sqrt(((q) * (B) / ((gyrof) * (m))) *                                      \
          ((q) * (B) / ((gyrof) * (m))) -                                      \
          2.0 * (mu) * (B) / ((m) * CONST_C2) - 1.0))

// ISSUE: SEEMS TO CONTAIN A BUG!
/**
 * @brief Evaluate parallel momentum from canonical momentum conjugate to phi.
 *
 * \f$p_{\parallel} = \frac{B}{R B_{\phi}}\left(\Pi_{\phi} - q\psi\right)\f$
 *
 * where
 *
 * \f$p_{\parallel}\f$ is the parallel component of the momentum [kg m/s]
 * \f$B\f$ is the magnitude of the magnetic flux density [T]
 * \f$R\f$ is the major radius [m]
 * \f$B_{\phi}\f$ is the toroidal component of the magnetic flux density [T]
 * \f$\Pi_{\phi}\f$ is the canonical momentum conjugate to the toroidal angle
 *                      \f$\phi\f$ [J s/rad]
 * \f$q\f$ is the charge of the particle [C]
 * \f$\psi\f$ is the poloidal magnetic flux [Tm^2]
 */
#define physlib_ppar_pphi(B, R, B_phi, p_phi, q, psi)                          \
    (((B) / ((R) * (B_phi))) * ((p_phi) - (q) * (psi)))

/**
 * @brief Characteristic time for the radiation reaction force
 *
 * From E. Hirvijoki et al. 2015 Guiding-center transformation of
 * the Abrahams-Lorentz-Dirac radiation reaction force
 * http://de.arxiv.org/abs/1412.1966
 */
#define physlib_ald_force_inverse_of_chartime(q, m, B, gamma)                  \
    ((q) * (q) * (q) * (q) * (B) * (B) /                                       \
     (6.0 * CONST_PI * CONST_E0 * (gamma) *                                    \
      (m) * (m) * (m) * CONST_C * CONST_C2))

/**
 * @brief Evaluate collision parameter [kg^2 m^3 / s^4]
 *
 *\f$c_{ab} = \frac{n_b q_a^2q_b^2 \ln\Lambda_{ab}}{4\pi\epsilon_0^2}\f$
 *
 * where
 *
 * - \f$q_a\f$ is test particle charge [C]
 * - \f$q_b\f$ is plasma species charge [C]
 * - \f$n_b\f$ is plasma species density [m^-3]
 * - \f$\ln\Lambda_{ab}\f$ is Coulomb logarithm.
 */
#define mccc_coefs_cab(qa, qb, nb, clogab)                                     \
    ((nb) * (qa) * (qa) * (qb) * (qb) * (clogab) /                             \
    (4 * CONST_PI * CONST_E0 * CONST_E0))

/**
 * @brief Evaluate non-relativistic drag coefficient [m/s^2]
 *
 *\f$Q =-c_{ab}(q_a,q_b,n_b,\ln\Lambda_{ab})\mu_0(v_a/v_b) / (m_a m_b v_b^2)\f$
 *
 * where
 *
 * - \f$m_a\f$ is test particle mass [kg]
 * - \f$q_a\f$ is test particle charge [C]
 * - \f$m_b\f$ is plasma species mass [kg]
 * - \f$q_b\f$ is plasma species charge [C]
 * - \f$n_b\f$ is plasma species density [m^-3]
 * - \f$v_b\f$ is plasma species thermal speed [m/s]
 * - \f$\ln\Lambda_{ab}\f$ is Coulomb logarithm.
 */
#define mccc_coefs_Q(ma, qa, mb, qb, nb, vb, clogab, mu0)                      \
    (-mccc_coefs_cab(qa, qb, nb, clogab) * (mu0) / ((ma) * (mb) * (vb) * (vb)))

/**
 * @brief Evaluate derivative of non-relativistic drag coefficient w.r.t test
 * particle speed, v_a. [1/s]
 *
 *\f$Q'=-c_{ab}(q_a,q_b,n_b,\ln\Lambda_{ab})\mu_0'(v_a/v_b) / (m_a m_b v_b^2)\f$
 *
 * where
 *
 * - \f$m_a\f$ is test particle mass [kg]
 * - \f$q_a\f$ is test particle charge [C]
 * - \f$m_b\f$ is plasma species mass [kg]
 * - \f$q_b\f$ is plasma species charge [C]
 * - \f$n_b\f$ is plasma species density [m^-3]
 * - \f$v_b\f$ is plasma species thermal speed [m/s]
 * - \f$\ln\Lambda_{ab}\f$ is Coulomb logarithm.
 */
#define mccc_coefs_dQ(ma, qa, mb, qb, nb, vb, clogab, dmu0)                    \
    (-mccc_coefs_cab(qa, qb, nb, clogab) * (dmu0) /                            \
    ((ma) * (mb) * (vb) * (vb) * (vb)))

/**
 * @brief Evaluate non-relativistic friction coefficient [m/s^2]
 *
 *\f$F = -c_{ab}(q_a,q_b,n_b,\ln\Lambda_{ab})\left(m_a^{-1} + m_b^{-1}\right)
  \mu0(v_a/v_b) / (m_a v_b^2)\f$
 *
 * where
 *
 * - \f$m_a\f$ is test particle mass [kg]
 * - \f$q_a\f$ is test particle charge [C]
 * - \f$m_b\f$ is plasma species mass [kg]
 * - \f$q_b\f$ is plasma species charge [C]
 * - \f$n_b\f$ is plasma species density [m^-3]
 * - \f$v_b\f$ is plasma species thermal speed [m/s]
 * - \f$\ln\Lambda_{ab}\f$ is Coulomb logarithm.
 */
#define mccc_coefs_F(ma, qa, mb, qb, nb, vb, clogab, mu0)                      \
    (-(1.0 / (mb) + 1.0 / (ma)) * mccc_coefs_cab(qa, qb, nb, clogab) * (mu0) / \
    ((ma) * (vb) * (vb)))

/**
 * @brief Evaluate non-relativistic parallel diffusion coefficient [m^2/s^3]
 *
 *\f$D_\parallel=c_{ab}(q_a,q_b,n_b,\ln\Lambda_{ab})\mu_0(v_a/v_b)
  /(2m_a^2v_a)\f$
 *
 * or \f$D_\parallel = 4c_{ab}(q_a,q_b,n_b,\ln\Lambda_{ab})/(6\sqrt{\pi}m_a^2vb)
      \;\mathrm{when}\; v_a=0\f$
 *
 * where
 *
 * - \f$m_a\f$ is test particle mass [kg]
 * - \f$q_a\f$ is test particle charge [C]
 * - \f$v_a\f$ is test particle speed [m/s]
 * - \f$q_b\f$ is plasma species charge [C]
 * - \f$n_b\f$ is plasma species density [m^-3]
 * - \f$v_b\f$ is plasma species thermal speed [m/s]
 * - \f$\ln\Lambda_{ab}\f$ is Coulomb logarithm.
 */
#define mccc_coefs_Dpara(ma, qa, va, qb, nb, vb, clogab, mu0)                  \
    (((va) > 0) ? mccc_coefs_cab(qa, qb, nb, clogab) * (mu0) /                 \
                (2.0 * (ma) * (ma) * (va))                                     \
              : mccc_coefs_cab(qa, qb, nb, clogab) * 4.0 /                     \
                (6.0 * CONST_SQRTPI * (ma) * (ma) * (vb)))

/**
 * Evaluate derivative of non-relativistic parallel diffusion coefficient w.r.t
 * test-particle speed, v_a. [m/s^2]
 *
 * \f$D_\parallel'=c_{ab}(q_a,q_b,n_b,\ln\Lambda_{ab})(\mu_0'(v_a/v_b)/v_b
  - \mu(v_a/v_b)/v_a)/(2m_a^2v_a)\f$
 *
 * where
 *
 * - \f$m_a\f$ is test particle mass [kg]
 * - \f$q_a\f$ is test particle charge [C]
 * - \f$v_a\f$ is test particle speed [m/s]
 * - \f$q_b\f$ is plasma species charge [C]
 * - \f$n_b\f$ is plasma species density [m^-3]
 * - \f$v_b\f$ is plasma species thermal speed [m/s]
 * - \f$\ln\Lambda_{ab}\f$ is Coulomb logarithm.
 */
#define mccc_coefs_dDpara(ma, qa, va, qb, nb, vb, clogab, mu0, dmu0)           \
    (mccc_coefs_cab(qa, qb, nb, clogab) * ((dmu0) / (vb) - (mu0) / (va)) /     \
    (2 * (ma) * (ma) * (va)))

/**
 * @brief Evaluate non-relativistic perpendicular diffusion
 * coefficient [m^2/s^3]
 *
 *\f$D_\perp=c_{ab}(q_a,q_b,n_b,\ln\Lambda_{ab})\mu_1(v_a/v_b)
  /(2m_a^2v_a)\f$
 *
 * or \f$D_\perp = 4c_{ab}(q_a,q_b,n_b,\ln\Lambda_{ab})/(6\sqrt{\pi}m_a^2vb)
      \;\mathrm{when}\; v_a=0\f$
 *
 * where
 *
 * - \f$m_a\f$ is test particle mass [kg]
 * - \f$q_a\f$ is test particle charge [C]
 * - \f$v_a\f$ is test particle speed [m/s]
 * - \f$q_b\f$ is plasma species charge [C]
 * - \f$n_b\f$ is plasma species density [m^-3]
 * - \f$v_b\f$ is plasma species thermal speed [m/s]
 * - \f$\ln\Lambda_{ab}\f$ is Coulomb logarithm.
 */
#define mccc_coefs_Dperp(ma, qa, va, qb, nb, vb, clogab, mu1)                  \
    (((va) > 0) ? mccc_coefs_cab(qa, qb, nb, clogab) * (mu1) /                 \
                (2 * (ma) * (ma) * (va))                                       \
              : mccc_coefs_cab(qa, qb, nb, clogab) * 4 /                       \
                (6 * CONST_SQRTPI * (ma) * (ma) * (vb)))

/**
 * @brief Evaluate guiding center drag coefficient [m/s^2]
 *
 *\f$K = Q + D_\parallel' + 2D_\parallel/va\f$
 *
 * where
 *
 * - \f$v_a\f$ is test particle speed [m/s]
 * - \f$D_parallel\f$ is  [m^2/s^3]
 * - \f$Q\f$ is  [m/s^2]
 */
#define mccc_coefs_K(va, Dpara, dDpara, Q)                                     \
    ((Q) + (dDpara) + 2.0 * (Dpara) / (va))

/**
 * @brief Evaluate pitch collision frequency [1/s]
 *
 *\f$\nu = 2D_\perp/v_a^2\f$
 *
 * where
 *
 * - \f$v_a\f$ is test particle speed [m/s]
 * - \f$D_perp\f$ is  [m^2/s^3]
 */
#define mccc_coefs_nu(va, Dperp) (2.0 * (Dperp) / ((va) * (va)))

/**
 * @brief Evaluate spatial diffusion coefficient [m^2/s]
 *
 *\f$D_X = (\frac{1}{2}(D_\parallel-D_\perp)(1-\xi^2) + D_\perp)/\omega_g^2\f$
 *
 * where
 *
 * - \f$\xi\f$ is test particle pitch
 * - \f$D_\parallel\f$ is parallel diffusion coefficient [m^2/s^3]
 * - \f$D_perp\f$ is perpendicular diffusion coefficient [m^2/s^3]
 * - \f$\omega_g\f$ is gyrofrequency [rad/s]
 */
#define mccc_coefs_DX(xi, Dpara, Dperp, gyrofreq)                              \
    ((0.5 * ((Dpara) - (Dperp)) * (1.0 - (xi)) * (1.0 + (xi)) + (Dperp)) /     \
     ((gyrofreq) * (gyrofreq)))

GPU_DECLARE_TARGET_SIMD
static void mccc_coefs_mufun(real mufun[3], real x);
DECLARE_TARGET_END

GPU_DECLARE_TARGET_SIMD_UNIFORM(nspec, mb, qb, nb, Tb)
/**
 * Evaluate Coulomb logarithm.
 *
 * Coulomb logarithm is evaluated separately with respect to each plasma
 * species. It is calculated as a logarithm of the ratio of maximum and
 * minimum impact parameters. Maximum impact parameter is the Debye length
 * and minimum impact parameter is either classical distance of closest approach
 * or quantum diffraction length.
 *
 * @param clogab Array where evaluated values for Coulomb logarithm are stored.
 * @param ma Test particle mass [kg].
 * @param qa Test particle charge [C].
 * @param va Test particle speed [m/s].
 * @param nspec Number of plasma species.
 * @param mb Plasma species masses [kg].
 * @param qb Plasma species charge states [e].
 * @param nb Plasma species densities [m^-3].
 * @param Tb Plasma species temperatures [J].
 */
inline static void mccc_coefs_clog(
    real* clogab, real ma, real qa, real va, size_t nspec, const real mb[nspec],
    const int qb[nspec], const real nb[nspec], const real Tb[nspec]);
DECLARE_TARGET_END

inline static void mccc_coefs_clog(
    real* clogab, real ma, real qa, real va, size_t nspec, const real mb[nspec],
    const int qb[nspec], const real nb[nspec], const real Tb[nspec])
{

    /* Evaluate Debye length */
    real sum = 0;
    GPU_SEQUENTIAL_LOOP
    for (size_t i = 0; i < nspec; i++)
    {
        sum += nb[i] * qb[i] * qb[i] / Tb[i];
    }
    real debyeLength = sqrt(CONST_E0 / sum) * (1.0 / CONST_E);

    /* Evaluate classical and quantum mechanical impact parameter. The one *
     * that is larger is used to evaluate Coulomb logarithm.               */
    GPU_SEQUENTIAL_LOOP
    for (size_t i = 0; i < nspec; i++)
    {
        real vbar = va * va + 2 * Tb[i] / mb[i];
        real mr = ma * mb[i] / (ma + mb[i]);
        real bcl = fabs(qa * qb[i] * CONST_E / (4 * CONST_PI * CONST_E0 * mr * vbar));
        real bqm = fabs(CONST_HBAR / (2 * mr * sqrt(vbar)));

        clogab[i] = log(debyeLength / ((bcl > bqm) ? bcl : bqm));
    }
}

/**
 * Evaluate special functions needed by collision coefficients.
 *
 * Special functions are
 *
 * - mufun[0] = \f$\mu_0(x) = (\mathrm{erf}(x) -2 x \pi^{-1/2} e^{-x^2})/x^2\f$
 * - mufun[1] = \f$\mu_1(x) = \mathrm{erf}(x) - \frac{1}{2}\mu_0(x)\f$
 * - mufun[2] = \f$\mu_0'(x)\f$
 *
 * @param mufun pointer to array where values are stored
 * @param x argument for the special functions
 */
inline static void mccc_coefs_mufun(real mufun[3], real x)
{
    real x2 = x * x;
    real expm2x = exp(-x2);
    real erfx = erf(x);

    /* The Taylor series have an error O(x^9) for mufuns 0 and 1, and O(x^8)  *
     * for mufun[2]                                                           */
    mufun[0] = (fabs(x) > 0.1)
        ? (erfx - 2 * x * expm2x / CONST_SQRTPI) / x2
        : 4 / CONST_SQRTPI * (x / 3 - x * x2 / 5 + x * x2 * x2 / 14
            - x * x2 * x2 * x2 / 54);

    mufun[1] = (fabs(x) > 0.1)
        ? erfx - 0.5 * mufun[0]
        : 4 / CONST_SQRTPI * (x / 3 - x * x2 / 15 + x * x2 * x2 / 70
            - x * x2 * x2 * x2 / 378);

    mufun[2] = (fabs(x) > 0.1)
        ? 4 * expm2x / CONST_SQRTPI - 2 * mufun[0] / x
        : 4 / CONST_SQRTPI * (1.0 / 3 - 3 * x2 / 5 + 5 * x2 * x2 / 14
            - 7 * x2 * x2 * x2 / 54);
}

GPU_DECLARE_TARGET_SIMD
/**
 * Calculate guiding center equations of motion for a single particle.
 *
 * @param ydot Output right hand side of the equations of motion in a
 *             6-length array (rdot, phidot, zdot, ppardot, mudot, chidot).
 * @param y Input coordinates in a 6-length array (r, phi, z, ppar, mu, zeta).
 * @param mass Mass [kg].
 * @param charge Charge [C].
 * @param b_db Magnetic field and derivatives at the guiding center location.
 * @param e Electric field at the guiding center location.
 * @param alpha mhd perturbation information evaluated by mhd.c.
 * @param Phi mhd perturbation information evaluated by mhd.c.
 * @param aldforce indicates whether Abraham-Lorentz-Dirac force is enabled.
 */
inline static void step_gceom(
    real ydot[6], const real y[6], real mass, real charge, const real b_db[12],
    const real e[3], const real alpha[5], const real Phi[5], int aldforce)
{

    const real *b = b_db;

    real normb2 = math_dot(b, b);
    real normb = sqrt(normb2);
    real gamma = physlib_gamma_ppar(mass, y[4], y[3], normb);

    real gradb[3] = {
        (b[0] * b_db[3] + b[1] * b_db[6] + b[2] * b_db[9]) / normb,
        (b[0] * b_db[4] + b[1] * b_db[7] + b[2] * b_db[10]) / (normb * y[0]),
        (b[0] * b_db[5] + b[1] * b_db[8] + b[2] * b_db[11]) / normb};

    real gradbcrossb[3];
    math_cross(gradb, b, gradbcrossb);

    real curlb[3] = {
        b_db[10] / y[0] - b_db[8], b_db[5] - b_db[9],
        (b[1] - b_db[4]) / y[0] + b_db[6]};

    const real *gradalpha = &alpha[2];

    real gradalphacrossb[3];
    math_cross(gradalpha, b, gradalphacrossb);

    real bstar[3] = {
        b[0] + gradalphacrossb[0] + alpha[0] * curlb[0] +
            (y[3] / charge) * (curlb[0] / normb - gradbcrossb[0] / normb2),
        b[1] + gradalphacrossb[1] + alpha[0] * curlb[1] +
            (y[3] / charge) * (curlb[1] / normb - gradbcrossb[1] / normb2),
        b[2] + gradalphacrossb[2] + alpha[0] * curlb[2] +
            (y[3] / charge) * (curlb[2] / normb - gradbcrossb[2] / normb2)};

    real estar[3] = {
        e[0] - Phi[2] - y[4] * gradb[0] / (charge * gamma) - b[0] * alpha[1],
        e[1] - Phi[3] - y[4] * gradb[1] / (charge * gamma) - b[1] * alpha[1],
        e[2] - Phi[4] - y[4] * gradb[2] / (charge * gamma) - b[2] * alpha[1]};

    real bhat[3] = {b[0] / normb, b[1] / normb, b[2] / normb};

    real bhatdotbstar = math_dot(bhat, bstar);

    real estarcrossbhat[3];
    math_cross(estar, bhat, estarcrossbhat);

    ydot[0] =
        (y[3] * bstar[0] / (gamma * mass) + estarcrossbhat[0]) / bhatdotbstar;
    ydot[1] = (y[3] * bstar[1] / (gamma * mass) + estarcrossbhat[1]) /
              (y[0] * bhatdotbstar);
    ydot[2] =
        (y[3] * bstar[2] / (gamma * mass) + estarcrossbhat[2]) / bhatdotbstar;
    ydot[3] = charge * math_dot(bstar, estar) / bhatdotbstar;
    ydot[4] = 0;
    ydot[5] = charge * normb / (gamma * mass);

    real t_ald = physlib_ald_force_inverse_of_chartime(charge, mass, normb, gamma) * aldforce;
    real C = 2 * y[4] * normb / (mass * CONST_C2);
    ydot[3] += -t_ald * y[3] * C;
    ydot[4] += -2 * t_ald * y[4] * (1 + C);
}

#endif
