// Normal acoustic radiation traction on a fluid interface.
//
// The time-averaged radiation stress Pi = <p2> I + rho <v v>, with
// <p2> = kappa|P|^2/4 - rho|V|^2/4 for complex amplitudes, is divergence-free
// in each lossless phase. The acoustic force on the flow is therefore the
// interface traction (Pi_l - Pi_g).n, with n pointing from the liquid into
// the gas. Its tangential part vanishes because rho V_t is continuous. Its
// normal part, written with quantities that are continuous across the
// interface, is
//
//   Prad = 1/4 (kappa_l - kappa_g) |P|^2 + 1/4 (rho_l - rho_g) |V_n|^2
//        + 1/4 (1/rho_g - 1/rho_l) |grad_t P|^2/omega^2
//
// with |grad_t P|^2/omega^2 = |rho V_t|^2. Without the normal momentum flux
// rho<v_n^2> the |V_n|^2 term changes sign, which gives the jump of <p2>
// alone.

struct radiationTractionCoeffs
{
    scalar dKappa;
    scalar dRhoVn;
    scalar invRhoJumpByOmegaSqr;

    radiationTractionCoeffs
    (
        const scalar rhol,
        const scalar rhog,
        const scalar kl,
        const scalar kg,
        const scalar omega,
        const bool normalMomentumFlux
    )
    :
        dKappa(kl - kg),
        dRhoVn(normalMomentumFlux ? rhol - rhog : rhog - rhol),
        invRhoJumpByOmegaSqr((1/rhog - 1/rhol)/sqr(omega))
    {}

    // pSqr = |P|^2, vnSqr = |V_n|^2, gradtPSqr = |grad_t P|^2
    scalar operator()
    (
        const scalar pSqr,
        const scalar vnSqr,
        const scalar gradtPSqr
    ) const
    {
        return 0.25*(dKappa*pSqr + dRhoVn*vnSqr + invRhoJumpByOmegaSqr*gradtPSqr);
    }
};
