#pragma once

namespace AxisymmetricStress {

template<class Scalar>
inline Scalar RadialStrain(
    const Scalar& radius,
    const Scalar& ur,
    const Scalar& dur_dr)
{
    if (radius > 1.0e-14)
        return ur / radius;

    return dur_dr;
}

template<class Scalar>
inline Scalar DiagonalCorrection(
    const Scalar& mu,
    const Scalar& chi)
{
    return -(2.0/3.0)*mu*chi;
}

template<class Scalar>
inline Scalar HoopStress(
    const Scalar& mu,
    const Scalar& duz_dz,
    const Scalar& dur_dr,
    const Scalar& chi)
{
    const Scalar div_axi =
        duz_dz + dur_dr + chi;

    return 2.0*mu*chi
         - (2.0/3.0)*mu*div_axi;
}

template<class Matrix, class Scalar>
inline void CorrectPlanarStress(
    Matrix& tau,
    const Scalar& mu,
    const Scalar& chi)
{
    const Scalar correction =
        DiagonalCorrection(mu, chi);

    tau[0][0] += correction;
    tau[1][1] += correction;
}

}
