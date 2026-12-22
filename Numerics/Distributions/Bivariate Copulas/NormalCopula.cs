using System;
using System.Collections.Generic;

namespace Numerics.Distributions.Copulas
{

    /// <summary>
    /// The Gaussian (Normal) copula.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </para>
    /// </remarks>
    [Serializable]
    public class NormalCopula : BivariateCopula
    {

        /// <summary>
        /// Constructs a bivariate Gaussian copula with a correlation rho ρ = 0.0.
        /// </summary>
        public NormalCopula()
        {
            Theta = 0.0d;
        }

        /// <summary>
        /// Constructs a bivariate Gaussian copula with a specified correlation rho ρ.
        /// </summary>
        public NormalCopula(double rho)
        {
            Theta = rho;
        }

        /// <summary>
        /// Constructs a bivariate Gaussian copula with a specified θ and marginal distributions.
        /// </summary>
        /// <param name="rho">The dependency parameter, θ.</param>
        ///<param name="marginalDistributionX">The X marginal distribution for the copula.</param>
        ///<param name="marginalDistributionY">The Y marginal distribution for the copula.</param>
        public NormalCopula(double rho, IUnivariateDistribution? marginalDistributionX, IUnivariateDistribution? marginalDistributionY)
        {
            Theta = rho;
            MarginalDistributionX = marginalDistributionX;
            MarginalDistributionY = marginalDistributionY;
        }

        /// <inheritdoc/>
        public override CopulaType Type
        {
            get { return CopulaType.Normal; }
        }

        /// <inheritdoc/>
        public override string DisplayName
        {
            get { return "Normal"; }
        }

        /// <inheritdoc/>
        public override string ShortDisplayName
        {
            get { return "N"; }
        }

        /// <inheritdoc/>
        public override string[,] ParameterToString
        {
            get
            {
                var parmString = new string[2, 2];
                parmString[0, 0] = "Correlation (ρ)";
                parmString[0, 1] = Theta.ToString();
                return parmString;
            }
        }

        /// <inheritdoc/>
        public override string ParameterNameShortForm
        {
            get { return "ρ"; }
        }

        /// <inheritdoc/>
        public override double ThetaMinimum
        {
            get { return -1.0d; }
        }

        /// <inheritdoc/>
        public override double ThetaMaximum
        {
            get { return 1.0d; }
        }

        /// <inheritdoc/>
        public override ArgumentOutOfRangeException? ValidateParameter(double parameter, bool throwException)
        {
            if (double.IsNaN(parameter) || double.IsInfinity(parameter))
            {
                var exception = new ArgumentOutOfRangeException(nameof(Theta), "The correlation parameter must be finite.");
                if (throwException) throw exception;
                return exception;
            }
            if (parameter < ThetaMinimum)
            {
                if (throwException) throw new ArgumentOutOfRangeException(nameof(Theta), "The correlation parameter ρ (rho) must be greater than " + ThetaMinimum.ToString() + ".");
                return new ArgumentOutOfRangeException(nameof(Theta), "The correlation parameter ρ (rho) must be greater than " + ThetaMinimum.ToString() + ".");
            }
            if (parameter > ThetaMaximum)
            {
                if (throwException) throw new ArgumentOutOfRangeException(nameof(Theta), "The correlation parameter ρ (rho) must be less than " + ThetaMaximum.ToString() + ".");
                return new ArgumentOutOfRangeException(nameof(Theta), "The correlation parameter ρ (rho) must be less than " + ThetaMaximum.ToString() + ".");
            }
            return null;
        }

        /// <inheritdoc/>
        public override int NumberOfCopulaParameters => 1;

        /// <inheritdoc/>
        public override double[] GetCopulaParameters => new double[] { Theta };

        /// <inheritdoc/>
        public override void SetCopulaParameters(double[] parameters)
        {
            Theta = parameters[0];
        }

        /// <inheritdoc/>
        public override double[,] ParameterConstraints(IList<double> sampleDataX, IList<double> sampleDataY)
        {
            return new double[,] { { -1 + Tools.DoubleMachineEpsilon, 1 - Tools.DoubleMachineEpsilon } };
        }

        /// <inheritdoc/>
        /// <remarks>
        /// At a correlation of exactly 1 or -1 all the mass lies on the diagonal v = u or v = 1 − u: the density is
        /// infinite on it and zero elsewhere.
        /// </remarks>
        public override double PDF(double u, double v)
        {
            // Validate parameters
            if (_parametersValid == false) ValidateParameter(Theta, true);
            var r = _theta;
            if (Math.Abs(r) == 1d) return v == (r > 0d ? u : 1d - u) ? double.PositiveInfinity : 0d;
            var s = Normal.StandardZ(u);
            var t = Normal.StandardZ(v);
            return 1d / Math.Sqrt(1d - r * r) * Math.Exp(-(r * r * s * s + r * r * t * t - 2 * r * s * t) / (2 * (1d - r * r)));
        }

        /// <inheritdoc/>
        public override double CDF(double u, double v)
        {
            // Validate parameters
            if (_parametersValid == false) ValidateParameter(Theta, true);
            // BivariateCDF implements Genz's BVND which computes Phi2(-h,-k;r).
            // To get the copula C(u,v) = Phi2(Phi^-1(u), Phi^-1(v); r),
            // the arguments are -Phi^-1(u) = Phi^-1(1-u).
            return MultivariateNormal.BivariateCDF(-Normal.StandardZ(u), -Normal.StandardZ(v), _theta);
        }

        /// <inheritdoc/>
        /// <remarks>
        /// For the Gaussian copula, the conditional distribution of the underlying standard
        /// normal Z₂ | Z₁ = z₁ is Normal(ρz₁, 1 − ρ²), so
        /// h(v|u) = Φ((Φ⁻¹(v) − ρΦ⁻¹(u)) / √(1 − ρ²)). At a correlation of exactly 1 or -1 it steps from zero to one at
        /// v = u or v = 1 − u.
        /// </remarks>
        public override double ConditionalCDF(double u, double v)
        {
            // Validate parameters
            if (_parametersValid == false) ValidateParameter(Theta, true);
            double r = _theta;
            if (Math.Abs(r) == 1d) return v >= (r > 0d ? u : 1d - u) ? 1d : 0d;
            return Normal.StandardCDF((Normal.StandardZ(v) - r * Normal.StandardZ(u)) / Math.Sqrt(1d - r * r));
        }

        /// <inheritdoc/>
        /// <remarks>
        /// Uses the Gaussian closed-form conditional inversion
        /// v = Φ(ρΦ⁻¹(u) + √(1 − ρ²)·Φ⁻¹(t)).
        /// At u = 0 and u = 1 the inverse is its limit: for ρ ≠ 0 and 0 &lt; t &lt; 1, ρΦ⁻¹(u) tends to −∞ or +∞, so the
        /// inverse tends to 0 when ρ > 0 and u = 0 or ρ &lt; 0 and u = 1, and to 1 otherwise; for ρ = 0, and for t = 0
        /// or t = 1, it is t.
        /// </remarks>
        public override double InverseConditionalCDF(double u, double t)
        {
            // Validate parameters
            if (_parametersValid == false) ValidateParameter(Theta, true);
            if (u == 0d || u == 1d)
            {
                if (_theta == 0d || !(t > 0d && t < 1d)) return t;
                return (u == 0d) == (_theta > 0d) ? 0d : 1d;
            }
            double z1 = Normal.StandardZ(u);
            double z2 = Normal.StandardZ(t);
            double r = _theta;
            double w2 = r * z1 + Math.Sqrt(1d - r * r) * z2;
            return Normal.StandardCDF(w2);
        }

        /// <inheritdoc/>
        public override double[] InverseCDF(double u, double v)
        {
            return [u, InverseConditionalCDF(u, v)];
        }

        /// <summary>
        /// Gets the upper tail dependence coefficient λ_U = 0.
        /// The Normal copula has no upper tail dependence.
        /// </summary>
        public override double UpperTailDependence => 0.0;

        /// <summary>
        /// Gets the lower tail dependence coefficient λ_L = 0.
        /// The Normal copula has no lower tail dependence.
        /// </summary>
        public override double LowerTailDependence => 0.0;

        /// <inheritdoc/>
        public override BivariateCopula Clone()
        {
            return new NormalCopula(Theta, CloneMarginal(MarginalDistributionX), CloneMarginal(MarginalDistributionY));
        }

    }
}