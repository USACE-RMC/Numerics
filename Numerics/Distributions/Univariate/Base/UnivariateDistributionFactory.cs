using System;
using System.Xml.Linq;

namespace Numerics.Distributions
{

    /// <summary>
    /// A univariate distribution factory class.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </para>
    /// </remarks>
    public sealed class UnivariateDistributionFactory
    {

        /// <summary>
        /// Create a distribution based on the distribution type.
        /// </summary>
        /// <param name="distributionType">Distribution type.</param>
        /// <returns>
        /// A univariate distribution.
        /// </returns>
        /// <exception cref="NotSupportedException">
        /// The requested distribution type requires additional component distributions or a user implementation.
        /// </exception>
        /// <exception cref="ArgumentOutOfRangeException">
        /// <paramref name="distributionType"/> is not a defined <see cref="UnivariateDistributionType"/> value.
        /// </exception>
        public static UnivariateDistributionBase CreateDistribution(UnivariateDistributionType distributionType)
        {
            switch (distributionType)
            {
                case UnivariateDistributionType.ChiSquared:
                    return new ChiSquared();
                case UnivariateDistributionType.Bernoulli:
                    return new Bernoulli();
                case UnivariateDistributionType.Beta:
                    return new BetaDistribution();
                case UnivariateDistributionType.Binomial:
                    return new Binomial();
                case UnivariateDistributionType.Cauchy:
                    return new Cauchy();
                case UnivariateDistributionType.Deterministic:
                    return new Deterministic();
                case UnivariateDistributionType.Empirical:
                    return new EmpiricalDistribution();
                case UnivariateDistributionType.Exponential:
                    return new Exponential();
                case UnivariateDistributionType.GammaDistribution:
                    return new GammaDistribution();
                case UnivariateDistributionType.GeneralizedBeta:
                    return new GeneralizedBeta();
                case UnivariateDistributionType.GeneralizedExtremeValue:
                    return new GeneralizedExtremeValue();
                case UnivariateDistributionType.GeneralizedLogistic:
                    return new GeneralizedLogistic();
                case UnivariateDistributionType.GeneralizedNormal:
                    return new GeneralizedNormal();
                case UnivariateDistributionType.GeneralizedPareto:
                    return new GeneralizedPareto();
                case UnivariateDistributionType.Geometric:
                    return new Geometric();
                case UnivariateDistributionType.Gumbel:
                    return new Gumbel();
                case UnivariateDistributionType.InverseChiSquared:
                    return new InverseChiSquared();
                case UnivariateDistributionType.InverseGamma:
                    return new InverseGamma();
                case UnivariateDistributionType.KappaFour:
                    return new KappaFour();
                case UnivariateDistributionType.KernelDensity:
                    return new KernelDensity();
                case UnivariateDistributionType.LnNormal:
                    return new LnNormal();
                case UnivariateDistributionType.Logistic:
                    return new Logistic();
                case UnivariateDistributionType.LogNormal:
                    return new LogNormal();
                case UnivariateDistributionType.LogPearsonTypeIII:
                    return new LogPearsonTypeIII();
                case UnivariateDistributionType.NoncentralT:
                    return new NoncentralT();
                case UnivariateDistributionType.Normal:
                    return new Normal();
                case UnivariateDistributionType.Pareto:
                    return new Pareto();
                case UnivariateDistributionType.PearsonTypeIII:
                    return new PearsonTypeIII();
                case UnivariateDistributionType.Pert:
                    return new Pert();
                case UnivariateDistributionType.PertPercentile:
                    return new PertPercentile();
                case UnivariateDistributionType.PertPercentileZ:
                    return new PertPercentileZ();
                case UnivariateDistributionType.Poisson:
                    return new Poisson();
                case UnivariateDistributionType.Rayleigh:
                    return new Rayleigh();
                case UnivariateDistributionType.StudentT:
                    return new StudentT();
                case UnivariateDistributionType.Triangular:
                    return new Triangular();
                case UnivariateDistributionType.TruncatedNormal:
                    return new TruncatedNormal();
                case UnivariateDistributionType.Uniform:
                    return new Uniform();
                case UnivariateDistributionType.UniformDiscrete:
                    return new UniformDiscrete();
                case UnivariateDistributionType.VonMises:
                    return new VonMises();
                case UnivariateDistributionType.Weibull:
                    return new Weibull();
                case UnivariateDistributionType.CompetingRisks:
                case UnivariateDistributionType.Mixture:
                case UnivariateDistributionType.UserDefined:
                    throw new NotSupportedException(
                        "Distribution type " + distributionType + " requires external components and cannot be created without parameters.");
                default:
                    throw new ArgumentOutOfRangeException(
                        nameof(distributionType), distributionType, "The distribution type is not defined.");
            }
        }

        /// <summary>
        /// Attempts to create a distribution that can be initialized without external component distributions.
        /// </summary>
        /// <param name="distributionType">Distribution type.</param>
        /// <param name="distribution">
        /// When this method returns <see langword="true"/>, contains a distribution whose
        /// <see cref="UnivariateDistributionBase.Type"/> matches <paramref name="distributionType"/>;
        /// otherwise, <see langword="null"/>.
        /// </param>
        /// <returns>
        /// <see langword="true"/> when the requested distribution can be created without external components;
        /// otherwise, <see langword="false"/>.
        /// </returns>
        /// <remarks>
        /// Composite distributions such as <see cref="CompetingRisks"/> and <see cref="Mixture"/>,
        /// user-defined distributions, and undefined enumeration values cannot be created by this method.
        /// </remarks>
        public static bool TryCreateDistribution(UnivariateDistributionType distributionType, out UnivariateDistributionBase? distribution)
        {
            if (!Enum.IsDefined(typeof(UnivariateDistributionType), distributionType) ||
                distributionType == UnivariateDistributionType.CompetingRisks ||
                distributionType == UnivariateDistributionType.Mixture ||
                distributionType == UnivariateDistributionType.UserDefined)
            {
                distribution = null;
                return false;
            }

            distribution = CreateDistribution(distributionType);
            return true;
        }

        /// <summary>
        /// Creates a distribution from its serialized representation.
        /// </summary>
        /// <param name="xElement">The element to deserialize.</param>
        /// <returns>The deserialized univariate distribution, with the parameters as stored.</returns>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="xElement"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when the type or parameter data is missing or malformed.</exception>
        /// <exception cref="NotSupportedException">Thrown when the serialized type requires a user-provided implementation.</exception>
        /// <remarks>
        /// <para>
        /// Stored parameters that do not define a valid distribution, including non-finite values, are restored as
        /// stored and do not throw: the returned distribution reports them through
        /// <see cref="UnivariateDistributionBase.ParametersValid"/> and
        /// <see cref="UnivariateDistributionBase.ValidateParameters(System.Collections.Generic.IList{double}, bool)"/>, as the
        /// distribution that was written did. Check <see cref="UnivariateDistributionBase.ParametersValid"/> before
        /// evaluating a deserialized distribution.
        /// </para>
        /// <para>
        /// Stored forms that no distribution writes are not always restored as stored. A non-finite value for a
        /// parameter that cannot hold one, such as a number of trials, is rejected as malformed. A value that the
        /// parameter's own setter adjusts is restored as the setter holds it, exactly as when the same value is
        /// assigned in code: a zero standard deviation of a <see cref="Normal"/> becomes the smallest positive scale
        /// the distribution accepts and the distribution reports valid parameters; a finite value for a whole-number
        /// parameter is converted to an integer, so a fraction is dropped, and a value beyond the integer range
        /// makes the distribution invalid; and an <see cref="LnNormal"/> whose stored mean or standard deviation is not positive
        /// and finite holds not-a-number coordinates.
        /// </para>
        /// <para>
        /// The optional non-parameter settings written by <see cref="UnivariateDistributionBase.ToXElement"/>,
        /// such as a logarithm base, are restored when present; elements without them keep the family defaults. An element
        /// with the <c>TruncationMin</c> and <c>TruncationMax</c> attributes written by
        /// <see cref="TruncatedDistribution.ToXElement"/> is restored as a <see cref="TruncatedDistribution"/> of the
        /// described distribution.
        /// </para>
        /// </remarks>
        public static UnivariateDistributionBase CreateDistribution(XElement xElement)
        {
            if (xElement == null) throw new ArgumentNullException(nameof(xElement));

            var distribution = CreateBaseDistribution(xElement);
            var minAttribute = xElement.Attribute(TruncatedDistribution.TruncationMinAttribute);
            var maxAttribute = xElement.Attribute(TruncatedDistribution.TruncationMaxAttribute);
            if (minAttribute == null && maxAttribute == null) return distribution;
            if (minAttribute == null || maxAttribute == null
                || !double.TryParse(minAttribute.Value, System.Globalization.NumberStyles.Any, System.Globalization.CultureInfo.InvariantCulture, out double min)
                || !double.TryParse(maxAttribute.Value, System.Globalization.NumberStyles.Any, System.Globalization.CultureInfo.InvariantCulture, out double max))
                throw new ArgumentException("The serialized truncation bounds are missing or invalid.", nameof(xElement));
            return new TruncatedDistribution(distribution, min, max);
        }

        /// <summary>
        /// Creates the distribution an XElement describes, without the truncation bounds of a truncated distribution.
        /// </summary>
        /// <param name="xElement">The XElement to deserialize.</param>
        /// <returns>The deserialized distribution.</returns>
        /// <exception cref="ArgumentException">Thrown when the type is missing or invalid, or a parameter is missing or not a number.</exception>
        private static UnivariateDistributionBase CreateBaseDistribution(XElement xElement)
        {
            var typeAttribute = xElement.Attribute(nameof(UnivariateDistributionBase.Type));
            if (typeAttribute == null
                || !Enum.TryParse(typeAttribute.Value, out UnivariateDistributionType type)
                || !Enum.IsDefined(typeof(UnivariateDistributionType), type))
                throw new ArgumentException("The serialized distribution type is missing or invalid.", nameof(xElement));

            if (type == UnivariateDistributionType.Mixture)
                return Mixture.FromXElement(xElement)
                    ?? throw new ArgumentException("The serialized mixture is invalid.", nameof(xElement));
            if (type == UnivariateDistributionType.CompetingRisks)
                return CompetingRisks.FromXElement(xElement)
                    ?? throw new ArgumentException("The serialized competing-risks distribution is invalid.", nameof(xElement));
            if (type == UnivariateDistributionType.PertPercentile)
                return PertPercentile.FromXElement(xElement)
                    ?? throw new ArgumentException("The serialized percentile PERT distribution is invalid.", nameof(xElement));
            if (type == UnivariateDistributionType.PertPercentileZ)
                return PertPercentileZ.FromXElement(xElement)
                    ?? throw new ArgumentException("The serialized transformed percentile PERT distribution is invalid.", nameof(xElement));
            if (type == UnivariateDistributionType.Empirical)
                return EmpiricalDistribution.FromXElement(xElement);
            if (type == UnivariateDistributionType.KernelDensity)
                return KernelDensity.FromXElement(xElement);

            var distribution = CreateDistribution(type);
            var names = distribution.GetParameterPropertyNames;
            var values = new double[distribution.NumberOfParameters];
            for (int i = 0; i < values.Length; i++)
            {
                var parameterAttribute = xElement.Attribute(names[i]);
                if (parameterAttribute == null
                    || !double.TryParse(parameterAttribute.Value, System.Globalization.NumberStyles.Any, System.Globalization.CultureInfo.InvariantCulture, out values[i]))
                    throw new ArgumentException("The serialized distribution parameter '" + names[i] + "' is missing or invalid.", nameof(xElement));
            }

            // Invalid stored parameters are restored as stored; ParametersValid reports them.
            distribution.SetParameters(values);

            // A whole-number parameter cannot hold a non-finite value: it would be kept as a large finite one,
            // pass the parameter check, and be written back as that number.
            var held = distribution.GetParameters;
            for (int i = 0; i < values.Length; i++)
            {
                if (!Tools.IsFinite(values[i]) && Tools.IsFinite(held[i]))
                    throw new ArgumentException("The serialized distribution parameter '" + names[i] + "' is missing or invalid.", nameof(xElement));
            }
            DistributionNumerics.ReadConfigurationAttributes(xElement, distribution);
            return distribution;
        }

    }
}