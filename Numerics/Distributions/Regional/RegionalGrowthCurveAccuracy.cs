using System;
using System.Collections.Generic;
using System.Collections.ObjectModel;
using System.Threading.Tasks;
using Numerics.Data.Statistics;
using Numerics.Mathematics.LinearAlgebra;
using Numerics.Sampling;

namespace Numerics.Distributions.Regional
{
    /// <summary>
    /// The accuracy of a regional growth curve, from Monte Carlo simulation of regions with the record lengths and the
    /// intersite correlation of the observed one.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </para>
    /// <para>
    /// <b> Description: </b>
    /// The simulation of Hosking and Wallis (1997), section 6.4, also in the regsimq function of the R package lmomRFA.
    /// Every site of a simulated region is drawn from the same parent, scaled to the site's mean. The regional L-moment
    /// algorithm is then applied to the simulated region: the site ratios are averaged by record length and the chosen
    /// distribution is fitted to them. The estimated growth factor over the growth factor of the parent,
    /// R = q̂(F) / q(F), gives the relative bias, mean(R) − 1, the relative RMSE, (mean (R − 1)²)^½, and the error bounds
    /// q(F) / R_U and q(F) / R_L (equation 6.19), with R_L and R_U the (1 − level) / 2 and (1 + level) / 2 quantiles of R.
    /// </para>
    /// <para>
    /// Sites are independent by default. With a correlation matrix ρ, each year is one draw of a Gaussian copula with
    /// correlation ρ, or of a t copula with ρ and the given degrees of freedom. A site keeps the draws of the years it
    /// has, so sites that share years are correlated in those years only.
    /// </para>
    /// <para>
    /// A simulated region that the distribution cannot be fitted to, or with a site whose sample mean is not positive, is
    /// left out and counted in <see cref="FailedRealizations"/>. The accuracy is that of the growth curve alone; combine
    /// <see cref="SimulatedSiteMeans"/> and <see cref="SimulatedParameters"/>, whose rows are the same realizations, for
    /// the accuracy of site quantiles.
    /// </para>
    /// <para>
    /// Each realization has its own seed drawn from the master seed, so the results do not depend on the number of
    /// threads. The quantiles of R are those of <see cref="Statistics.Percentile(IList{double}, double, bool)"/>;
    /// lmomRFA uses the Weibull plotting position, a difference that vanishes as the realizations increase.
    /// </para>
    /// <para>
    /// <b> References: </b>
    /// Hosking, J. R. M. and Wallis, J. R. (1997). Regional Frequency Analysis: An Approach Based on L-Moments.
    /// Cambridge University Press. https://doi.org/10.1017/CBO9780511529443
    /// </para>
    /// </remarks>
    public class RegionalGrowthCurveAccuracy
    {
        private readonly double[] _probabilities, _growthFactors, _relativeBias, _relativeRMSE;
        private readonly double[] _lowerRatios, _upperRatios, _lowerBounds, _upperBounds;
        private readonly double[,] _siteMeans, _parameters;

        /// <summary>
        /// Simulates regions whose sites have the given record lengths, all starting in the same year.
        /// </summary>
        /// <param name="parent">The distribution every site is drawn from, up to its site mean; its own mean must be positive
        /// and finite. A fitted <see cref="RegionalGrowthCurve.GetDistribution"/> gives the accuracy of that curve.</param>
        /// <param name="distributionType">The distribution fitted to each simulated region, as for
        /// <see cref="RegionalGrowthCurve(UnivariateDistributionType, RegionalData)"/>.</param>
        /// <param name="recordLengths">The record length of each site, at least 4.</param>
        /// <param name="probabilities">The non-exceedance probabilities of the growth factors, strictly between 0 and 1.</param>
        /// <param name="correlation">Optional. The positive definite correlation matrix of the copula between sites. Null (the default) simulates independent sites.</param>
        /// <param name="degreesOfFreedom">Optional. The degrees of freedom of a t copula; positive infinity (the default) gives the Gaussian copula. Used only with a correlation matrix.</param>
        /// <param name="siteMeans">Optional. The mean of each site, positive. Null (the default) uses 1. The means scale <see cref="SimulatedSiteMeans"/> only.</param>
        /// <param name="level">Optional. The level of the error bounds, between 0 and 1. Default = 0.9.</param>
        /// <param name="realizations">Optional. The number of simulated regions, at least 2. Default = 1,000.</param>
        /// <param name="seed">Optional. The master seed of the simulations. Default = 12345.</param>
        /// <param name="maxDegreeOfParallelism">Optional. The largest number of simulations run at once; −1 (the default) leaves the choice to the scheduler. The results do not depend on it.</param>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="parent"/>, <paramref name="recordLengths"/> or <paramref name="probabilities"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when there are no sites or probabilities, a record length is below 4,
        /// the parent is invalid or its mean is not positive and finite, or the site means or the correlation matrix do
        /// not match the sites or are invalid.</exception>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when the distribution cannot be a growth curve, or a
        /// probability, the degrees of freedom, the level, the realizations or the degree of parallelism is out of range.</exception>
        /// <exception cref="InvalidOperationException">Thrown when fewer than two simulated regions could be fitted.</exception>
        public RegionalGrowthCurveAccuracy(UnivariateDistributionBase parent, UnivariateDistributionType distributionType,
            IList<int> recordLengths, IList<double> probabilities, double[,]? correlation = null,
            double degreesOfFreedom = double.PositiveInfinity, IList<double>? siteMeans = null, double level = 0.9,
            int realizations = 1000, int seed = 12345, int maxDegreeOfParallelism = -1)
            : this(parent, distributionType, ObservedYears(recordLengths), probabilities, correlation, degreesOfFreedom,
                  siteMeans, level, realizations, seed, maxDegreeOfParallelism)
        {
        }

        /// <summary>
        /// Simulates regions whose sites have values in the given years.
        /// </summary>
        /// <param name="parent">The distribution every site is drawn from, up to its site mean; its own mean must be positive
        /// and finite. A fitted <see cref="RegionalGrowthCurve.GetDistribution"/> gives the accuracy of that curve.</param>
        /// <param name="distributionType">The distribution fitted to each simulated region, as for
        /// <see cref="RegionalGrowthCurve(UnivariateDistributionType, RegionalData)"/>.</param>
        /// <param name="observedYears">Whether each site has a value in each year, indexed [site, year]; at least 4 years per site.</param>
        /// <param name="probabilities">The non-exceedance probabilities of the growth factors, strictly between 0 and 1.</param>
        /// <param name="correlation">Optional. The positive definite correlation matrix of the copula between sites. Null (the default) simulates independent sites.</param>
        /// <param name="degreesOfFreedom">Optional. The degrees of freedom of a t copula; positive infinity (the default) gives the Gaussian copula. Used only with a correlation matrix.</param>
        /// <param name="siteMeans">Optional. The mean of each site, positive. Null (the default) uses 1. The means scale <see cref="SimulatedSiteMeans"/> only.</param>
        /// <param name="level">Optional. The level of the error bounds, between 0 and 1. Default = 0.9.</param>
        /// <param name="realizations">Optional. The number of simulated regions, at least 2. Default = 1,000.</param>
        /// <param name="seed">Optional. The master seed of the simulations. Default = 12345.</param>
        /// <param name="maxDegreeOfParallelism">Optional. The largest number of simulations run at once; −1 (the default) leaves the choice to the scheduler. The results do not depend on it.</param>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="parent"/>, <paramref name="observedYears"/> or <paramref name="probabilities"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when there are no sites or probabilities, a site has fewer than 4
        /// years, the parent is invalid or its mean is not positive and finite, or the site means or the correlation
        /// matrix do not match the sites or are invalid.</exception>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when the distribution cannot be a growth curve, or a
        /// probability, the degrees of freedom, the level, the realizations or the degree of parallelism is out of range.</exception>
        /// <exception cref="InvalidOperationException">Thrown when fewer than two simulated regions could be fitted.</exception>
        public RegionalGrowthCurveAccuracy(UnivariateDistributionBase parent, UnivariateDistributionType distributionType,
            bool[,] observedYears, IList<double> probabilities, double[,]? correlation = null,
            double degreesOfFreedom = double.PositiveInfinity, IList<double>? siteMeans = null, double level = 0.9,
            int realizations = 1000, int seed = 12345, int maxDegreeOfParallelism = -1)
        {
            if (parent is null) throw new ArgumentNullException(nameof(parent));
            if (observedYears == null) throw new ArgumentNullException(nameof(observedYears));
            if (probabilities == null) throw new ArgumentNullException(nameof(probabilities));
            if (!RegionalGrowthCurve.IsSupported(distributionType))
                throw new ArgumentOutOfRangeException(nameof(distributionType), "The growth curve supports GLO, GEV, GNO, PE3, GPA and the four-parameter kappa.");
            if (!parent.ParametersValid) throw new ArgumentException("The parameters of the parent distribution are invalid.", nameof(parent));
            double parentMean = parent.Mean;
            if (!Tools.IsFinite(parentMean) || parentMean <= 0d)
                throw new ArgumentException("The mean of the parent distribution must be positive and finite.", nameof(parent));
            if (probabilities.Count == 0) throw new ArgumentException("There must be at least one probability.", nameof(probabilities));
            if (!(level > 0d && level < 1d)) throw new ArgumentOutOfRangeException(nameof(level), "The level must be between 0 and 1.");
            if (realizations < 2) throw new ArgumentOutOfRangeException(nameof(realizations), "The number of realizations must be at least 2.");
            if (maxDegreeOfParallelism == 0 || maxDegreeOfParallelism < -1)
                throw new ArgumentOutOfRangeException(nameof(maxDegreeOfParallelism), "The degree of parallelism must be positive or -1.");

            int sites = observedYears.GetLength(0), years = observedYears.GetLength(1), count = probabilities.Count;
            if (sites == 0) throw new ArgumentException("A region needs at least one site.", nameof(observedYears));
            for (int i = 0; i < sites; i++)
            {
                int n = 0;
                for (int j = 0; j < years; j++) if (observedYears[i, j]) n++;
                if (n < 4) throw new ArgumentException($"Site {i} has fewer than four years.", nameof(observedYears));
            }
            var means = new double[sites];
            if (siteMeans != null && siteMeans.Count != sites)
                throw new ArgumentException("There must be one mean per site.", nameof(siteMeans));
            for (int i = 0; i < sites; i++)
            {
                means[i] = siteMeans == null ? 1d : siteMeans[i];
                if (!Tools.IsFinite(means[i]) || means[i] <= 0d)
                    throw new ArgumentException("Every site mean must be positive and finite.", nameof(siteMeans));
            }
            var factor = correlation == null ? null : CorrelationFactor(correlation, sites);
            StudentT? copulaMarginal = null;
            GammaDistribution? mixing = null;
            if (!double.IsPositiveInfinity(degreesOfFreedom))
            {
                if (!Tools.IsFinite(degreesOfFreedom) || degreesOfFreedom < 1d)
                    throw new ArgumentOutOfRangeException(nameof(degreesOfFreedom), "The degrees of freedom must be at least 1.");
                if (factor != null)
                {
                    copulaMarginal = new StudentT(degreesOfFreedom);
                    mixing = new GammaDistribution(2d, degreesOfFreedom / 2d);
                }
            }

            _probabilities = new double[count];
            _growthFactors = new double[count];
            for (int k = 0; k < count; k++)
            {
                _probabilities[k] = probabilities[k];
                if (!(_probabilities[k] > 0d && _probabilities[k] < 1d))
                    throw new ArgumentOutOfRangeException(nameof(probabilities), "Every probability must be strictly between 0 and 1.");
                _growthFactors[k] = parent.InverseCDF(_probabilities[k]) / parentMean;
            }

            DistributionType = distributionType;
            Realizations = realizations;
            Seed = seed;
            Level = level;
            DegreesOfFreedom = factor == null ? double.PositiveInfinity : degreesOfFreedom;

            // The simulated regions. A row stays null when its fit fails.
            var simulatedMeans = new double[realizations][];
            var simulatedParameters = new double[realizations][];
            var ratios = new double[realizations][];
            var seeds = new MersenneTwister(seed).NextIntegers(1, int.MaxValue, realizations);
            var options = new ParallelOptions { MaxDegreeOfParallelism = maxDegreeOfParallelism };
            Parallel.For(0, realizations, options, () => parent.Clone(), (m, _, sampler) =>
            {
                var random = new MersenneTwister(seeds[m]);
                var samples = factor == null
                    ? IndependentSites(sampler, observedYears, random)
                    : CorrelatedSites(sampler, observedYears, factor, copulaMarginal, mixing, degreesOfFreedom, random);
                for (int i = 0; i < sites; i++)
                    for (int j = 0; j < samples[i].Count; j++) samples[i][j] *= means[i] / parentMean;
                try
                {
                    var data = RegionalData.FromSamples(samples);
                    var curve = new RegionalGrowthCurve(distributionType, data);
                    var ratio = curve.GrowthFactors(_probabilities);
                    for (int k = 0; k < count; k++)
                    {
                        if (!Tools.IsFinite(ratio[k])) return sampler;
                        ratio[k] = _growthFactors[k] > 0d ? ratio[k] / _growthFactors[k] : double.NaN;
                    }
                    simulatedMeans[m] = [.. data.Mean];
                    simulatedParameters[m] = curve.Parameters;
                    ratios[m] = ratio;
                }
                catch (Exception ex) when (ex is ArgumentException || ex is InvalidOperationException)
                {
                    // The distribution cannot be fitted to this region; its null row is counted as a failure below.
                    ratios[m] = null!;
                }
                return sampler;
            }, _ => { });

            var kept = new List<int>(realizations);
            for (int m = 0; m < realizations; m++)
                if (ratios[m] != null) kept.Add(m);
            FailedRealizations = realizations - kept.Count;
            if (kept.Count < 2)
                throw new InvalidOperationException($"Only {kept.Count} of {realizations} simulated regions could be fitted; the accuracy needs at least 2.");

            _siteMeans = new double[kept.Count, sites];
            _parameters = new double[kept.Count, simulatedParameters[kept[0]].Length];
            for (int r = 0; r < kept.Count; r++)
            {
                for (int i = 0; i < sites; i++) _siteMeans[r, i] = simulatedMeans[kept[r]][i];
                for (int p = 0; p < _parameters.GetLength(1); p++) _parameters[r, p] = simulatedParameters[kept[r]][p];
            }

            _relativeBias = new double[count];
            _relativeRMSE = new double[count];
            _lowerRatios = new double[count];
            _upperRatios = new double[count];
            _lowerBounds = new double[count];
            _upperBounds = new double[count];
            double tail = (1d - level) / 2d;
            var column = new double[kept.Count];
            for (int k = 0; k < count; k++)
            {
                double sum = 0d, squares = 0d;
                for (int r = 0; r < column.Length; r++)
                {
                    column[r] = ratios[kept[r]][k];
                    double error = column[r] - 1d;
                    sum += error;
                    squares += error * error;
                }
                _relativeBias[k] = sum / column.Length;
                _relativeRMSE[k] = Math.Sqrt(squares / column.Length);
                Array.Sort(column);
                _lowerRatios[k] = Statistics.Percentile(column, tail, true);
                _upperRatios[k] = Statistics.Percentile(column, 1d - tail, true);
                _lowerBounds[k] = _upperRatios[k] <= 0d ? double.PositiveInfinity : _growthFactors[k] / _upperRatios[k];
                _upperBounds[k] = _lowerRatios[k] <= 0d ? double.PositiveInfinity : _growthFactors[k] / _lowerRatios[k];
            }
        }

        /// <summary>
        /// Gets the distribution fitted to each simulated region.
        /// </summary>
        public UnivariateDistributionType DistributionType { get; }

        /// <summary>
        /// Gets the number of simulated regions, including those that could not be fitted.
        /// </summary>
        public int Realizations { get; }

        /// <summary>
        /// Gets the number of simulated regions left out because the distribution could not be fitted.
        /// </summary>
        public int FailedRealizations { get; }

        /// <summary>
        /// Gets the master seed of the simulations.
        /// </summary>
        public int Seed { get; }

        /// <summary>
        /// Gets the level of the error bounds.
        /// </summary>
        public double Level { get; }

        /// <summary>
        /// Gets the degrees of freedom of the t copula between sites; positive infinity for the Gaussian copula and for independent sites.
        /// </summary>
        public double DegreesOfFreedom { get; }

        /// <summary>
        /// Gets the non-exceedance probabilities F.
        /// </summary>
        public ReadOnlyCollection<double> Probabilities => Array.AsReadOnly(_probabilities);

        /// <summary>
        /// Gets the growth factors q(F) of the parent: its quantiles over its mean.
        /// </summary>
        public ReadOnlyCollection<double> GrowthFactors => Array.AsReadOnly(_growthFactors);

        /// <summary>
        /// Gets the relative bias of the estimated growth factors; NaN where the parent's growth factor is not positive.
        /// </summary>
        public ReadOnlyCollection<double> RelativeBias => Array.AsReadOnly(_relativeBias);

        /// <summary>
        /// Gets the relative RMSE of the estimated growth factors; NaN where the parent's growth factor is not positive.
        /// </summary>
        public ReadOnlyCollection<double> RelativeRMSE => Array.AsReadOnly(_relativeRMSE);

        /// <summary>
        /// Gets the (1 − <see cref="Level"/>) / 2 quantile R_L of the estimated over the true growth factor; NaN where the parent's growth factor is not positive.
        /// </summary>
        public ReadOnlyCollection<double> LowerRatios => Array.AsReadOnly(_lowerRatios);

        /// <summary>
        /// Gets the (1 + <see cref="Level"/>) / 2 quantile R_U of the estimated over the true growth factor; NaN where the parent's growth factor is not positive.
        /// </summary>
        public ReadOnlyCollection<double> UpperRatios => Array.AsReadOnly(_upperRatios);

        /// <summary>
        /// Gets the lower error bounds q(F) / R_U of the growth factors; positive infinity where R_U is not positive, and
        /// NaN where the parent's growth factor is not positive.
        /// </summary>
        public ReadOnlyCollection<double> LowerBounds => Array.AsReadOnly(_lowerBounds);

        /// <summary>
        /// Gets the upper error bounds q(F) / R_L of the growth factors; positive infinity where R_L is not positive, and
        /// NaN where the parent's growth factor is not positive.
        /// </summary>
        public ReadOnlyCollection<double> UpperBounds => Array.AsReadOnly(_upperBounds);

        /// <summary>
        /// Returns the sample means of the simulated sites.
        /// </summary>
        /// <returns>A copy indexed [fitted realization, site], in simulation order.</returns>
        public double[,] SimulatedSiteMeans() => (double[,])_siteMeans.Clone();

        /// <summary>
        /// Returns the parameters of the growth curve fitted to each simulated region.
        /// </summary>
        /// <returns>A copy indexed [fitted realization, parameter], in simulation order and the family's own parameter order.</returns>
        public double[,] SimulatedParameters() => (double[,])_parameters.Clone();

        /// <summary>
        /// Returns the years of sites whose records start in the same year.
        /// </summary>
        /// <param name="recordLengths">The record length of each site.</param>
        /// <returns>Whether each site has a value in each year, indexed [site, year].</returns>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="recordLengths"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when there are no sites or a record length is below 4.</exception>
        private static bool[,] ObservedYears(IList<int> recordLengths)
        {
            if (recordLengths == null) throw new ArgumentNullException(nameof(recordLengths));
            if (recordLengths.Count == 0) throw new ArgumentException("A region needs at least one site.", nameof(recordLengths));
            int years = 0;
            for (int i = 0; i < recordLengths.Count; i++)
            {
                if (recordLengths[i] < 4) throw new ArgumentException($"Site {i} has a record length below 4.", nameof(recordLengths));
                years = Math.Max(years, recordLengths[i]);
            }
            var observed = new bool[recordLengths.Count, years];
            for (int i = 0; i < recordLengths.Count; i++)
                for (int j = 0; j < recordLengths[i]; j++) observed[i, j] = true;
            return observed;
        }

        /// <summary>
        /// Validates a correlation matrix and returns its lower Cholesky factor.
        /// </summary>
        /// <param name="correlation">The correlation matrix.</param>
        /// <param name="sites">The number of sites.</param>
        /// <returns>The factor L with L Lᵀ equal to the matrix.</returns>
        /// <exception cref="ArgumentException">Thrown when the matrix does not match the sites, is not a symmetric matrix
        /// with a unit diagonal, or is not positive definite.</exception>
        private static double[,] CorrelationFactor(double[,] correlation, int sites)
        {
            if (correlation.GetLength(0) != sites || correlation.GetLength(1) != sites)
                throw new ArgumentException("The correlation matrix must have one row and one column per site.", nameof(correlation));
            for (int i = 0; i < sites; i++)
            {
                if (!(Math.Abs(correlation[i, i] - 1d) <= 1E-10))
                    throw new ArgumentException("The correlation matrix must have a unit diagonal.", nameof(correlation));
                for (int j = 0; j < i; j++)
                    if (!(Math.Abs(correlation[i, j]) <= 1d) || !(Math.Abs(correlation[i, j] - correlation[j, i]) <= 1E-10))
                        throw new ArgumentException("The correlation matrix must be symmetric with values between -1 and 1.", nameof(correlation));
            }
            CholeskyDecomposition cholesky;
            try
            {
                cholesky = new CholeskyDecomposition(new Matrix(correlation));
            }
            catch (Exception ex)
            {
                throw new ArgumentException("The correlation matrix must be positive definite.", nameof(correlation), ex);
            }
            return cholesky.L.ToArray();
        }

        /// <summary>
        /// Draws independent sites, one after another.
        /// </summary>
        /// <param name="parent">The parent distribution.</param>
        /// <param name="observed">The years of each site.</param>
        /// <param name="random">The generator of the realization.</param>
        /// <returns>The sample of each site.</returns>
        private static IList<double>[] IndependentSites(UnivariateDistributionBase parent, bool[,] observed, MersenneTwister random)
        {
            var samples = new IList<double>[observed.GetLength(0)];
            for (int i = 0; i < samples.Length; i++)
            {
                var sample = new List<double>(observed.GetLength(1));
                for (int j = 0; j < observed.GetLength(1); j++)
                    if (observed[i, j]) sample.Add(parent.InverseCDF(random.GenRandReal3()));
                samples[i] = sample;
            }
            return samples;
        }

        /// <summary>
        /// Draws correlated sites, one year after another.
        /// </summary>
        /// <param name="parent">The parent distribution.</param>
        /// <param name="observed">The years of each site.</param>
        /// <param name="factor">The lower Cholesky factor of the correlation matrix.</param>
        /// <param name="marginal">The margin of a t copula, or null for the Gaussian copula.</param>
        /// <param name="mixing">The χ² distribution of a t copula's mixing variate, or null for the Gaussian copula.</param>
        /// <param name="degreesOfFreedom">The degrees of freedom of a t copula.</param>
        /// <param name="random">The generator of the realization.</param>
        /// <returns>The sample of each site.</returns>
        private static IList<double>[] CorrelatedSites(UnivariateDistributionBase parent, bool[,] observed, double[,] factor,
            StudentT? marginal, GammaDistribution? mixing, double degreesOfFreedom, MersenneTwister random)
        {
            int sites = observed.GetLength(0), years = observed.GetLength(1);
            var samples = new IList<double>[sites];
            for (int i = 0; i < sites; i++) samples[i] = new List<double>(years);
            var z = new double[sites];
            for (int j = 0; j < years; j++)
            {
                for (int i = 0; i < sites; i++) z[i] = Normal.StandardZ(random.GenRandReal3());
                double scale = mixing is null ? 1d : Math.Sqrt(degreesOfFreedom / mixing.InverseCDF(random.GenRandReal3()));
                for (int i = 0; i < sites; i++)
                {
                    if (!observed[i, j]) continue;
                    double x = 0d;
                    for (int k = 0; k <= i; k++) x += factor[i, k] * z[k];
                    samples[i].Add(parent.InverseCDF(marginal is null ? Normal.StandardCDF(x) : marginal.CDF(x * scale)));
                }
            }
            return samples;
        }
    }
}
