using Numerics.Data;
using Numerics.Data.Statistics;
using Numerics.Mathematics.Optimization;
using Numerics.Sampling.MCMC;
using Numerics.Utilities;
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Serialization;
using System.Threading.Tasks;
using System.Xml.Linq;

namespace Numerics.Distributions
{

    /// <summary>
    /// A class for storing distribution uncertainty analysis results.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </para>
    /// </remarks>
    public class UncertaintyAnalysisResults
    {
        /// <summary>
        /// The number of accumulation chunks used by the reduction over sampled distributions.
        /// Fixed, not derived from the processor count, so the summation order, and therefore the
        /// mean curve, does not vary with the machine or the thread count.
        /// </summary>
        private const int ReductionChunks = 64;

        /// <summary>
        /// Construct an instance of the UncertaintyAnalysisResults class.
        /// </summary>
        /// <remarks>
        /// <see cref="AIC"/>, <see cref="BIC"/>, <see cref="DIC"/>, <see cref="RMSE"/> and <see cref="ERL"/> start
        /// as <see cref="double.NaN"/>, meaning not computed, as in the constructor that processes an ensemble.
        /// </remarks>
        public UncertaintyAnalysisResults()
        {
            AIC = double.NaN;
            BIC = double.NaN;
            DIC = double.NaN;
            RMSE = double.NaN;
            ERL = double.NaN;
        }

        /// <summary>
        /// Constructs a new instance with computed uncertainty metrics.
        /// </summary>
        /// <param name="parentDistribution">The parent (mode/point estimate) distribution.</param>
        /// <param name="sampledDistributions">Array of sampled distributions from posterior or bootstrap.</param>
        /// <param name="probabilities">Array of non-exceedance probabilities for quantile estimation.</param>
        /// <param name="alpha">The confidence level (default = 0.1 for 90% CI).</param>
        /// <param name="minProbability">Minimum probability for mean curve computation (default = 0.001).</param>
        /// <param name="maxProbability">Maximum probability for mean curve computation (default = 1 - 1e-9).</param>
        /// <param name="recordParameterSets">If true, stores all parameter sets from sampled distributions.</param>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="parentDistribution"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when a required array is null or empty.</exception>
        /// <exception cref="InvalidOperationException">Thrown when every sampled distribution is null or no finite sampled quantile is available.</exception>
        public UncertaintyAnalysisResults(UnivariateDistributionBase parentDistribution,
                                          UnivariateDistributionBase[] sampledDistributions,
                                          double[] probabilities,
                                          double alpha = 0.1,
                                          double minProbability = 0.001,
                                          double maxProbability = 1 - 1e-9,
                                          bool recordParameterSets = false)
        {
            if (parentDistribution is null)
                throw new ArgumentNullException(nameof(parentDistribution));
            ValidateSampledDistributions(sampledDistributions);
            if (probabilities == null || probabilities.Length == 0)
                throw new ArgumentException("Probabilities cannot be null or empty.", nameof(probabilities));

            ProcessModeCurve(parentDistribution, probabilities);
            ProcessConfidenceIntervals(sampledDistributions, probabilities, alpha);
            ProcessMeanCurve(sampledDistributions, probabilities, minProbability, maxProbability);

            if (recordParameterSets)
                ProcessParameterSets(sampledDistributions);

            // Set default values
            AIC = double.NaN;
            BIC = double.NaN;
            DIC = double.NaN;
            RMSE = double.NaN;
            ERL = double.NaN;
        }

        /// <summary>
        /// The parent probability distribution.
        /// </summary>
        public UnivariateDistributionBase? ParentDistribution { get; set; }

        /// <summary>
        /// The array of parameter sets.
        /// </summary>
        public ParameterSet[]? ParameterSets { get; set; }

        /// <summary>
        /// The confidence intervals.
        /// </summary>
        public double[,]? ConfidenceIntervals { get; set; }

        /// <summary>
        /// The mode (or computed) curve from the parent distribution.
        /// </summary>
        public double[]? ModeCurve { get; set; }

        /// <summary>
        /// The mean (or predictive) curve.
        /// </summary>
        public double[]? MeanCurve { get; set; }

        /// <summary>
        /// Gets or sets the Akaike information criteria (AIC) of the fit.
        /// </summary>
        public double AIC { get; set; }

        /// <summary>
        /// Gets or sets the Bayesian information criteria (BIC) of the fit.
        /// </summary>
        public double BIC { get; set; }

        /// <summary>
        /// Gets or sets the Deviance Information Criterion (DIC) of the fit. 
        /// </summary>
        public double DIC { get; set; }

        /// <summary>
        /// Gets or sets the Root Mean Square Error (RMSE) of the fit. 
        /// </summary>
        public double RMSE { get; set; }

        /// <summary>
        /// Gets or sets the Effective Record Length (ERL).
        /// </summary>
        public double ERL { get; set; }

        /// <summary>
        /// Returns the class as a byte array. 
        /// </summary>
        /// <param name="results">The uncertainty analysis results.</param>
        public static byte[] ToByteArray(UncertaintyAnalysisResults results)
        {
            var options = new JsonSerializerOptions
            {
                WriteIndented = false,
                DefaultIgnoreCondition = JsonIgnoreCondition.WhenWritingNull,
                IncludeFields = true,
                NumberHandling = JsonNumberHandling.AllowNamedFloatingPointLiterals
            };
            // Add custom converters for unsupported types
            options.Converters.Add(new Double2DArrayConverter());
            options.Converters.Add(new String2DArrayConverter());
            options.Converters.Add(new UnivariateDistributionConverter());
            return JsonSerializer.SerializeToUtf8Bytes(results, options);
        }

        /// <summary>
        /// Returns the class from a byte array. 
        /// </summary>
        /// <param name="bytes">Byte array.</param>
        /// <returns>The deserialized results, or null when the bytes are neither valid JSON nor a readable legacy blob.</returns>
        public static UncertaintyAnalysisResults? FromByteArray(byte[] bytes)
        {
            try
            {
                var options = new JsonSerializerOptions
                {
                    DefaultIgnoreCondition = JsonIgnoreCondition.WhenWritingNull,
                    IncludeFields = true,
                    NumberHandling = JsonNumberHandling.AllowNamedFloatingPointLiterals
                };
                // Add custom converters for unsupported types
                options.Converters.Add(new Double2DArrayConverter());
                options.Converters.Add(new String2DArrayConverter());
                options.Converters.Add(new UnivariateDistributionConverter());
                return JsonSerializer.Deserialize<UncertaintyAnalysisResults>(bytes, options);
            }
            catch (Exception)
            {
                // A blob written with the binary formatter fails to deserialize as a blob of JSON bytes.
                // If that happens, fall back to the legacy reader.
                return FromByteArrayLegacy(bytes);
            }
        }

        /// <summary>
        /// Returns the class from a byte array using the legacy BinaryFormatter.
        /// </summary>
        /// <param name="bytes">Byte array.</param>
        /// <returns>The deserialized results, or null when the bytes cannot be read.</returns>
        private static UncertaintyAnalysisResults? FromByteArrayLegacy(byte[] bytes)
        {
            try
            {
                using (var memStream = new MemoryStream())
                {
                    #pragma warning disable SYSLIB0011 // Suppress obsolete BinaryFormatter warning for legacy support
                    var binForm = new System.Runtime.Serialization.Formatters.Binary.BinaryFormatter();
                    memStream.Write(bytes, 0, bytes.Length);
                    memStream.Seek(0, SeekOrigin.Begin);
                    var obj = binForm.Deserialize(memStream);
                    #pragma warning restore SYSLIB0011
                    return (UncertaintyAnalysisResults)obj;
                }
            }
            catch (Exception)
            {
                // A blob from an incompatible version, or a runtime without BinaryFormatter support, cannot be
                // read. Returning null signals the caller to rerun the uncertainty analysis.
                return null;
            }
        }

        /// <summary>
        /// Returns the class as XElement. The parameter sets are not included. 
        /// </summary>
        public XElement ToXElement()
        {
            var result = new XElement(nameof(UncertaintyAnalysisResults));         
            if (ParentDistribution is not null) result.Add(ParentDistribution.ToXElement());
            result.SetAttributeValue(nameof(AIC), AIC.ToString("G17", CultureInfo.InvariantCulture));
            result.SetAttributeValue(nameof(BIC), BIC.ToString("G17", CultureInfo.InvariantCulture));
            result.SetAttributeValue(nameof(DIC), DIC.ToString("G17", CultureInfo.InvariantCulture));
            result.SetAttributeValue(nameof(RMSE), RMSE.ToString("G17", CultureInfo.InvariantCulture));
            result.SetAttributeValue(nameof(ERL), ERL.ToString("G17", CultureInfo.InvariantCulture));
            if (ModeCurve != null) result.SetAttributeValue(nameof(ModeCurve), String.Join("|", ModeCurve.Select(d => d.ToString("G17", CultureInfo.InvariantCulture))));
            if (MeanCurve != null) result.SetAttributeValue(nameof(MeanCurve), String.Join("|", MeanCurve.Select(d => d.ToString("G17", CultureInfo.InvariantCulture))));
            // CIs
            if (ConfidenceIntervals != null)
            {
                string CIstring = "";
                for (int i = 0; i < ConfidenceIntervals.GetLength(0); i++)
                {
                    for (int j = 0; j < ConfidenceIntervals.GetLength(1); j++)
                    {
                        CIstring += ConfidenceIntervals[i, j].ToString("G17", CultureInfo.InvariantCulture) + (j < ConfidenceIntervals.GetLength(1) - 1 ? "," : "");
                    }
                    CIstring += (i < ConfidenceIntervals.GetLength(0) - 1 ? "|" : "");
                }
                result.SetAttributeValue(nameof(ConfidenceIntervals), CIstring);
            }
            return result;
        }

        /// <summary>
        /// Returns the class from an XElement. 
        /// </summary>
        /// <param name="xElement">XElement to deserialize.</param>
        /// <remarks>
        /// The parent distribution is rebuilt through
        /// <see cref="UnivariateDistributionFactory.CreateDistribution(XElement)"/>, which restores stored parameters
        /// that do not define a valid distribution as stored. Check
        /// <see cref="UnivariateDistributionBase.ParametersValid"/> on it before evaluating it.
        /// </remarks>
        public static UncertaintyAnalysisResults FromXElement(XElement xElement)
        {
            var ua = new UncertaintyAnalysisResults();
            // Parent distribution
            var distElement = xElement.Element("Distribution");
            if (distElement != null)
                ua.ParentDistribution = UnivariateDistributionFactory.CreateDistribution(distElement);

            // AIC
            var aicAttr = xElement.Attribute(nameof(AIC));
            if (aicAttr != null)
            {
                double.TryParse(aicAttr.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out var aic);
                ua.AIC = aic;
            }
            // BIC
            var bicAttr = xElement.Attribute(nameof(BIC));
            if (bicAttr != null)
            {
                double.TryParse(bicAttr.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out var bic);
                ua.BIC = bic;
            }
            // DIC
            var dicAttr = xElement.Attribute(nameof(DIC));
            if (dicAttr != null)
            {
                double.TryParse(dicAttr.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out var dic);
                ua.DIC = dic;
            }
            // RMSE
            var rmseAttr = xElement.Attribute(nameof(RMSE));
            if (rmseAttr != null)
            {
                double.TryParse(rmseAttr.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out var rmse);
                ua.RMSE = rmse;
            }
            // ERL
            var erlAttr = xElement.Attribute(nameof(ERL));
            if (erlAttr != null)
            {
                double.TryParse(erlAttr.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out var erl);
                ua.ERL = erl;
            }

            // Mode Curve
            var modeCurveAttr = xElement.Attribute(nameof(ua.ModeCurve));
            if (modeCurveAttr != null)
            {
                var vals = modeCurveAttr.Value.Split('|');
                if (vals.Length > 0)
                {
                    ua.ModeCurve = new double[vals.Length];
                    for (int i = 0; i < vals.Length; i++)
                    {
                        double.TryParse(vals[i], NumberStyles.Any, CultureInfo.InvariantCulture, out ua.ModeCurve[i]);
                    }
                }
            }
            // Mean Curve
            var meanCurveAttr = xElement.Attribute(nameof(ua.MeanCurve));
            if (meanCurveAttr != null)
            {
                var vals = meanCurveAttr.Value.Split('|');
                if (vals.Length > 0)
                {
                    ua.MeanCurve = new double[vals.Length];
                    for (int i = 0; i < vals.Length; i++)
                    {
                        double.TryParse(vals[i], NumberStyles.Any, CultureInfo.InvariantCulture, out ua.MeanCurve[i]);
                    }
                }
            }
            // Confidence Intervals
            var ciAttr = xElement.Attribute(nameof(ua.ConfidenceIntervals));
            if (ciAttr != null)
            {
                var vals = ciAttr.Value.Split('|');
                if (vals.Length > 0)
                {
                    ua.ConfidenceIntervals = new double[vals.Length, vals[0].Split(',').Length];
                    for (int i = 0; i < vals.Length; i++)
                    {
                        var jVals = vals[i].Split(',');
                        for (int j = 0; j < jVals.Length; j++)
                        {
                            double.TryParse(jVals[j], NumberStyles.Any, CultureInfo.InvariantCulture, out ua.ConfidenceIntervals[i, j]);
                        }
                    }
                }
            }
            return ua;
        }

        /// <summary>
        /// Process and set the parent distribution and computed curve (mode, plug-in, point estimate).
        /// </summary>
        /// <param name="parentDistribution">The parent distribution.</param>
        /// <param name="probabilities">Array of non-exceedance probabilities.</param>
        public void ProcessModeCurve(UnivariateDistributionBase parentDistribution, double[] probabilities)
        {
            if (parentDistribution is null)
                throw new ArgumentNullException(nameof(parentDistribution));
            if (probabilities == null || probabilities.Length == 0)
                throw new ArgumentException("Probabilities cannot be null or empty.", nameof(probabilities));

            ParentDistribution = parentDistribution;
            ModeCurve = ParentDistribution.InverseCDF(probabilities);
        }

        /// <summary>
        /// Process and set the confidence intervals from a list of sampled distributions.
        /// </summary>
        /// <param name="sampledDistributions">The list of sampled distributions to process.</param>
        /// <param name="probabilities">Array of non-exceedance probabilities.</param>
        /// <param name="alpha">The confidence level; Default = 0.1, which will result in the 90% confidence intervals.</param>
        /// <exception cref="ArgumentException">Thrown when a required array is null or empty.</exception>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="alpha"/> is not strictly between zero and one.</exception>
        /// <exception cref="InvalidOperationException">Thrown when every sampled distribution is null or no finite sampled quantile is available.</exception>
        public void ProcessConfidenceIntervals(UnivariateDistributionBase[] sampledDistributions, double[] probabilities, double alpha = 0.1)
        {
            ValidateSampledDistributions(sampledDistributions);
            if (probabilities == null || probabilities.Length == 0)
                throw new ArgumentException("Probabilities cannot be null or empty.", nameof(probabilities));
            if (alpha <= 0 || alpha >= 1)
                throw new ArgumentOutOfRangeException(nameof(alpha), "Alpha must be between 0 and 1.");

            int B = sampledDistributions.Length;
            int p = probabilities.Length;
            double lowerCI = alpha / 2d;
            double upperCI = 1d - alpha / 2d;
            ConfidenceIntervals = new double[p, 2];

            // Loop over probabilities and record percentiles
            for (int i = 0; i < p; i++)
            {
                var XValues = new double[B];

                // Compute quantiles in parallel
                Parallel.For(0, B, idx => {
                    XValues[idx] = sampledDistributions[idx]?.InverseCDF(probabilities[i]) ?? double.NaN;
                });

                // Filter valid values and sort
                int validCount = 0;
                for (int j = 0; j < B; j++)
                {
                    if (Tools.IsFinite(XValues[j])) validCount++;
                }

                if (validCount == 0)
                    throw new InvalidOperationException($"No finite sampled quantiles are available for probability {probabilities[i]}.");

                var validValues = new double[validCount];
                int writeIdx = 0;
                for (int j = 0; j < B; j++)
                {
                    if (Tools.IsFinite(XValues[j]))
                        validValues[writeIdx++] = XValues[j];
                }

                Array.Sort(validValues);

                // Record percentiles for CIs
                ConfidenceIntervals[i, 0] = Statistics.Percentile(validValues, lowerCI, true);
                ConfidenceIntervals[i, 1] = Statistics.Percentile(validValues, upperCI, true);
            }
        }

        /// <summary>
        /// Computes the mean (predictive) curve by averaging CDFs across all sampled distributions.
        /// Uses log-spaced quantiles for efficient computation across wide ranges.
        /// </summary>
        /// <param name="sampledDistributions">Array of sampled distributions from posterior or bootstrap.</param>
        /// <param name="probabilities">Array of non-exceedance probabilities for interpolation.</param>
        /// <param name="minProbability">Minimum probability for range determination (default = 0.001).</param>
        /// <param name="maxProbability">Maximum probability for range determination (default = 1 - 1e-9).</param>
        /// <exception cref="ArgumentException">Thrown when a required array is null or empty.</exception>
        /// <exception cref="InvalidOperationException">Thrown when every sampled distribution is null.</exception>
        public void ProcessMeanCurve(UnivariateDistributionBase[] sampledDistributions, double[] probabilities, double minProbability = 0.001, double maxProbability = 1 - 1e-9)
        {
            ValidateSampledDistributions(sampledDistributions);
            if (probabilities == null || probabilities.Length == 0)
                throw new ArgumentException("Probabilities cannot be null or empty.", nameof(probabilities));

            MeanCurve = ComputeMeanCurve(sampledDistributions, null, probabilities, minProbability, maxProbability);
        }

        /// <summary>
        /// Computes the weighted mean (predictive) curve by averaging the CDFs of the sampled distributions with
        /// the given weights, for example the branch weights of a logic tree.
        /// </summary>
        /// <param name="sampledDistributions">Array of sampled distributions; null entries are skipped.</param>
        /// <param name="probabilities">Array of non-exceedance probabilities for interpolation.</param>
        /// <param name="weights">The non-negative, finite weight of each sampled distribution, aligned with
        /// <paramref name="sampledDistributions"/>. The weights need not sum to one.</param>
        /// <param name="minProbability">Minimum probability for range determination (default = 0.001).</param>
        /// <param name="maxProbability">Maximum probability for range determination (default = 1 - 1e-9).</param>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="weights"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when a required array is null or empty, the weights and
        /// distributions differ in length, or no non-null distribution has a positive weight.</exception>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when a weight is negative or not finite, or the total
        /// weight overflows.</exception>
        /// <exception cref="InvalidOperationException">Thrown when every sampled distribution is null.</exception>
        /// <remarks>
        /// <para>
        /// The expected non-exceedance probability at each grid quantile is
        /// sum(w_j F_j(x)) / sum(w_j) over the non-null distributions, which is the CDF of the mixture with the
        /// normalized weights. The quantile grid, the fixed-chunk reduction, the monotone filter and the
        /// interpolation are those of <see cref="ProcessMeanCurve(UnivariateDistributionBase[], double[], double, double)"/>,
        /// so the result does not depend on the machine or the thread count. A distribution with zero weight
        /// contributes neither to the sums nor to the quantile range.
        /// </para>
        /// <para>
        /// When every non-null distribution carries the same weight, the unweighted computation is used, so the
        /// mean curve is bitwise identical to
        /// <see cref="ProcessMeanCurve(UnivariateDistributionBase[], double[], double, double)"/> whatever the
        /// common value.
        /// </para>
        /// </remarks>
        public void ProcessMeanCurve(UnivariateDistributionBase[] sampledDistributions, double[] probabilities, double[] weights, double minProbability = 0.001, double maxProbability = 1 - 1e-9)
        {
            ValidateSampledDistributions(sampledDistributions);
            if (probabilities == null || probabilities.Length == 0)
                throw new ArgumentException("Probabilities cannot be null or empty.", nameof(probabilities));
            if (weights == null)
                throw new ArgumentNullException(nameof(weights));
            if (weights.Length != sampledDistributions.Length)
                throw new ArgumentException("There must be exactly one weight per sampled distribution.", nameof(weights));

            bool uniform = true;
            bool anyPositive = false;
            bool seen = false;
            double common = 0d;
            double sum = 0d;
            for (int j = 0; j < weights.Length; j++)
            {
                if (!Tools.IsFinite(weights[j]) || weights[j] < 0d)
                    throw new ArgumentOutOfRangeException(nameof(weights), "Each weight must be finite and non-negative.");
                if (sampledDistributions[j] is null) continue;
                if (weights[j] > 0d) anyPositive = true;
                sum += weights[j];
                if (!seen)
                {
                    common = weights[j];
                    seen = true;
                }
                else if (weights[j] != common)
                {
                    uniform = false;
                }
            }
            if (!anyPositive)
                throw new ArgumentException("At least one non-null sampled distribution must have a positive weight.", nameof(weights));
            if (double.IsInfinity(sum))
                throw new ArgumentOutOfRangeException(nameof(weights), "The total weight must be finite.");

            MeanCurve = ComputeMeanCurve(sampledDistributions, uniform ? null : weights, probabilities, minProbability, maxProbability);
        }

        /// <summary>
        /// Computes the mean curve over the sampled distributions, unweighted or weighted.
        /// </summary>
        /// <param name="sampledDistributions">The validated ensemble; null entries are skipped.</param>
        /// <param name="weights">Null for the unweighted mean; otherwise the validated weights, aligned with the ensemble.</param>
        /// <param name="probabilities">Array of non-exceedance probabilities for interpolation.</param>
        /// <param name="minProbability">Minimum probability for range determination.</param>
        /// <param name="maxProbability">Maximum probability for range determination.</param>
        /// <returns>The mean curve at <paramref name="probabilities"/>.</returns>
        /// <remarks>
        /// With <paramref name="weights"/> null every operation is that of the unweighted mean: each chunk adds the
        /// CDFs and the total is divided by the count of non-null distributions. With weights, each chunk adds
        /// w_j F_j(x) and its weight total, and the sum is divided by the total weight; distributions with zero
        /// weight are skipped. The quantiles are interpolated on a logarithmic scale only when every knot,
        /// including the first, is positive and the knots span more than one decade, the same rule as
        /// <see cref="BootstrapAnalysis.ExpectedProbabilities(IList{double}, IList{double}, IUnivariateDistribution[])"/>.
        /// </remarks>
        private static double[] ComputeMeanCurve(UnivariateDistributionBase[] sampledDistributions, double[]? weights, double[] probabilities, double minProbability, double maxProbability)
        {
            int B = sampledDistributions.Length;

            // Compute min and max X values across all distributions. The extremes merge per
            // partition; min and max are order-independent, so the result is the same however
            // the loop partitions.
            double minX = double.MaxValue;
            double maxX = double.MinValue;
            object lockObject = new object();

            Parallel.For(0, B,
                () => (Min: double.MaxValue, Max: double.MinValue),
                (j, state, local) =>
                {
                    if (sampledDistributions[j] is null) return local;
                    if (weights != null && weights[j] == 0d) return local;
                    var innerMin = sampledDistributions[j].InverseCDF(minProbability);
                    var innerMax = sampledDistributions[j].InverseCDF(maxProbability);
                    return (innerMin < local.Min ? innerMin : local.Min,
                            innerMax > local.Max ? innerMax : local.Max);
                },
                local =>
                {
                    lock (lockObject)
                    {
                        if (local.Min < minX) minX = local.Min;
                        if (local.Max > maxX) maxX = local.Max;
                    }
                });

            // Create log-spaced quantiles for efficient coverage
            double shift = minX <= 0 ? Math.Abs(minX) + 1d : 0;
            double min = minX + shift;
            double max = maxX + shift;
            int order = (int)Math.Floor(Math.Log10(max) - Math.Log10(min));
            int bins = Math.Max(200, Math.Min(1000, 100 * order));

            var quantiles = new double[bins];
            double delta = (Math.Log10(max) - Math.Log10(min)) / (bins - 1);

            for (int i = 0; i < bins; i++)
            {
                double logX = Math.Log10(min) + i * delta;
                quantiles[i] = Math.Pow(10, logX) - shift;
            }

            // Compute the expected probability at each quantile, summing over fixed chunks so the
            // result is independent of the thread count. The monotonic filter below can turn a
            // last-bit difference into a different number of interpolation knots.
            int chunkCount = Math.Min(ReductionChunks, B);
            var chunkSums = new double[chunkCount][];
            var chunkValid = new int[chunkCount];
            var chunkWeights = new double[chunkCount];
            for (int c = 0; c < chunkCount; c++) chunkSums[c] = new double[bins];

            Parallel.For(0, chunkCount, c =>
            {
                var accumulator = chunkSums[c];
                int start = (int)((long)c * B / chunkCount);
                int end = (int)((long)(c + 1) * B / chunkCount);
                int valid = 0;
                double weightSum = 0d;
                for (int j = start; j < end; j++)
                {
                    var distribution = sampledDistributions[j];
                    if (distribution is null) continue;
                    if (weights == null)
                    {
                        valid++;
                        for (int i = 0; i < bins; i++)
                        {
                            accumulator[i] += distribution.CDF(quantiles[i]);
                        }
                    }
                    else
                    {
                        double weight = weights[j];
                        if (weight == 0d) continue;
                        valid++;
                        weightSum += weight;
                        for (int i = 0; i < bins; i++)
                        {
                            accumulator[i] += weight * distribution.CDF(quantiles[i]);
                        }
                    }
                }
                chunkValid[c] = valid;
                chunkWeights[c] = weightSum;
            });

            int validDistributions = 0;
            for (int c = 0; c < chunkCount; c++) validDistributions += chunkValid[c];
            if (validDistributions == 0)
                throw new InvalidOperationException("At least one sampled distribution must be non-null.");

            double totalWeight = 0d;
            if (weights != null)
            {
                for (int c = 0; c < chunkCount; c++) totalWeight += chunkWeights[c];
            }

            var expected = new double[bins];
            for (int i = 0; i < bins; i++)
            {
                double total = 0d;
                for (int c = 0; c < chunkCount; c++) total += chunkSums[c][i];
                expected[i] = weights == null ? total / validDistributions : total / totalWeight;
            }

            // Build monotonic interpolation points. The range that decides the log transform
            // includes the first point, which is always an interpolation knot.
            var yVals = new List<double> { quantiles[0] };
            var xVals = new List<double> { expected[0] };
            double minY = quantiles[0];
            double maxY = quantiles[0];

            for (int i = 1; i < bins; i++)
            {
                if (expected[i] > xVals[xVals.Count - 1])
                {
                    minY = Math.Min(minY, quantiles[i]);
                    maxY = Math.Max(maxY, quantiles[i]);
                    yVals.Add(quantiles[i]);
                    xVals.Add(expected[i]);
                }
            }

            // Determine if log transform is appropriate
            bool useLogTransform = minY > 0 && (Math.Log10(maxY) - Math.Log10(minY)) > 1;

            // Interpolate mean curve at requested probabilities
            var linint = new Linear(xVals, yVals)
            {
                XTransform = Transform.NormalZ,
                YTransform = useLogTransform ? Transform.Logarithmic : Transform.None
            };
            return linint.Interpolate(probabilities);
        }

        /// <summary>
        /// Validates that an ensemble is present and contains at least one successful
        /// distribution.
        /// </summary>
        /// <param name="sampledDistributions">The ensemble to validate.</param>
        /// <exception cref="ArgumentException">Thrown when the ensemble is null or empty.</exception>
        /// <exception cref="InvalidOperationException">Thrown when every ensemble member is null.</exception>
        private static void ValidateSampledDistributions(UnivariateDistributionBase[] sampledDistributions)
        {
            if (sampledDistributions == null || sampledDistributions.Length == 0)
                throw new ArgumentException("Sampled distributions cannot be null or empty.", nameof(sampledDistributions));

            for (int i = 0; i < sampledDistributions.Length; i++)
            {
                if (sampledDistributions[i] is not null) return;
            }

            throw new InvalidOperationException("At least one sampled distribution must be non-null.");
        }

        /// <summary>
        /// Processes and stores the parameter sets from all sampled distributions. A sampled
        /// distribution that failed to fit contributes a parameter set of NaN values rather than a
        /// null entry, so a consumer indexing <see cref="ParameterSets"/> gets a value that
        /// propagates as NaN instead of throwing. <c>BootstrapAnalysis.ParameterSets</c> fills
        /// failures the same way.
        /// </summary>
        /// <param name="sampledDistributions">Array of sampled distributions to extract parameters from.</param>
        /// <exception cref="ArgumentException">Thrown when the sampled distributions are null, empty, or all failed.</exception>
        public void ProcessParameterSets(UnivariateDistributionBase[] sampledDistributions)
        {
            if (sampledDistributions == null || sampledDistributions.Length == 0)
                throw new ArgumentException("Sampled distributions cannot be null or empty.", nameof(sampledDistributions));

            int B = sampledDistributions.Length;
            int numberOfParameters = ParentDistribution?.NumberOfParameters ?? 0;
            if (numberOfParameters == 0)
            {
                for (int i = 0; i < B; i++)
                {
                    if (sampledDistributions[i] is not null)
                    {
                        numberOfParameters = sampledDistributions[i].NumberOfParameters;
                        break;
                    }
                }
            }
            if (numberOfParameters == 0)
                throw new ArgumentException("Every sampled distribution is null; the parameter count is unknown.", nameof(sampledDistributions));

            ParameterSets = new ParameterSet[B];

            Parallel.For(0, B, idx =>
            {
                if (sampledDistributions[idx] is not null)
                {
                    ParameterSets[idx] = new ParameterSet(sampledDistributions[idx].GetParameters, double.NaN);
                }
                else
                {
                    var parameters = new double[numberOfParameters];
                    for (int i = 0; i < numberOfParameters; i++) parameters[i] = double.NaN;
                    ParameterSets[idx] = new ParameterSet(parameters, double.NaN);
                }
            });
        }

    }
}
