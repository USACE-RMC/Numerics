using System;
using System.Collections.Generic;
using System.Collections.ObjectModel;
using System.Globalization;
using System.Linq;
using System.Threading.Tasks;
using System.Xml.Linq;
using Numerics.Data;
using Numerics.Data.Statistics;
using Numerics.Sampling;

namespace Numerics.Distributions
{

    /// <summary>
    /// The kernel density distribution function.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </para>
    /// <para>
    /// A sample whose points are all equal has no spread to estimate a distribution function from. <see cref="CDF"/> at that
    /// point and <see cref="InverseCDF"/> between 0 and 1 then return <see cref="double.NaN"/>.
    /// </para>
    /// <para>
    /// <b> References: </b>
    /// <list type="bullet">
    /// <item><description>
    /// <see href = "https://en.wikipedia.org/wiki/Kernel_density_estimation" />
    /// </description></item>
    /// </list>
    /// </para>
    /// </remarks>
    [Serializable]
    public class KernelDensity : UnivariateDistributionBase, IBootstrappable
    {
  
        /// <summary>
        /// Constructs a Gaussian Kernel Density distribution from 30 random samples of a standard Normal distribution using the default bandwidth.
        /// </summary>
        public KernelDensity()
        {
            var sample = new Normal().GenerateRandomValues(30);
            SetSampleData(sample);
            KernelDistribution = KernelType.Gaussian;
            Bandwidth = BandwidthRule(sample);
        }

        /// <summary>
        /// Constructs a Gaussian Kernel Density distribution from a sample of data using the default bandwidth.
        /// </summary>
        /// <param name="sampleData">Sample of data, no sorting is assumed.</param>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="sampleData"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when the sample is empty or contains a non-finite value.</exception>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when the sample produces a non-positive or non-finite default bandwidth.</exception>
        public KernelDensity(IList<double> sampleData)
        {
            SetSampleData(sampleData);
            KernelDistribution = KernelType.Gaussian;
            Bandwidth = BandwidthRule(sampleData);
        }

        /// <summary>
        /// Constructs a Kernel Density distribution from a sample of data with a specified Kernel type using the default bandwidth.
        /// </summary>
        /// <param name="sampleData">Sample of data, no sorting is assumed.</param>
        /// <param name="kernel">The kernel distribution type.</param>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="sampleData"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when the sample is empty or contains a non-finite value.</exception>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="kernel"/> is undefined or the sample produces an invalid default bandwidth.</exception>
        public KernelDensity(IList<double> sampleData, KernelType kernel)
        {
            SetSampleData(sampleData);
            KernelDistribution = kernel;
            Bandwidth = BandwidthRule(sampleData);
        }

        /// <summary>
        /// Constructs a Kernel Density distribution from a sample of data with a specified Kernel type and bandwidth.
        /// </summary>
        /// <param name="sampleData">Sample of data, no sorting is assumed.</param>
        /// <param name="kernel">The kernel distribution type.</param>
        /// <param name="bandwidthParameter">The bandwidth parameter.</param>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="sampleData"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when the sample is empty or contains a non-finite value.</exception>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="kernel"/> is undefined or <paramref name="bandwidthParameter"/> is not finite and strictly positive.</exception>
        public KernelDensity(IList<double> sampleData, KernelType kernel, double bandwidthParameter)
        {
            SetSampleData(sampleData);
            KernelDistribution = kernel;
            Bandwidth = bandwidthParameter;
        }

        /// <summary>
        /// Constructs a weighted Kernel Density distribution.
        /// </summary>
        /// <param name="sampleData">Sample values xᵢ.</param>
        /// <param name="weights">Positive weights wᵢ (length must match sampleData).</param>
        /// <param name="kernel">Kernel type (default Gaussian).</param>
        /// <param name="bandwidthParameter">
        /// Optional bandwidth. If null, Silverman’s rule is applied using the weighted standard deviation.
        /// </param>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="sampleData"/> or <paramref name="weights"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when the sample and weights are empty, mismatched, non-finite, negative, or have no positive total weight.</exception>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="kernel"/> is undefined or the selected bandwidth is not finite and strictly positive.</exception>
        public KernelDensity(IList<double> sampleData, IList<double> weights, KernelType kernel = KernelType.Gaussian, double? bandwidthParameter = null)
        {
            if (sampleData == null) throw new ArgumentNullException(nameof(sampleData));
            if (weights == null) throw new ArgumentNullException(nameof(weights));
            if (weights.Count != sampleData.Count)
                throw new ArgumentException("weights length must match sampleData length");

            SetSampleData(sampleData, weights);            // <‑‑ overloaded version
            KernelDistribution = kernel;
            Bandwidth = bandwidthParameter ?? BandwidthRule(sampleData, weights);  // weighted rule of thumb
        }


        /// <summary>
        /// Kernel distribution type.
        /// </summary>
        public enum KernelType
        {
            /// <summary>
            /// Epanechnikov kernel.
            /// </summary>
            Epanechnikov,
            /// <summary>
            /// Gaussian kernel.
            /// </summary>
            Gaussian,
            /// <summary>
            /// Triangular kernel.
            /// </summary>
            Triangular,
            /// <summary>
            /// Uniform kernel.
            /// </summary>
            Uniform
        }

        private double[] _sampleData = null!;
        private double _bandwidth;
        private KernelType _kernelDistribution;
        private IKernel _kernel = null!;
        private bool _cdfCreated = false;
        private OrderedPairedData opd = null!;
        private double u1, u2, u3, u4;
        private double[]? _weights;     // one weight per sample (unnormalised)
        private double _sumW = 1.0;  // Σ wᵢ   (defaults to 1 for un‑weighted case)

        /// <summary>
        /// The number of accumulation chunks used by the density reduction. Fixed, not derived from the
        /// processor count, so the summation order, and therefore the returned density, does not vary
        /// with the machine or the thread count.
        /// </summary>
        private const int ReductionChunks = 64;


        /// <summary>
        /// Returns the array of X values. Points On the cumulative curve are specified
        /// with increasing value and increasing probability.
        /// </summary>
        public ReadOnlyCollection<double> SampleData => new ReadOnlyCollection<double>(_sampleData);

        /// <summary>
        /// Gets and sets the kernel distribution type.
        /// </summary>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when the assigned kernel type is undefined.</exception>
        public KernelType KernelDistribution
        {
            get { return _kernelDistribution; }
            set
            {
                if (!Enum.IsDefined(typeof(KernelType), value))
                    throw new ArgumentOutOfRangeException(nameof(KernelDistribution), value, "The kernel type is not defined.");

                _kernelDistribution = value;
                if (_kernelDistribution == KernelType.Epanechnikov)
                {
                    _kernel = new EpanechnikovKernel();
                }
                else if (_kernelDistribution == KernelType.Gaussian)
                {
                    _kernel = new GaussianKernel();
                }
                else if (_kernelDistribution == KernelType.Triangular)
                {
                    _kernel = new TriangularKernel();
                }
                else if (_kernelDistribution == KernelType.Uniform)
                {
                    _kernel = new UniformKernel();
                }
                _cdfCreated = false;
            }
        }

        /// <summary>
        /// Gets and sets the bandwidth parameter used in the kernel density estimation.
        /// </summary>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when the assigned bandwidth is not finite and strictly positive.</exception>
        public double Bandwidth
        {
            get { return _bandwidth; }
            set
            {
                ValidateParameters(value, true);
                _bandwidth = value;
                _parametersValid = true;
                _cdfCreated = false;
            }
        }

        /// <summary>
        /// Gets the sample size of the distribution.
        /// </summary>
        public int SampleSize
        {
            get { return _sampleData.Count(); }
        }

        /// <summary>
        /// Determines the interpolation transform for the sample data X-values.
        /// </summary>
        public Transform XTransform { get; set; } = Transform.None;

        /// <summary>
        /// Determines the interpolation transform for the Probability-values.
        /// </summary>
        public Transform ProbabilityTransform { get; set; } = Transform.NormalZ;

        /// <summary>
        /// Determines whether to use the data to set the minimum or maximum limits. If false, the limits are the data min and max +- 3 * Bandwidth, respectively. 
        /// </summary>
        public bool BoundedByData { get; set; } = true;

        /// <inheritdoc/>
        public override int NumberOfParameters
        {
            get { return 3; }
        }

        /// <inheritdoc/>
        public override UnivariateDistributionType Type
        {
            get { return UnivariateDistributionType.KernelDensity; }
        }

        /// <inheritdoc/>
        public override string DisplayName
        {
            get { return "Kernel Density"; }
        }

        /// <inheritdoc/>
        public override string ShortDisplayName
        {
            get { return "KDE"; }
        }

        /// <inheritdoc/>
        public override string[,] ParametersToString
        {
            get
            {
                var parmString = new string[3, 2];
                string Xstring = "{";
                for (int i = 0; i < _sampleData.Count(); i++)
                {
                    Xstring += _sampleData[i].ToString();
                    if (i < _sampleData.Count() - 1)
                    {
                        Xstring += ",";
                    }
                }

                Xstring += "}";
                parmString[0, 0] = "Sample Data";
                parmString[1, 0] = "Kernel Type";
                parmString[2, 0] = "Bandwidth";
                parmString[0, 1] = Xstring;
                parmString[1, 1] = KernelDistribution.ToString();
                parmString[2, 1] = Bandwidth.ToString();
                return parmString;
            }
        }

        /// <inheritdoc/>
        public override string[] ParameterNamesShortForm
        {
            get { return ["Data()", "Kernel", "BW"]; }
        }

        /// <inheritdoc/>
        public override string[] GetParameterPropertyNames
        {
            get { return [nameof(SampleData), nameof(KernelDistribution), nameof(Bandwidth)]; }
        }

        /// <inheritdoc/>
        public override double[] GetParameters
        {
            get { return []; }
        }

        /// <summary>
        /// Set Product (Central) Moments
        /// </summary>
        /// <param name="sampleData">Sample of data, no sorting is assumed.</param>
        private void ComputeMoments(IList<double> sampleData)
        {
            var moments = Statistics.ProductMoments(sampleData);
            u1 = moments[0];
            u2 = moments[1];
            u3 = moments[2];
            u4 = moments[3];
        }

        /// <summary>
        /// Set Product (Central) Moments
        /// </summary>
        /// <param name="sample">Sample of data, no sorting is assumed.</param>
        /// <param name="w">A list of weights.</param>
        private void ComputeMoments(IList<double> sample, IList<double> w)
        {
            double m = w.Zip(sample, (wi, xi) => wi * xi).Sum() / _sumW;
            double v = w.Zip(sample, (wi, xi) => wi * (xi - m) * (xi - m)).Sum() / _sumW;
            double s3 = w.Zip(sample, (wi, xi) => wi * Math.Pow(xi - m, 3)).Sum() / _sumW;
            double s4 = w.Zip(sample, (wi, xi) => wi * Math.Pow(xi - m, 4)).Sum() / _sumW;

            u1 = m;
            u2 = Math.Sqrt(v);
            u3 = s3 / Math.Pow(u2, 3);
            u4 = s4 / Math.Pow(u2, 4) - 3.0;
        }


        /// <inheritdoc/>
        public override double Mean
        {
            get { return u1; }
        }

        /// <inheritdoc/>
        public override double Median
        {
            get { return InverseCDF(0.5d); }
        }

        /// <inheritdoc/>
        /// <remarks>
        /// <para>
        /// The global mode on [InverseCDF(0.001), InverseCDF(0.999)]. The density is first ranked on an equally spaced
        /// grid of 65 to 4097 points, with spacing at most a quarter of the bandwidth below the cap, using the linearly binned estimate
        /// (Wand, M. P., and Jones, M. C., 1995, Kernel Smoothing, Chapman &amp; Hall, https://doi.org/10.1201/b14876): the sample is binned onto the grid and convolved with the kernel, which costs
        /// O(n + grid · bandwidth / spacing) instead of a full density evaluation per grid point. The grid peaks within
        /// 0.9 of the highest are then polished with a bounded Brent search of the exact density over two grid cells,
        /// and the polished point with the largest exact density is returned.
        /// </para>
        /// <para>
        /// A peak narrower than the grid spacing, or one whose binned value is below 0.9 of the highest, can be missed;
        /// at a quarter bandwidth the binned estimate is within a few percent of the exact one. When the range exceeds
        /// 1024 bandwidths the 4097-point cap makes the spacing coarser than a quarter bandwidth, and the eight highest
        /// binned peaks at or above half the binned maximum are then re-ranked by the exact density.
        /// </para>
        /// </remarks>
        public override double Mode
        {
            get
            {
                double lower = InverseCDF(0.001), upper = InverseCDF(0.999);
                if (!(upper > lower)) return lower;
                double[] grid = BinnedGridDensity(lower, upper);
                if ((upper - lower) / (grid.Length - 1) > 0.25d * Bandwidth)
                {
                    // The 4097-point cap binds, so the grid is coarser than a quarter bandwidth and the binned values can
                    // misrank close peaks: the eight highest binned peaks at or above half the binned maximum are
                    // re-ranked by the exact density, which costs O(n) each.
                    double step = (upper - lower) / (grid.Length - 1);
                    var peaks = new List<int>();
                    double highest = 0d;
                    for (int i = 0; i < grid.Length; i++)
                    {
                        bool left = i == 0 || grid[i] >= grid[i - 1];
                        bool right = i == grid.Length - 1 || grid[i] > grid[i + 1];
                        if (left && right) peaks.Add(i);
                        if (grid[i] > highest) highest = grid[i];
                    }
                    peaks.Sort((a, b) => grid[b].CompareTo(grid[a]));
                    var exact = (double[])grid.Clone();
                    for (int k = 0; k < peaks.Count && k < 8 && grid[peaks[k]] >= 0.5d * highest; k++)
                        exact[peaks[k]] = PDF(lower + peaks[k] * step);
                    grid = exact;
                }
                return DistributionNumerics.GridMode(PDF, lower, upper, grid);
            }
        }

        /// <summary>
        /// Returns the linearly binned kernel density estimate on an equally spaced grid over
        /// [lower, upper] with spacing at most a quarter of the bandwidth.
        /// </summary>
        /// <param name="lower">The left end of the grid.</param>
        /// <param name="upper">The right end of the grid; greater than <paramref name="lower"/>.</param>
        /// <returns>The binned density at the grid points, normalized as <see cref="PDF(double)"/> is.</returns>
        /// <remarks>
        /// Each sample point's weight is split between the two nearest bins of a bin grid that extends the density grid
        /// by the kernel's reach (8 bandwidths for the Gaussian kernel, 1 for the compact kernels); points beyond it
        /// cannot reach the density grid. The binned weights are then convolved with the kernel sampled at the bin
        /// offsets.
        /// </remarks>
        private double[] BinnedGridDensity(double lower, double upper)
        {
            double h = Bandwidth;
            int points = (int)Math.Min(4097d, Math.Max(65d, Math.Ceiling((upper - lower) / (0.25d * h)) + 1d));
            double step = (upper - lower) / (points - 1);
            double reach = _kernelDistribution == KernelType.Gaussian ? 8d : 1d;
            int offset = (int)Math.Ceiling(reach * h / step);
            int bins = points + 2 * offset;
            double binLower = lower - offset * step;
            var counts = new double[bins + 1];
            for (int i = 0; i < _sampleData.Length; i++)
            {
                double position = (_sampleData[i] - binLower) / step;
                if (!(position >= 0d && position <= bins - 1)) continue;
                int k = (int)position;
                double fraction = position - k;
                double w = _weights == null ? 1d : _weights[i];
                counts[k] += w * (1d - fraction);
                counts[k + 1] += w * fraction;
            }
            var kernel = new double[2 * offset + 1];
            for (int d = -offset; d <= offset; d++) kernel[d + offset] = _kernel.Function(d * step / h);
            var density = new double[points];
            // The same normalization as PDF, so binned and exact values are on one scale.
            double scale = 1d / ((_weights == null ? _sampleData.Length : _sumW) * h);
            for (int j = 0; j < points; j++)
            {
                double sum = 0d;
                int center = j + offset;
                for (int d = -offset; d <= offset; d++) sum += kernel[d + offset] * counts[center + d];
                density[j] = sum * scale;
            }
            return density;
        }

        /// <inheritdoc/>
        public override double StandardDeviation
        {
            get { return u2; }
        }

        /// <inheritdoc/>
        public override double Skewness
        {
            get { return u3; }
        }

        /// <inheritdoc/>
        public override double Kurtosis
        {
            get { return u4; }
        }

        /// <inheritdoc/>
        public override double Minimum
        {
            get
            {
                if (_sampleData is null) return double.NaN;
                if (_sampleData.Count() == 0) return double.NaN;
                return BoundedByData ? Tools.Min(SampleData) : Tools.Min(SampleData) - 3 * Bandwidth;
            }
        }

        /// <inheritdoc/>
        public override double Maximum
        {
            get
            {
                if (_sampleData is null) return double.NaN;
                if (_sampleData.Count() == 0) return double.NaN;
                return BoundedByData ? Tools.Max(SampleData) : Tools.Max(SampleData) + 3 * Bandwidth;
            }
        }

        /// <inheritdoc/>
        public override double[] MinimumOfParameters
        {
            get { return [double.MinValue, 0d]; }
        }

        /// <inheritdoc/>
        public override double[] MaximumOfParameters
        {
            get { return [double.MaxValue, double.MaxValue]; }
        }

        #region Kernel Distributions

        /// <summary>
        /// Simple interface for kernel functions.
        /// </summary>
        private interface IKernel
        {
            /// <summary>
            /// Evaluates the kernel function at the specified point.
            /// </summary>
            /// <param name="x">The point at which to evaluate the kernel.</param>
            /// <returns>
            /// The kernel value.
            /// </returns>
            double Function(double x);
        }

        /// <summary>
        /// Epanechnikov kernel with a min of -1 and max of 1.
        /// </summary>
        private class EpanechnikovKernel : IKernel
        {
            /// <summary>
            /// Evaluates the Epanechnikov kernel function at the specified point.
            /// </summary>
            /// <param name="x">The point at which to evaluate the kernel.</param>
            /// <returns>
            /// The kernel value: 0.75(1-x²) for |x| ≤ 1, and 0 otherwise.
            /// </returns>
            /// <remarks>
            /// The Epanechnikov kernel is optimal in minimizing the mean integrated squared error
            /// and has compact support on [-1, 1].
            /// </remarks>
            public double Function(double x)
            {
                if (Math.Abs(x) <= 1.0d)
                {
                    return 0.75d * (1d - x * x);
                }
                else
                {
                    return 0.0d;
                }
            }
        }

        /// <summary>
        /// Gaussian kernel with a mean of 0 and standard deviation of 1.
        /// This is the default kernel.
        /// </summary>
        private class GaussianKernel : IKernel
        {
            /// <summary>
            /// Evaluates the Gaussian (Normal) kernel function at the specified point.
            /// </summary>
            /// <param name="x">The point at which to evaluate the kernel.</param>
            /// <returns>
            /// The standard normal PDF value at x: (1/√(2π)) * exp(-x²/2).
            /// </returns>
            /// <remarks>
            /// This is the default kernel for kernel density estimation. It has infinite support
            /// and is infinitely differentiable.
            /// </remarks>
            public double Function(double x)
            {
                return Normal.StandardPDF(x);
            }
        }

        /// <summary>
        /// Triangular kernel with a min of -1, mode of 0, and max of 1.
        /// </summary>
        private class TriangularKernel : IKernel
        {
            private Triangular _triangularDist = new Triangular(-1.0d, 0.0d, 1.0d);

            /// <summary>
            /// Evaluates the triangular kernel function at the specified point.
            /// </summary>
            /// <param name="x">The point at which to evaluate the kernel.</param>
            /// <returns>
            /// The triangular PDF value at x with minimum -1, mode 0, and maximum 1.
            /// Returns (1 - |x|) for |x| ≤ 1, and 0 otherwise.
            /// </returns>
            /// <remarks>
            /// The triangular kernel has compact support on [-1, 1] and is computationally efficient.
            /// </remarks>
            public double Function(double x)
            {
                return _triangularDist.PDF(x);
            }
        }

        /// <summary>
        /// Uniform kernel with a min of -1 and max of 1.
        /// </summary>
        private class UniformKernel : IKernel
        {
            private Uniform _uniformDist = new Uniform(-1.0d, 1.0d);

            /// <summary>
            /// Evaluates the uniform kernel function at the specified point.
            /// </summary>
            /// <param name="x">The point at which to evaluate the kernel.</param>
            /// <returns>
            /// The uniform PDF value: 0.5 for |x| ≤ 1, and 0 otherwise.
            /// </returns>
            /// <remarks>
            /// The uniform kernel has compact support on [-1, 1] and gives equal weight
            /// to all points within the bandwidth. This is the simplest kernel but has
            /// discontinuous derivatives.
            /// </remarks>
            public double Function(double x)
            {
                return _uniformDist.PDF(x);
            }
        }

        #endregion

        /// <summary>
        /// Gets the default estimate of the bandwidth parameter.
        /// </summary>
        /// <param name="sampleData">Sample of data, no sorting is assumed.</param>
        /// <returns>An estimate of the bandwidth parameter.</returns>
        /// <remarks>
        /// This method is based on the practical estimation of the bandwidth as
        /// described here: http://en.wikipedia.org/wiki/Kernel_density_estimation
        /// </remarks>
        public double BandwidthRule(IList<double> sampleData)
        {
            double sigma = Statistics.StandardDeviation(sampleData);
            double factor = Math.Pow(4.0d / (3.0d * sampleData.Count), 1.0d / 5.0d);
            return EnsurePositiveBandwidth(sigma, factor, sampleData);
        }

        /// <summary>
        /// Gets the default estimate of the bandwidth parameter.
        /// </summary>
        /// <param name="sample">Sample of data, no sorting is assumed.</param>
        /// <param name="w">A list of weights.</param>
        public double BandwidthRule(IList<double> sample, IList<double>? w = null)
        {
            w ??= Enumerable.Repeat(1.0, sample.Count).ToArray();
            double m = w.Zip(sample, (wi, xi) => wi * xi).Sum() / w.Sum();
            double sd = Math.Sqrt(w.Zip(sample, (wi, xi) => wi * (xi - m) * (xi - m)).Sum() / w.Sum());
            double factor = Math.Pow(4.0 / (3.0 * sample.Count), 0.2);
            return EnsurePositiveBandwidth(sd, factor, sample);
        }

        /// <summary>
        /// The relative bandwidth assigned to a zero-dispersion (constant) sample, applied to the
        /// constant's magnitude so the density represents a near-point mass.
        /// </summary>
        public const double DegenerateRelativeBandwidth = 1E-9;

        /// <summary>
        /// The absolute bandwidth assigned when a zero-dispersion sample supplies no usable
        /// magnitude, or its relative automatic bandwidth would be subnormal.
        /// </summary>
        public const double DegenerateAbsoluteBandwidth = 1E-9;

        /// <summary>
        /// The smallest positive normal IEEE 754 double, used only to floor automatically
        /// derived bandwidths before reciprocal evaluation can overflow.
        /// </summary>
        private const double SmallestNormalBandwidth = 2.2250738585072014E-308;

        /// <summary>
        /// Produces a finite, strictly positive automatic bandwidth when the sample dispersion is zero or non-finite.
        /// </summary>
        /// <param name="dispersion">The sample dispersion used by the bandwidth rule.</param>
        /// <param name="factor">The sample-size factor used by the bandwidth rule.</param>
        /// <param name="sample">The finite, nonempty sample used to obtain a fallback scale.</param>
        /// <returns>A finite, strictly positive bandwidth.</returns>
        /// <remarks>
        /// A constant sample (including a single observation, whose sample dispersion is undefined)
        /// supports no spread estimate, so the density must not invent one from the constant's
        /// magnitude: the bandwidth is the magnitude times <see cref="DegenerateRelativeBandwidth"/>,
        /// a near-point mass at the observed value, falling back to
        /// <see cref="DegenerateAbsoluteBandwidth"/> when the constant is zero or the derived
        /// relative bandwidth is subnormal or non-finite. A non-finite dispersion on a genuinely
        /// spread sample arises only from variance overflow; the largest absolute observation then
        /// supplies the scale for the standard bandwidth rule, with guards against overflow and
        /// underflow.
        /// </remarks>
        private static double EnsurePositiveBandwidth(double dispersion, double factor, IList<double> sample)
        {
            if (!Tools.IsFinite(dispersion) || dispersion <= 0d)
            {
                bool constant = true;
                for (int i = 1; i < sample.Count; i++)
                {
                    if (sample[i] != sample[0])
                    {
                        constant = false;
                        break;
                    }
                }

                if (constant)
                {
                    double magnitude = Math.Abs(sample[0]);
                    double degenerate = magnitude * DegenerateRelativeBandwidth;
                    return degenerate >= SmallestNormalBandwidth && Tools.IsFinite(degenerate)
                        ? degenerate
                        : DegenerateAbsoluteBandwidth;
                }
            }

            double scale = dispersion;
            if (!Tools.IsFinite(scale))
            {
                scale = 0d;
                for (int i = 0; i < sample.Count; i++)
                {
                    scale = Math.Max(scale, Math.Abs(sample[i]));
                }

                if (scale <= 0d)
                {
                    scale = 1d;
                }
            }

            if (factor > 1d && scale > double.MaxValue / factor)
            {
                return double.MaxValue;
            }

            double bandwidth = scale * factor;
            return bandwidth > 0d && Tools.IsFinite(bandwidth) ? bandwidth : double.Epsilon;
        }


        /// <inheritdoc/>
        public IUnivariateDistribution Bootstrap(ParameterEstimationMethod estimationMethod, int sampleSize, int seed = -1)
        {
            var sample = GenerateRandomValues(sampleSize, seed);
            return new KernelDensity(sample, KernelDistribution);
        }

        /// <inheritdoc/>
        public override void SetParameters(IList<double> parameters)
        {
            throw new NotImplementedException();
        }

        /// <inheritdoc/>
        public override ArgumentOutOfRangeException? ValidateParameters(IList<double> parameters, bool throwException)
        {
            return null;
        }

        /// <summary>
        /// Validates a bandwidth parameter.
        /// </summary>
        /// <param name="value">The bandwidth to validate.</param>
        /// <param name="throwException">Whether to throw the validation error immediately.</param>
        /// <returns>An error for an invalid bandwidth; otherwise, <see langword="null"/>.</returns>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="value"/> is invalid and <paramref name="throwException"/> is <see langword="true"/>.</exception>
        private ArgumentOutOfRangeException? ValidateParameters(double value, bool throwException)
        {
            if (double.IsNaN(value) || double.IsInfinity(value) || value <= 0d)
            {
                if (throwException)
                    throw new ArgumentOutOfRangeException(nameof(Bandwidth), "The bandwidth must be a positive number!");
                return new ArgumentOutOfRangeException(nameof(Bandwidth), "The bandwidth must be a positive number!");
            }
            return null;
        }

        /// <summary>
        /// Set the sample data for the distribution.
        /// </summary>
        /// <param name="sampleData">Sample of data, no sorting is assumed.</param>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="sampleData"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when the sample is empty or contains a non-finite value.</exception>
        public void SetSampleData(IList<double> sampleData)
        {
            ValidateSampleData(sampleData);
            _sampleData = sampleData.ToArray();
            _weights = null;
            _sumW = 1d;
            ComputeMoments(_sampleData);
            _cdfCreated = false;
        }

        /// <summary>
        /// Set the sample data with associated weights.
        /// </summary>
        /// <param name="sampleData">Sample of data, no sorting is assumed.</param>
        /// <param name="weights">Weights associated with each data point.</param>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="sampleData"/> or <paramref name="weights"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when the sample and weights are empty, mismatched, non-finite, negative, or have no positive total weight.</exception>
        public void SetSampleData(IList<double> sampleData, IList<double> weights)
        {
            ValidateSampleData(sampleData);
            _sampleData = sampleData.ToArray();
            if (weights == null) throw new ArgumentNullException(nameof(weights));
            if (weights.Count != sampleData.Count)
                throw new ArgumentException("The weight count must match the sample count.", nameof(weights));
            for (int i = 0; i < weights.Count; i++)
            {
                if (!Tools.IsFinite(weights[i]) || weights[i] < 0d)
                    throw new ArgumentException("Weights must be finite and non-negative.", nameof(weights));
            }

            _weights = weights.ToArray();
            _sumW = _weights.Sum();
            if (!Tools.IsFinite(_sumW) || _sumW <= 0d)
                throw new ArgumentException("The total weight must be finite and positive.", nameof(weights));

            ComputeMoments(_sampleData, _weights);
            _cdfCreated = false;
        }


        /// <summary>
        /// Validates sample data before it is stored by the distribution.
        /// </summary>
        /// <param name="sampleData">The sample values.</param>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="sampleData"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when the sample is empty or contains a non-finite value.</exception>
        private static void ValidateSampleData(IList<double> sampleData)
        {
            if (sampleData == null) throw new ArgumentNullException(nameof(sampleData));
            if (sampleData.Count == 0)
                throw new ArgumentException("The sample must contain at least one value.", nameof(sampleData));
            for (int i = 0; i < sampleData.Count; i++)
            {
                if (!Tools.IsFinite(sampleData[i]))
                    throw new ArgumentException("Sample values must be finite.", nameof(sampleData));
            }

        }

        /// <inheritdoc/>
        /// <remarks>
        /// The kernel contributions are accumulated over a fixed number of chunks and merged serially in
        /// chunk order, so the density is bit-reproducible run to run. A scheduler-dependent reduction
        /// would let the last bits of the density (and with them <see cref="Mode"/> and the cached
        /// interpolated CDF) vary between otherwise identical runs.
        /// </remarks>
        public override double PDF(double x)
        {
            int n = SampleSize;
            int chunks = Math.Min(ReductionChunks, n);
            var chunkSums = new double[chunks];

            if (_weights == null)
            {
                Parallel.For(0, chunks, c =>
                {
                    double subtotal = 0d;
                    int start = (int)((long)c * n / chunks);
                    int end = (int)((long)(c + 1) * n / chunks);
                    for (int i = start; i < end; i++)
                        subtotal += _kernel.Function((x - _sampleData[i]) / Bandwidth);
                    chunkSums[c] = subtotal;
                });

                double total = 0d;
                for (int c = 0; c < chunks; c++) total += chunkSums[c];
                return total / (SampleSize * Bandwidth);
            }
            else
            {
                var weights = _weights;
                Parallel.For(0, chunks, c =>
                {
                    double subtotal = 0d;
                    int start = (int)((long)c * n / chunks);
                    int end = (int)((long)(c + 1) * n / chunks);
                    for (int i = start; i < end; i++)
                        subtotal += weights[i] * _kernel.Function((x - _sampleData[i]) / Bandwidth);
                    chunkSums[c] = subtotal;
                });

                double total = 0d;
                for (int c = 0; c < chunks; c++) total += chunkSums[c];
                return total / (_sumW * Bandwidth);
            }
        }

        /// <inheritdoc/>
        public override double CDF(double x)
        {
            if (x < Minimum) return 0.0;
            if (x > Maximum) return 1.0;
            if (Minimum == Maximum) return double.NaN;
            if (!_cdfCreated) CreateCDF();
            return opd.GetYFromX(x, XTransform, ProbabilityTransform);
        }

        /// <inheritdoc/>
        public override double InverseCDF(double probability)
        {
            // Validate probability
            if (probability < 0.0d || probability > 1.0d)
                throw new ArgumentOutOfRangeException("probability", "Probability must be between 0 and 1.");
            if (probability == 0.0) return Minimum;
            if (probability == 1.0) return Maximum;
            if (Minimum == Maximum) return double.NaN;
            if (!_cdfCreated) CreateCDF();
            return opd.GetXFromY(probability, XTransform, ProbabilityTransform);
        }

        /// <inheritdoc/>
        public override UnivariateDistributionBase Clone()
        {
            if (_weights == null)
            {
                return new KernelDensity(SampleData, KernelDistribution, Bandwidth)
                {
                    XTransform = XTransform,
                    ProbabilityTransform = ProbabilityTransform,
                    BoundedByData = BoundedByData
                };
            }
            else
            {
                return new KernelDensity(SampleData, _weights, KernelDistribution, Bandwidth)
                {
                    XTransform = XTransform,
                    ProbabilityTransform = ProbabilityTransform,
                    BoundedByData = BoundedByData
                };
            }
        }

        /// <summary>
        /// Serializes the sample data, kernel type, bandwidth, optional sample weights,
        /// interpolation transforms, and bounded-data setting using invariant numeric formatting.
        /// </summary>
        /// <returns>An XElement representation of the kernel density.</returns>
        public override XElement ToXElement()
        {
            var result = new XElement("Distribution");
            result.SetAttributeValue(nameof(Type), Type.ToString());
            result.SetAttributeValue(nameof(KernelDistribution), KernelDistribution.ToString());
            result.SetAttributeValue(nameof(Bandwidth), Bandwidth.ToString("G17", CultureInfo.InvariantCulture));
            result.SetAttributeValue(nameof(XTransform), XTransform.ToString());
            result.SetAttributeValue(nameof(ProbabilityTransform), ProbabilityTransform.ToString());
            result.SetAttributeValue(nameof(BoundedByData), BoundedByData.ToString());

            var samples = new string[SampleData.Count];
            for (int i = 0; i < SampleData.Count; i++)
                samples[i] = SampleData[i].ToString("G17", CultureInfo.InvariantCulture);
            result.SetAttributeValue(nameof(SampleData), string.Join("|", samples));

            if (_weights != null)
            {
                var weights = new string[_weights.Length];
                for (int i = 0; i < _weights.Length; i++)
                    weights[i] = _weights[i].ToString("G17", CultureInfo.InvariantCulture);
                result.SetAttributeValue("Weights", string.Join("|", weights));
            }
            return result;
        }

        /// <summary>
        /// Deserializes a kernel density from an XElement produced by <see cref="ToXElement"/>.
        /// </summary>
        /// <param name="xElement">The XElement to deserialize.</param>
        /// <returns>A new <see cref="KernelDensity"/>.</returns>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="xElement"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when serialized sample data or configuration is missing or invalid.</exception>
        public static KernelDensity FromXElement(XElement xElement)
        {
            if (xElement == null) throw new ArgumentNullException(nameof(xElement));
            string? sampleText = xElement.Attribute(nameof(SampleData))?.Value;
            if (string.IsNullOrWhiteSpace(sampleText))
                throw new ArgumentException("The serialized kernel density is missing its sample data.", nameof(xElement));

            string[] tokens = sampleText!.Split('|');
            var samples = new double[tokens.Length];
            for (int i = 0; i < tokens.Length; i++)
            {
                if (!double.TryParse(tokens[i], NumberStyles.Any, CultureInfo.InvariantCulture, out samples[i])
                    || !Tools.IsFinite(samples[i]))
                    throw new ArgumentException("The serialized kernel density contains an invalid sample value.", nameof(xElement));
            }

            var kernelAttribute = xElement.Attribute(nameof(KernelDistribution));
            if (kernelAttribute == null
                || !Enum.TryParse(kernelAttribute.Value, out KernelType kernel)
                || !Enum.IsDefined(typeof(KernelType), kernel))
                throw new ArgumentException("The serialized kernel density has an invalid kernel type.", nameof(xElement));

            if (!double.TryParse(xElement.Attribute(nameof(Bandwidth))?.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out double bandwidth)
                || !Tools.IsFinite(bandwidth)
                || bandwidth <= 0d)
                throw new ArgumentException("The serialized kernel density has an invalid bandwidth.", nameof(xElement));

            KernelDensity distribution;
            string? weightsText = xElement.Attribute("Weights")?.Value;
            if (weightsText != null)
            {
                string[] weightTokens = weightsText.Split('|');
                if (weightTokens.Length != samples.Length)
                    throw new ArgumentException("The serialized kernel density's weight count does not match its sample count.", nameof(xElement));
                var weights = new double[weightTokens.Length];
                for (int i = 0; i < weightTokens.Length; i++)
                {
                    if (!double.TryParse(weightTokens[i], NumberStyles.Any, CultureInfo.InvariantCulture, out weights[i])
                        || !Tools.IsFinite(weights[i]))
                        throw new ArgumentException("The serialized kernel density contains an invalid weight.", nameof(xElement));
                }
                distribution = new KernelDensity(samples, weights, kernel, bandwidth);
            }
            else
            {
                distribution = new KernelDensity(samples, kernel, bandwidth);
            }

            var xTransformAttribute = xElement.Attribute(nameof(XTransform));
            if (xTransformAttribute != null)
            {
                if (!Enum.TryParse(xTransformAttribute.Value, out Transform xTransform)
                    || !Enum.IsDefined(typeof(Transform), xTransform))
                    throw new ArgumentException("The serialized kernel density has an invalid X transform.", nameof(xElement));
                distribution.XTransform = xTransform;
            }

            var probabilityTransformAttribute = xElement.Attribute(nameof(ProbabilityTransform));
            if (probabilityTransformAttribute != null)
            {
                if (!Enum.TryParse(probabilityTransformAttribute.Value, out Transform probabilityTransform)
                    || !Enum.IsDefined(typeof(Transform), probabilityTransform))
                    throw new ArgumentException("The serialized kernel density has an invalid probability transform.", nameof(xElement));
                distribution.ProbabilityTransform = probabilityTransform;
            }

            var boundedAttribute = xElement.Attribute(nameof(BoundedByData));
            if (boundedAttribute != null)
            {
                if (!bool.TryParse(boundedAttribute.Value, out bool bounded))
                    throw new ArgumentException("The serialized kernel density has an invalid bounded-data flag.", nameof(xElement));
                distribution.BoundedByData = bounded;
            }
            return distribution;
        }
        /// <summary>
        /// Create the empirical CDF.
        /// </summary>
        private void CreateCDF()
        {

            // Create wide bins
            int n = 1000; 
            var bins = Stratify.XValues(new StratificationOptions(Minimum, Maximum, n));
            var xValues = new double[n];
            var pValues = new double[n];

            // Create empirical cdf
            xValues[0] = bins[0].Midpoint;
            pValues[0] = PDF(xValues[0]) * bins[0].Weight;
            for (int i = 1; i < n; i++)
            {
                xValues[i] = bins[i].Midpoint;
                pValues[i] = pValues[i - 1] + PDF(xValues[i]) * bins[i].Weight;
            }

            // Normalize the cdf to sum to 1
            for (int i = 0; i < n; i++)
            {
                pValues[i] /= pValues.Last();
            }

            opd = new OrderedPairedData(xValues, pValues, true, SortOrder.Ascending, true, SortOrder.Ascending);
            _cdfCreated = true;
        }

    }
}
