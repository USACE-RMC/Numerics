using System;
using System.Collections.Generic;
using System.Globalization;
using System.Reflection;
using System.Xml.Linq;
using Numerics.Mathematics;
using Numerics.Mathematics.Integration;
using Numerics.Mathematics.Optimization;

namespace Numerics.Distributions
{
    /// <summary>
    /// The Pert percentile distribution.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </para>
    /// <para>
    /// <b> Description: </b>
    /// </para>
    /// <para>
    ///     In probability and statistics, the PERT distribution is a family of continuous probability distributions
    ///     defined by the minimum (a), most likely (c) and maximum (b) values that a variable can take.
    ///     It is a transformation of the four-parameter Beta distribution.
    /// </para>
    /// <para>
    ///     This version of the PERT is parameterized using the 5th, 50th, and 95th percentiles.
    /// </para>
    /// <para>
    ///     <see cref="MinAllowableValue"/> and <see cref="MaxAllowableValue"/> censor the PERT: values below the minimum
    ///     allowable value are set to it, and values above the maximum allowable value are set to it, so the bounds carry
    ///     point masses equal to the PERT probability beyond them. The quantile function, the CDF, the density on the
    ///     interval between the bounds, and the moments all describe this censored variable, and the percentiles
    ///     inside the bounds are unchanged.
    /// </para>
    /// <para>
    /// <b> References: </b>
    /// </para>
    /// <para>
    /// <see href = "https://en.wikipedia.org/wiki/PERT_distribution" />
    /// </para>
    /// </remarks>
    [Serializable]
    public class PertPercentile : UnivariateDistributionBase
    {

        /// <summary>
        /// Constructs a PERT distribution with 5th = 0.05, 50th = 0.5, and 95th = 0.95.
        /// </summary>
        public PertPercentile()
        {
            SetParameters(0.05d, 0.5d, 0.95d);
        }

        /// <summary>
        /// Constructs a PERT distribution with specified 5th, 50th, and 95th percentiles.
        /// </summary>
        /// <param name="fifth">The 5th percentile value of the distribution.</param>
        /// <param name="fiftieth">The 50th percentile value of the distribution.</param>
        /// <param name="ninetyFifth">The 95th percentile value of the distribution.</param>
        public PertPercentile(double fifth, double fiftieth, double ninetyFifth)
        {
            SetParameters(fifth, fiftieth, ninetyFifth);
        }

        /// <summary>
        /// Whether <see cref="_beta"/> holds the solution for the current percentiles. It is volatile and is set after the
        /// solution is stored, so a thread that reads true also reads the solution.
        /// </summary>
        private volatile bool _parametersSolved = false;
        private GeneralizedBeta _beta = new GeneralizedBeta();
        private double _5th;
        private double _50th;
        private double _95th;

        /// <summary>
        /// Gets and sets the 5th percentile.
        /// </summary>
        public double Percentile5th
        {
            get { return _5th; }
            set
            {
                if (_5th != value)
                {
                    _5th = value;
                    // validate parameters
                    _parametersValid = ValidateParameters(_5th, _50th, _95th, false) is null;
                    _parametersSolved = false;
                }
            }
        }

        /// <summary>
        /// Gets and sets the 50th percentile.
        /// </summary>
        public double Percentile50th
        {
            get { return _50th; }
            set
            {
                if (_50th != value)
                {
                    _50th = value;
                    // validate parameters
                    _parametersValid = ValidateParameters(_5th, _50th, _95th, false) is null;
                    _parametersSolved = false;
                }
            }
        }

        /// <summary>
        /// Gets and sets the 95th percentile.
        /// </summary>
        public double Percentile95th
        {
            get { return _95th; }
            set
            {
                if (_95th != value)
                {
                    _95th = value;
                    // validate parameters
                    _parametersValid = ValidateParameters(_5th, _50th, _95th, false) is null;
                    _parametersSolved = false;
                }
            }
        }

        /// <summary>
        /// The minimum allowable value that can be sampled. Default = negative infinity.
        /// </summary>
        /// <remarks>
        /// Values of the PERT below this bound are censored to it, so the bound carries a point mass equal to the PERT
        /// CDF at the bound. A finite value is written to and read from the XML representation.
        /// </remarks>
        public double MinAllowableValue { get; set; } = double.NegativeInfinity;

        /// <summary>
        /// The maximum allowable value that can be sampled. Default = positive infinity.
        /// </summary>
        /// <remarks>
        /// Values of the PERT above this bound are censored to it, so the bound carries a point mass equal to the PERT
        /// exceedance probability at the bound. A finite value is written to and read from the XML representation.
        /// </remarks>
        public double MaxAllowableValue { get; set; } = double.PositiveInfinity;


        /// <inheritdoc/>
        public override int NumberOfParameters
        {
            get { return 3; }
        }

        /// <inheritdoc/>
        public override UnivariateDistributionType Type
        {
            get { return UnivariateDistributionType.PertPercentile; }
        }

        /// <inheritdoc/>
        public override string DisplayName
        {
            get { return "PERT-Percentile"; }
        }

        /// <inheritdoc/>
        public override string ShortDisplayName
        {
            get { return "PERT-%"; }
        }

        /// <inheritdoc/>
        public override string[,] ParametersToString
        {
            get
            {
                var parmString = new string[3, 2];
                parmString[0, 0] = "5%";
                parmString[1, 0] = "50%";
                parmString[2, 0] = "95%";
                parmString[0, 1] = Percentile5th.ToString();
                parmString[1, 1] = Percentile50th.ToString();
                parmString[2, 1] = Percentile95th.ToString();
                return parmString;
            }
        }

        /// <inheritdoc/>
        public override string[] ParameterNamesShortForm
        {
            get { return ["5%", "50%", "95%"]; }
        }

        /// <inheritdoc/>
        public override string[] GetParameterPropertyNames
        {
            get { return [nameof(Percentile5th), nameof(Percentile50th), nameof(Percentile95th)]; }
        }

        /// <inheritdoc/>
        public override double[] GetParameters
        {
            get { return [Percentile5th, Percentile50th, Percentile95th]; }
        }

        /// <inheritdoc/>
        /// <remarks>
        /// When an allowable bound lies inside the PERT support, this is the mean of the censored variable, including the
        /// point masses at the bounds.
        /// </remarks>
        public override double Mean
        {
            get 
            {
                if (_parametersSolved == false) SolveParameters();
                if (_beta.Min.AlmostEquals(_beta.Max)) return _beta.Min;
                if (BoundsCensor()) return CensoredMoments()[0];
                return _beta.Mean < MinAllowableValue ? MinAllowableValue : _beta.Mean > MaxAllowableValue ? MaxAllowableValue : _beta.Mean;  
            }
        }

        /// <inheritdoc/>
        /// <remarks>
        /// Censoring is monotone, so the median is the PERT median clamped to the allowable bounds.
        /// </remarks>
        public override double Median
        {
            get 
            {
                if (_parametersSolved == false) SolveParameters();
                if (_beta.Min.AlmostEquals(_beta.Max)) return _beta.Min;
                return _beta.Median < MinAllowableValue ? MinAllowableValue : _beta.Median > MaxAllowableValue ? MaxAllowableValue : _beta.Median; 
            }
        }

        /// <inheritdoc/>
        /// <remarks>
        /// The mode of the PERT density, clamped to the allowable bounds. The point masses at censoring bounds are not
        /// compared against the density.
        /// </remarks>
        public override double Mode
        {
            get 
            {
                if (_parametersSolved == false) SolveParameters();
                if (_beta.Min.AlmostEquals(_beta.Max)) return _beta.Min;
                return _beta.Mode < MinAllowableValue ? MinAllowableValue : _beta.Mode > MaxAllowableValue ? MaxAllowableValue : _beta.Mode; 
            }
        }

        /// <inheritdoc/>
        /// <remarks>
        /// When an allowable bound lies inside the PERT support, this is the moment of the censored variable, including
        /// the point masses at the bounds.
        /// </remarks>
        public override double StandardDeviation
        {
            get
            {
                if (_parametersSolved == false) SolveParameters();
                if (BoundsCensor()) return CensoredMoments()[1];
                return _beta.StandardDeviation;
            }
        }

        /// <inheritdoc/>
        /// <remarks>
        /// When an allowable bound lies inside the PERT support, this is the moment of the censored variable, including
        /// the point masses at the bounds.
        /// </remarks>
        public override double Skewness
        {
            get
            {
                if (_parametersSolved == false) SolveParameters();
                if (BoundsCensor()) return CensoredMoments()[2];
                return _beta.Skewness;
            }
        }

        /// <inheritdoc/>
        /// <remarks>
        /// When an allowable bound lies inside the PERT support, this is the moment of the censored variable, including
        /// the point masses at the bounds.
        /// </remarks>
        public override double Kurtosis
        {
            get
            {
                if (_parametersSolved == false) SolveParameters();
                if (BoundsCensor()) return CensoredMoments()[3];
                return _beta.Kurtosis;
            }
        }

        /// <inheritdoc/>
        public override double Minimum
        {
            get
            {
                if (_parametersSolved == false) SolveParameters();
                return Math.Max(_beta.Minimum, MinAllowableValue);
            }
        }

        /// <inheritdoc/>
        public override double Maximum
        {
            get
            {
                if (_parametersSolved == false) SolveParameters();
                return Math.Min(_beta.Maximum, MaxAllowableValue);
            }
        }

        /// <inheritdoc/>
        public override double[] MinimumOfParameters
        {
            get { return [double.NegativeInfinity, Percentile5th, Percentile50th]; }
        }

        /// <inheritdoc/>
        public override double[] MaximumOfParameters
        {
            get { return [Percentile50th, Percentile95th, double.PositiveInfinity]; }
        }

        /// <summary>
        /// Set the distribution parameters.
        /// </summary>
        /// <param name="fifth">The 5th percentile value of the distribution.</param>
        /// <param name="fiftieth">The 50th percentile value of the distribution.</param>
        /// <param name="ninetyFifth">The 95th percentile value of the distribution.</param>
        public void SetParameters(double fifth, double fiftieth, double ninetyFifth)
        {
            Percentile5th = fifth;
            Percentile50th = fiftieth;
            Percentile95th = ninetyFifth;
        }

        /// <inheritdoc/>
        public override void SetParameters(IList<double> parameters)
        {
            SetParameters(parameters[0], parameters[1], parameters[2]);
        }

        /// <summary>
        /// Validate the parameters.
        /// </summary>
        /// <param name="fifth">The 5th percentile value of the distribution.</param>
        /// <param name="fiftieth">The 50th percentile value of the distribution.</param>
        /// <param name="ninetyFifth">The 95th percentile value of the distribution.</param>
        /// <param name="throwException">Determines whether to throw an exception or not.</param>
        private ArgumentOutOfRangeException? ValidateParameters(double fifth, double fiftieth, double ninetyFifth, bool throwException)
        {
            if (double.IsNaN(fifth) || double.IsInfinity(fifth) ||
                double.IsNaN(ninetyFifth) || double.IsInfinity(ninetyFifth) || fifth > ninetyFifth)
            {
                if (throwException) throw new ArgumentOutOfRangeException(nameof(Percentile5th), "The 5% cannot be greater than the 95%.");
                return new ArgumentOutOfRangeException(nameof(Percentile5th), "The 5% cannot be greater than the 95%.");
            }
            else if (double.IsNaN(fiftieth) || double.IsInfinity(fiftieth) || fiftieth < fifth || fiftieth > ninetyFifth)
            {
                if (throwException) throw new ArgumentOutOfRangeException(nameof(Percentile50th), "The 50% must be between the 5% and 95%.");
                return new ArgumentOutOfRangeException(nameof(Percentile50th), "The 50% must be between the 5% and 95%.");
            }
            return null;
        }

        /// <inheritdoc/>
        public override ArgumentOutOfRangeException? ValidateParameters(IList<double> parameters, bool throwException)
        {
            return ValidateParameters(parameters[0], parameters[1], parameters[2], throwException);
        }


        /// <summary>
        /// Solve the PERT parameters (min, mode, max) given the percentiles.
        /// </summary>
        /// <remarks>
        /// The solution is stored once, when it is complete. Several threads may therefore evaluate a distribution whose
        /// percentiles are set but not yet solved: each solves for the same values. Setting a percentile while another
        /// thread evaluates the distribution is not supported.
        /// </remarks>
        public void SolveParameters()
        {
            if (_parametersValid == false) return;
            if (_parametersSolved == true) return;

            double fifth = Percentile5th;
            double fiftieth = Percentile50th;
            double ninetyFifth = Percentile95th;

            if (fifth == fiftieth && fiftieth == ninetyFifth)
            {
                _beta = GeneralizedBeta.PERT(fifth, fiftieth, ninetyFifth);
                _parametersSolved = true;
                return;
            }

            GeneralizedBeta start = GeneralizedBeta.PERT(fifth, fiftieth, ninetyFifth);
            // Set wide bounds
            double min = fifth - (ninetyFifth - fifth) * 2;
            double max = ninetyFifth + (ninetyFifth - fifth) * 2;
            var Initials = new double[] { start.Min, start.Mode, start.Max };
            var Lowers = new double[] { min, min, min };
            var Uppers = new double[] { max, max, max };

            // Objective function is the sum of squared errors
            double sse(double[] x)
            {
                var dist = new Pert();
                try
                {
                    dist = new Pert(x[0], x[1], x[2]);
                    if (dist.ParametersValid == false) return double.MaxValue;

                    double SSE = 0d;
                    SSE += Math.Pow(fifth - dist.InverseCDF(0.05), 2d);
                    SSE += Math.Pow(fiftieth - dist.InverseCDF(0.5), 2d);
                    SSE += Math.Pow(ninetyFifth - dist.InverseCDF(0.95), 2d);
                    return SSE;
                }
                catch
                {
                    return double.MaxValue;
                }

            }

            var solver = new NelderMead(sse, 3, Initials, Lowers, Uppers);
            solver.MaxFunctionEvaluations = 200;
            solver.RelativeTolerance = 1E-8;
            solver.AbsoluteTolerance = 1E-8;
            solver.ComputeHessian = false;
            solver.ReportFailure = false;
            solver.Minimize();
            var solution = solver.BestParameterSet.Values;
            _beta = GeneralizedBeta.PERT(solution[0], solution[1], solution[2]);
            _parametersSolved = true;
        }

        /// <inheritdoc/>
        /// <remarks>
        /// Below <see cref="MinAllowableValue"/> and above <see cref="MaxAllowableValue"/> the density is zero. The point
        /// masses that censoring places on the bounds are not represented by the density.
        /// </remarks>
        public override double PDF(double x)
        {
            if (_parametersValid == false) ValidateParameters(Percentile5th, Percentile50th, Percentile95th, true);
            if (_parametersSolved == false) SolveParameters();
            // These checks are done specifically for an application where a 
            // user inputs min = max = mode
            if (_beta.Min.AlmostEquals(_beta.Max) && _beta.Min.AlmostEquals(_beta.Mode)) return 0.0d;
            if (double.IsNaN(_beta.Mode)) return 0.0d;
            //
            if (x < MinAllowableValue || x > MaxAllowableValue) return 0.0d;
            return _beta.PDF(x);
        }

        /// <inheritdoc/>
        /// <remarks>
        /// The CDF of the censored variable: zero below <see cref="MinAllowableValue"/>, the PERT CDF between the bounds,
        /// and one at and above <see cref="MaxAllowableValue"/>.
        /// </remarks>
        public override double CDF(double x)
        {
            if (_parametersValid == false) ValidateParameters(Percentile5th, Percentile50th, Percentile95th, true);
            if (_parametersSolved == false) SolveParameters();
            // These checks are done specifically for an application where a 
            // user inputs min = max = mode
            if (_beta.Min.AlmostEquals(_beta.Max) && _beta.Min.AlmostEquals(_beta.Mode)) return 1d;
            if (double.IsNaN(_beta.Mode)) return 1d;
            //
            if (x < MinAllowableValue) return 0d;
            if (x >= MaxAllowableValue) return 1d;
            return _beta.CDF(x);
        }

        /// <inheritdoc/>
        public override double InverseCDF(double probability)
        {
            // Validate parameters
            if (_parametersValid == false) ValidateParameters(Percentile5th, Percentile50th, Percentile95th, true);
            if (_parametersSolved == false) SolveParameters();
            //
            var x = _beta.Min;
            if (x < MinAllowableValue) x = MinAllowableValue;
            if (x > MaxAllowableValue) x = MaxAllowableValue;
            // These checks are done specifically for an application where a 
            // user inputs min = max = mode
            if (_beta.Min.AlmostEquals(_beta.Max) && _beta.Min.AlmostEquals(_beta.Mode)) return x;
            if (double.IsNaN(_beta.Mode)) return x;
            //
            try
            {
                x = _beta.InverseCDF(probability);
            }
            catch (ArithmeticException)
            {
                return x;
            } 
            //
            if (x < MinAllowableValue) x = MinAllowableValue;
            if (x > MaxAllowableValue) x = MaxAllowableValue;
            return x;
        }

        /// <summary>
        /// Determines whether an allowable bound lies strictly inside the solved PERT support, so that censoring moves
        /// probability onto the bound.
        /// </summary>
        /// <returns>True when at least one bound censors part of the PERT support.</returns>
        private bool BoundsCensor()
        {
            return MinAllowableValue > _beta.Min || MaxAllowableValue < _beta.Max;
        }

        /// <summary>
        /// Computes the mean, standard deviation, skewness and kurtosis of the censored variable.
        /// </summary>
        /// <returns>The mean, standard deviation, skewness and kurtosis.</returns>
        /// <remarks>
        /// The moments combine the point masses F(L) at the lower bound L and 1 - F(U) at the upper bound U with the
        /// PERT density integrated over the uncensored interval by <see cref="AdaptiveGaussKronrod"/> at relative and
        /// absolute tolerances of 1E-12 and 1E-15. The central moments are taken about the censored mean.
        /// </remarks>
        private double[] CensoredMoments()
        {
            double lower = Math.Max(_beta.Min, MinAllowableValue);
            double upper = Math.Min(_beta.Max, MaxAllowableValue);
            double lowerMass = MinAllowableValue > _beta.Min ? _beta.CDF(MinAllowableValue) : 0d;
            double upperMass = MaxAllowableValue < _beta.Max ? _beta.CCDF(MaxAllowableValue) : 0d;
            double Expectation(Func<double, double> h)
            {
                double result = lowerMass * h(lower) + upperMass * h(upper);
                if (upper > lower)
                {
                    var agk = new AdaptiveGaussKronrod(x => h(x) * _beta.PDF(x), lower, upper)
                    {
                        RelativeTolerance = 1E-12,
                        AbsoluteTolerance = 1E-15,
                        ReportFailure = false
                    };
                    agk.Integrate();
                    result += agk.Status != IntegrationStatus.Failure ? agk.Result : double.NaN;
                }
                return result;
            }
            double mean = Expectation(x => x);
            double sd = Math.Sqrt(Expectation(x => (x - mean) * (x - mean)));
            if (!(sd > 0d)) return [mean, 0d, double.NaN, double.NaN];
            double skew = Expectation(x => Math.Pow((x - mean) / sd, 3d));
            double kurt = Expectation(x => Math.Pow((x - mean) / sd, 4d));
            return [mean, sd, skew, kurt];
        }

        /// <inheritdoc/>
        public override UnivariateDistributionBase Clone()
        {
            return new PertPercentile(Percentile5th, Percentile50th, Percentile95th) { MinAllowableValue = MinAllowableValue,
                MaxAllowableValue = MaxAllowableValue,
                _parametersSolved = _parametersSolved,
                _parametersValid = _parametersValid,
                _beta = (GeneralizedBeta)_beta.Clone()};
        }

        /// <summary>
        /// Return the Pert-Percentile as a Pert distribution.
        /// </summary>
        /// <returns>The PERT distribution with the solved min, mode and max. When the 5th and 95th percentiles are equal,
        /// this is the fixed-value PERT whose min, mode and max all equal that percentile.</returns>
        public Pert ToPert()
        {
            if (_parametersSolved == false) SolveParameters();
            if (_parametersValid && Percentile5th == Percentile95th) return new Pert(Percentile5th, Percentile5th, Percentile5th);
            return new Pert(_beta.Min, _beta.Mode, _beta.Max);
        }

        /// <inheritdoc/>
        public override XElement ToXElement()
        {
            var result = new XElement("Distribution");
            result.SetAttributeValue(nameof(Type), Type.ToString());
            result.SetAttributeValue("ParametersSolved", _parametersSolved.ToString());
            // Parameters
            var parms = GetParameters;
            var parmStrings = new string[NumberOfParameters];
            for (int i = 0; i < NumberOfParameters; i++)
            {
                parmStrings[i] = parms[i].ToString("G17", CultureInfo.InvariantCulture);
            }
            result.SetAttributeValue("Parameters", String.Join("|", parmStrings));
            // Beta Distribution parameters
            parms = _beta.GetParameters;
            parmStrings = new string[_beta.NumberOfParameters];
            for (int i = 0; i < _beta.NumberOfParameters; i++)
            {
                parmStrings[i] = parms[i].ToString("G17", CultureInfo.InvariantCulture);
            }
            result.SetAttributeValue("BetaParameters", String.Join("|", parmStrings));
            // Censoring bounds, written only when finite
            if (Tools.IsFinite(MinAllowableValue))
                result.SetAttributeValue(nameof(MinAllowableValue), MinAllowableValue.ToString("G17", CultureInfo.InvariantCulture));
            if (Tools.IsFinite(MaxAllowableValue))
                result.SetAttributeValue(nameof(MaxAllowableValue), MaxAllowableValue.ToString("G17", CultureInfo.InvariantCulture));
            return result;
        }

        /// <summary>
        /// Reads an optional censoring bound attribute.
        /// </summary>
        /// <param name="xElement">The XElement to read.</param>
        /// <param name="name">The attribute name.</param>
        /// <param name="defaultValue">The value used when the attribute is absent or unreadable.</param>
        /// <returns>The bound.</returns>
        private static double ReadBound(XElement xElement, string name, double defaultValue)
        {
            var attribute = xElement.Attribute(name);
            if (attribute != null && double.TryParse(attribute.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out var value))
                return value;
            return defaultValue;
        }

        /// <summary>
        /// Create a Pert-Percentile distribution from XElement.
        /// </summary>
        /// <param name="xElement">The XElement to deserialize.</param>
        /// <returns>A new PERT-Percentile distribution, or null if the element cannot be read.</returns>
        public static PertPercentile? FromXElement(XElement xElement)
        {
            UnivariateDistributionType type = UnivariateDistributionType.Deterministic;
            var typeAttr = xElement.Attribute(nameof(UnivariateDistributionBase.Type));
            if (typeAttr != null)
            {
                Enum.TryParse(typeAttr.Value, out type);

            }
            if (type == UnivariateDistributionType.PertPercentile)
            {
                bool parametersSolved = false;
                var paramsSolvedAttr = xElement.Attribute("ParametersSolved");
                if (paramsSolvedAttr != null)
                {
                    bool.TryParse(paramsSolvedAttr.Value, out parametersSolved);
                }
                else
                {
                    // This was saved from Base method
                    var dist = new PertPercentile();
                    var names = dist.GetParameterPropertyNames;
                    var parms = dist.GetParameters;
                    var vals = new double[dist.NumberOfParameters];
                    for (int i = 0; i < dist.NumberOfParameters; i++)
                    {
                        var nameAttr = xElement.Attribute(names[i]);
                        if (nameAttr != null)
                        {
                            double.TryParse(nameAttr.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out vals[i]);
                        }
                    }
                    dist.SetParameters(vals);
                    return dist;

                }

                var beta = new GeneralizedBeta();
                var betaParamsAttr = xElement.Attribute("BetaParameters");
                if (betaParamsAttr != null)
                {
                    var vals = betaParamsAttr.Value.Split('|');
                    var parameters = new List<double>();
                    for (int i = 0; i < vals.Length; i++)
                    {
                        double.TryParse(vals[i], NumberStyles.Any, CultureInfo.InvariantCulture, out var parm);
                        parameters.Add(parm);
                    }
                    beta.SetParameters(parameters);
                }
                double _5th = 0, _50th = 0, _95th = 0;
                var paramsAttr = xElement.Attribute("Parameters");
                if (paramsAttr != null)
                {
                    var vals = paramsAttr.Value.Split('|');
                    double.TryParse(vals[0], NumberStyles.Any, CultureInfo.InvariantCulture, out _5th);
                    double.TryParse(vals[1], NumberStyles.Any, CultureInfo.InvariantCulture, out _50th);
                    double.TryParse(vals[2], NumberStyles.Any, CultureInfo.InvariantCulture, out _95th);
                }

                var pert = new PertPercentile()
                {
                    _parametersSolved = parametersSolved,
                    _beta = beta,
                    _5th = _5th,
                    _50th = _50th,
                    _95th = _95th };
                pert._parametersValid = pert.ValidateParameters(_5th, _50th, _95th, false) is null;
                pert.MinAllowableValue = ReadBound(xElement, nameof(MinAllowableValue), double.NegativeInfinity);
                pert.MaxAllowableValue = ReadBound(xElement, nameof(MaxAllowableValue), double.PositiveInfinity);

                return pert;
            }
            else
            {
                return null;
            }
        }

    }
}
