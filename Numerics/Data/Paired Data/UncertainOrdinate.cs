using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Serialization;
using System.Xml.Linq;
using Numerics.Distributions;
using Numerics.Utilities;

namespace Numerics.Data
{
    /// <summary>
    /// Class to store uncertain ordinate information where X is stored as a double precision number and Y is stored as a continuous distribution.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    /// <list type="bullet">
    /// <item><description>
    ///     Woodrow Fields, USACE Risk Management Center, woodrow.l.fields@usace.army.mil 
    /// </description></item>
    /// <item><description>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil 
    /// </description></item>
    /// </list>
    /// </para>
    /// </remarks>
    [Serializable]
    public struct UncertainOrdinate : IJsonOnDeserialized
    {

        #region Construction

        /// <summary>
        /// Constructs new uncertain ordinate.
        /// </summary>
        /// <param name="xValue">The x-value.</param>
        /// <param name="yValue">The y-value distribution.</param>
        public UncertainOrdinate(double xValue, UnivariateDistributionBase yValue)
        {
            X = xValue;
            Y = yValue;
            IsValid = true;
            if (double.IsInfinity(X) || double.IsNaN(X) || Y is null || Y.ParametersValid == false)
                IsValid = false;
        }

        /// <summary>
        /// Constructs new uncertain ordinate from XElement.
        /// </summary>
        /// <param name="xElement">The XElement to deserialize.</param>
        public UncertainOrdinate(XElement xElement)
        {
            double x = 0;
            UnivariateDistributionBase? dist = null;
            var xAttr = xElement.Attribute(nameof(X));
            if (xAttr != null) double.TryParse(xAttr.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out x);
            var distElement = xElement.Element("Distribution");
            if (distElement != null) { dist = UnivariateDistributionFactory.CreateDistribution(distElement); }
            //
            X = x;
            Y = dist;
            IsValid = true;
            if (double.IsInfinity(X) || double.IsNaN(X) || Y is null || Y.ParametersValid == false)
                IsValid = false;
        }

        /// <summary>
        /// Constructs new uncertain ordinate from XElement.
        /// </summary>
        /// <param name="xElement">The XElement to deserialize.</param>
        /// <param name="distributionType">The probability distribution type of Y.</param>
        public UncertainOrdinate(XElement xElement, UnivariateDistributionType distributionType)
        {
            double x = 0;
            var xAttr2 = xElement.Attribute(nameof(X));
            if (xAttr2 != null) double.TryParse(xAttr2.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out x);
            // backwards compatibility
            var dist = UnivariateDistributionFactory.CreateDistribution(distributionType);
            var props = dist.GetParameterPropertyNames;
            var paramVals = new double[(props.Count())];
            for (int i = 0; i < props.Count(); i++)
            {
                double p = 0;
                var paramAttr = xElement.Attribute(props[i]);
                if (paramAttr != null) double.TryParse(paramAttr.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out p);
                paramVals[i] = p;
            }
            dist.SetParameters(paramVals);
            //
            X = x;
            Y = dist;
            IsValid = true;
            if (double.IsInfinity(X) || double.IsNaN(X) || Y is null || Y.ParametersValid == false)
                IsValid = false;
        }


        #endregion

        #region Members

        /// <summary>
        /// X Value.
        /// </summary>
        [JsonInclude]
        [JsonRequired]
        [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
        [JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
        public double X;

        /// <summary>
        /// Y distribution.
        /// </summary>
        [JsonInclude]
        [JsonRequired]
        [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
        [JsonConverter(typeof(UnivariateDistributionConverter))]
        public UnivariateDistributionBase? Y;

        /// <summary>
        /// Boolean indicating if the ordinate has valid numeric values or not.
        /// </summary>
        [JsonIgnore]
        public bool IsValid;

        #endregion

        #region Methods

        private static readonly UnivariateDistributionConverter JsonDistributionConverter = new UnivariateDistributionConverter();

        /// <summary>
        /// Writes this ordinate directly to the collection's JSON writer.
        /// </summary>
        internal void WriteJson(Utf8JsonWriter writer)
        {
            writer.WriteStartObject();
            writer.WritePropertyName(nameof(X));
            WriteJsonDouble(writer, X);
            writer.WritePropertyName(nameof(Y));
            if (Y is null)
                writer.WriteNullValue();
            else
                JsonDistributionConverter.Write(writer, Y, JsonSerializerOptions.Default);
            writer.WriteEndObject();
        }

        /// <summary>
        /// Reads X and Y directly and computes ordinate validity.
        /// </summary>
        internal static UncertainOrdinate ReadJson(ref Utf8JsonReader reader)
        {
            if (reader.TokenType != JsonTokenType.StartObject) throw new JsonException("Expected an ordinate object.");
            double x = 0;
            UnivariateDistributionBase? y = null;
            bool hasX = false, hasY = false;
            while (reader.Read() && reader.TokenType != JsonTokenType.EndObject)
            {
                if (reader.TokenType != JsonTokenType.PropertyName) throw new JsonException("Expected an ordinate property name.");
                bool isX = reader.ValueTextEquals(nameof(X));
                bool isY = reader.ValueTextEquals(nameof(Y));
                if (!reader.Read()) throw new JsonException("Expected an ordinate property value.");
                if (isX)
                {
                    x = ReadJsonDouble(ref reader);
                    hasX = true;
                }
                else if (isY)
                {
                    y = JsonDistributionConverter.Read(ref reader, typeof(UnivariateDistributionBase), JsonSerializerOptions.Default);
                    hasY = true;
                }
                else
                    reader.Skip();
            }
            if (reader.TokenType != JsonTokenType.EndObject || !hasX || !hasY)
                throw new JsonException("Ordinate X and Y are required.");
            if (y is null) throw new JsonException("Ordinate Y distribution cannot be null.");
            return new UncertainOrdinate(x, y);
        }

        /// <summary>
        /// Reads a numeric value or a named non-finite number.
        /// </summary>
        internal static double ReadJsonDouble(ref Utf8JsonReader reader)
        {
            if (reader.TokenType == JsonTokenType.Number && reader.TryGetDouble(out double value)) return value;
            if (reader.TokenType == JsonTokenType.String)
            {
                if (reader.ValueTextEquals("NaN")) return double.NaN;
                if (reader.ValueTextEquals("Infinity")) return double.PositiveInfinity;
                if (reader.ValueTextEquals("-Infinity")) return double.NegativeInfinity;
            }
            throw new JsonException("Expected a number or a named floating-point literal.");
        }

        /// <summary>
        /// Writes non-finite numbers as their named string literals.
        /// </summary>
        internal static void WriteJsonDouble(Utf8JsonWriter writer, double value)
        {
            if (double.IsNaN(value)) writer.WriteStringValue("NaN");
            else if (double.IsPositiveInfinity(value)) writer.WriteStringValue("Infinity");
            else if (double.IsNegativeInfinity(value)) writer.WriteStringValue("-Infinity");
            else writer.WriteNumberValue(value);
        }

        /// <summary>
        /// Recomputes validity after reading X and Y from JSON.
        /// </summary>
        /// <exception cref="JsonException">The Y distribution is null.</exception>
        void IJsonOnDeserialized.OnDeserialized()
        {
            if (Y is null) throw new JsonException("Ordinate Y distribution cannot be null.");
            IsValid = !double.IsInfinity(X) && !double.IsNaN(X) && Y.ParametersValid;
        }

        /// <summary>
        /// Sample the uncertain ordinate to return a 'sampled' ordinate value.
        /// </summary>
        /// <param name="probability">Probability between 0 and 1.</param>
        /// <returns>A 'sampled' ordinate value.</returns>
        public Ordinate GetOrdinate(double probability)
        {
            if (Y is null) throw new InvalidOperationException("Cannot get ordinate when Y distribution is null.");
            return new Ordinate(X, Y.InverseCDF(probability));
        }

        /// <summary>
        /// Gets the mean value of the uncertain distribution and returns a new ordinate value.
        /// </summary>
        /// <returns>A mean ordinate value.</returns>
        public Ordinate GetOrdinate()
        {
            if (Y is null) throw new InvalidOperationException("Cannot get ordinate when Y distribution is null.");
            return new Ordinate(X, Y.Mean);
        }

        /// <summary>
        /// Test if the ordinate is valid given monotonic criteria with the next/previous ordinate in a series.
        /// </summary>
        /// <param name="ordinateToCompare">Ordinate to compare to the target ordinate.</param>
        /// <param name="strictX">Are the x-values strictly monotonic?</param>
        /// <param name="strictY">Are the y-values strictly monotonic?</param>
        /// <param name="xOrder">The order of the x-values.</param>
        /// <param name="yOrder">The order of the y-values.</param>
        /// <param name="compareOrdinateIsNext">Boolean identifying if the ordinate to compare is the next or previous ordinate in a series.</param>
        /// <param name="allowDifferentTypes">Allow different distribution types. Default = false.</param>
        /// <returns> A boolean indicating if the ordinate is valid or not given the criteria.</returns>
        /// <remarks>
        /// The pair is probed at the lower percentile (1E-5, or 0.05 for PERT percentile distributions), the MEAN
        /// (<see cref="GetOrdinate()"/>) and the upper percentile. The median always lies between the two percentile
        /// probes, but for a skewed Y distribution the mean can fall outside that interval, so probing the mean makes
        /// the validity test strictly more demanding than probing the median.
        /// <see cref="OrdinateErrors(UncertainOrdinate, bool, bool, SortOrder, SortOrder, bool, bool)"/> probes the mean
        /// too, so every invalid pair has a matching message.
        /// </remarks>
        public bool OrdinateValid(UncertainOrdinate ordinateToCompare, bool strictX, bool strictY, SortOrder xOrder, SortOrder yOrder, bool compareOrdinateIsNext, bool allowDifferentTypes = false)
        {
            //
            if (IsValid == false)
                return false;
            if (ordinateToCompare.IsValid == false)
                return false;
            // Both Y values must be non-null
            if (Y is null || ordinateToCompare.Y is null)
                return false;
            // Check for equivalent distribution types
            if (allowDifferentTypes == false && ordinateToCompare.Y.Type != Y.Type)
                return false;

            double minPercentile = Y.Type == UnivariateDistributionType.PertPercentile || Y.Type == UnivariateDistributionType.PertPercentileZ ? 0.05 : 1E-5;

            // Test reasonable lower bound
            if (GetOrdinate(minPercentile).OrdinateValid(ordinateToCompare.GetOrdinate(minPercentile), strictX, strictY, xOrder, yOrder, compareOrdinateIsNext) == false)
                return false;
            // Test central tendency
            if (GetOrdinate().OrdinateValid(ordinateToCompare.GetOrdinate(), strictX, strictY, xOrder, yOrder, compareOrdinateIsNext) == false)
                return false;
            // Test reasonable upper bound
            if (GetOrdinate(1 - minPercentile).OrdinateValid(ordinateToCompare.GetOrdinate(1 - minPercentile), strictX, strictY, xOrder, yOrder, compareOrdinateIsNext) == false)
                return false;
            // Passed the test
            return true;
        }
        
        /// <summary>
        /// Get all errors associated with the ordinate given monotonic criteria with the next/previous ordinate in a series.
        /// </summary>
        /// <param name="ordinateToCompare">Ordinate to compare to the target ordinate.</param>
        /// <param name="strictX">Are the x-values strictly monotonic?</param>
        /// <param name="strictY">Are the y-values strictly monotonic?</param>
        /// <param name="xOrder">The order of the x-values.</param>
        /// <param name="yOrder">The order of the y-values.</param>
        /// <param name="compareOrdinateIsNext">Boolean identifying if the ordinate to compare is the next or previous ordinate in a series.</param>
        /// <param name="allowDifferentTypes">Allow different distribution types. Default = false.</param>
        /// <returns>A list of error messages given the criteria.</returns>
        /// <remarks>
        /// Uses the same probes as <see cref="OrdinateValid(UncertainOrdinate, bool, bool, SortOrder, SortOrder, bool, bool)"/>:
        /// the lower percentile, the MEAN and the upper percentile. Probing the mean here, as the validity test does,
        /// gives every invalid pair a matching message.
        /// </remarks>
        public List<string> OrdinateErrors(UncertainOrdinate ordinateToCompare, bool strictX, bool strictY, SortOrder xOrder, SortOrder yOrder, bool compareOrdinateIsNext, bool allowDifferentTypes = false)
        {
            var result = new List<string>();
            // Validate the target ordinate
            result.AddRange(OrdinateErrors());
            //
            if (ordinateToCompare.IsValid == false)
            {
                if (double.IsInfinity(ordinateToCompare.X))
                    result.Add("Ordinate X value can not be infinity.");
                if (double.IsNaN(ordinateToCompare.X))
                    result.Add("Ordinate X value must be a valid number.");
                if (ordinateToCompare.Y is null)
                {
                    result.Add("Ordinate Y value must be defined.");
                }
                else if (ordinateToCompare.Y.ParametersValid == false)
                {
                    var argError = ordinateToCompare.Y.ValidateParameters(ordinateToCompare.Y.GetParameters, false);
                    if (argError != null) result.Add(argError.Message);
                }
            }
            // Check for equivalent distribution types
            if (Y is not null && ordinateToCompare.Y is not null && allowDifferentTypes == false && ordinateToCompare.Y.Type != Y.Type)
                result.Add("Can't compare two ordinates with different distribution types."); // Return False
            //
            if (IsValid == true && ordinateToCompare.IsValid == true && Y is not null && ordinateToCompare.Y is not null)
            {
                double minPercentile = Y.Type == UnivariateDistributionType.PertPercentile || Y.Type == UnivariateDistributionType.PertPercentileZ ? 0.05 : 1E-5;

                // Test reasonable lower bound
                result.AddRange(GetOrdinate(minPercentile).OrdinateErrors(ordinateToCompare.GetOrdinate(minPercentile), strictX, strictY, xOrder, yOrder, compareOrdinateIsNext));
                // Test central tendency
                result.AddRange(GetOrdinate().OrdinateErrors(ordinateToCompare.GetOrdinate(), strictX, strictY, xOrder, yOrder, compareOrdinateIsNext));
                // Test reasonable upper bound
                result.AddRange(GetOrdinate(1 - minPercentile).OrdinateErrors(ordinateToCompare.GetOrdinate(1 - minPercentile), strictX, strictY, xOrder, yOrder, compareOrdinateIsNext));
            }
            // Finished Checking
            return result;
        }

        /// <summary>
        /// Test if the ordinate is valid given monotonic criteria with the next/previous ordinate in a series,
        /// with an additional pair of tail probes.
        /// </summary>
        /// <param name="ordinateToCompare">Ordinate to compare to the target ordinate.</param>
        /// <param name="strictX">Are the x-values strictly monotonic?</param>
        /// <param name="strictY">Are the y-values strictly monotonic?</param>
        /// <param name="xOrder">The order of the x-values.</param>
        /// <param name="yOrder">The order of the y-values.</param>
        /// <param name="compareOrdinateIsNext">Boolean identifying if the ordinate to compare is the next or previous ordinate in a series.</param>
        /// <param name="allowDifferentTypes">Allow different distribution types.</param>
        /// <param name="tailProbability">An additional probe probability p, tested at p and 1 - p; NaN for none.</param>
        /// <returns> A boolean indicating if the ordinate is valid or not given the criteria.</returns>
        /// <remarks>
        /// Runs the standard test first, then probes the curves at <paramref name="tailProbability"/> and its
        /// complement. Use it when curves are sampled deeper in the tails than the standard 1E-5 probes.
        /// </remarks>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="tailProbability"/> is not NaN and not in (0, 0.5).</exception>
        public bool OrdinateValid(UncertainOrdinate ordinateToCompare, bool strictX, bool strictY, SortOrder xOrder, SortOrder yOrder, bool compareOrdinateIsNext, bool allowDifferentTypes, double tailProbability)
        {
            ValidateTailProbability(tailProbability);
            if (OrdinateValid(ordinateToCompare, strictX, strictY, xOrder, yOrder, compareOrdinateIsNext, allowDifferentTypes) == false)
                return false;
            if (double.IsNaN(tailProbability))
                return true;
            if (GetOrdinate(tailProbability).OrdinateValid(ordinateToCompare.GetOrdinate(tailProbability), strictX, strictY, xOrder, yOrder, compareOrdinateIsNext) == false)
                return false;
            if (GetOrdinate(1 - tailProbability).OrdinateValid(ordinateToCompare.GetOrdinate(1 - tailProbability), strictX, strictY, xOrder, yOrder, compareOrdinateIsNext) == false)
                return false;
            return true;
        }

        /// <summary>
        /// Get all errors associated with the ordinate given monotonic criteria with the next/previous ordinate in a series,
        /// with an additional pair of tail probes.
        /// </summary>
        /// <param name="ordinateToCompare">Ordinate to compare to the target ordinate.</param>
        /// <param name="strictX">Are the x-values strictly monotonic?</param>
        /// <param name="strictY">Are the y-values strictly monotonic?</param>
        /// <param name="xOrder">The order of the x-values.</param>
        /// <param name="yOrder">The order of the y-values.</param>
        /// <param name="compareOrdinateIsNext">Boolean identifying if the ordinate to compare is the next or previous ordinate in a series.</param>
        /// <param name="allowDifferentTypes">Allow different distribution types.</param>
        /// <param name="tailProbability">An additional probe probability p, tested at p and 1 - p; NaN for none.</param>
        /// <returns>A list of error messages given the criteria.</returns>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="tailProbability"/> is not NaN and not in (0, 0.5).</exception>
        public List<string> OrdinateErrors(UncertainOrdinate ordinateToCompare, bool strictX, bool strictY, SortOrder xOrder, SortOrder yOrder, bool compareOrdinateIsNext, bool allowDifferentTypes, double tailProbability)
        {
            ValidateTailProbability(tailProbability);
            var result = OrdinateErrors(ordinateToCompare, strictX, strictY, xOrder, yOrder, compareOrdinateIsNext, allowDifferentTypes);
            if (double.IsNaN(tailProbability) || IsValid == false || ordinateToCompare.IsValid == false || Y is null || ordinateToCompare.Y is null)
                return result;
            result.AddRange(GetOrdinate(tailProbability).OrdinateErrors(ordinateToCompare.GetOrdinate(tailProbability), strictX, strictY, xOrder, yOrder, compareOrdinateIsNext));
            result.AddRange(GetOrdinate(1 - tailProbability).OrdinateErrors(ordinateToCompare.GetOrdinate(1 - tailProbability), strictX, strictY, xOrder, yOrder, compareOrdinateIsNext));
            return result;
        }

        /// <summary>
        /// Checks an additional tail probe probability.
        /// </summary>
        /// <param name="tailProbability">NaN, or a probability in (0, 0.5).</param>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when the value is not NaN and not in (0, 0.5).</exception>
        internal static void ValidateTailProbability(double tailProbability)
        {
            if (double.IsNaN(tailProbability)) return;
            if (!(tailProbability > 0d && tailProbability < 0.5))
                throw new ArgumentOutOfRangeException(nameof(tailProbability), "The tail probability must be NaN or between 0 and 0.5.");
        }

        /// <summary>
        /// Get errors with the ordinate.
        /// </summary>
        /// <returns>A list of strings.</returns>
        public List<string> OrdinateErrors()
        {
            var result = new List<string>();
            // Validate the ordinate
            if (IsValid == false)
            {
                if (double.IsInfinity(X))
                    result.Add("Ordinate X value can not be infinity.");
                if (double.IsNaN(X))
                    result.Add("Ordinate X value must be a valid number.");
                if (Y is null)
                    result.Add("Ordinate Y value must be defined.");
                else if (Y.ParametersValid == false)
                {
                    var argError = Y.ValidateParameters(Y.GetParameters, false);
                    if (argError != null) result.Add(argError.Message);
                }
            }

            return result;
        }

        /// <summary>
        /// Checks if two uncertain ordinates are equal.
        /// </summary>
        /// <param name="left">First uncertain ordinate to compare.</param>
        /// <param name="right">Second uncertain ordinate to compare.</param>
        /// <returns>True if two objects are numerically equal; otherwise, False.</returns>
        /// <remarks>
        /// Finite X values compare within <see cref="Tools.DoubleMachineEpsilon"/>. An ordinate with
        /// a NaN X value never compares equal, including to another ordinate whose X value is NaN.
        /// </remarks>
        public static bool operator ==(UncertainOrdinate left, UncertainOrdinate right)
        {
            if (double.IsNaN(left.X) || double.IsNaN(right.X))
                return false;
            // Retain the established machine-epsilon comparison for finite X coordinates.
            if (Math.Abs(left.X - right.X) > Tools.DoubleMachineEpsilon)
                return false;
            if (left.Y is null && right.Y is null)
                return true;
            if (left.Y is null || right.Y is null)
                return false;
            if (left.Y != right.Y)
                return false;
            return true;
        }

        /// <summary>
        /// Checks if two uncertain ordinates are not equal.
        /// </summary>
        /// <param name="left">First uncertain ordinate to compare.</param>
        /// <param name="right">Second uncertain ordinate to compare.</param>
        /// <returns>True if two objects are not numerically equal; otherwise, False.</returns>
        public static bool operator !=(UncertainOrdinate left, UncertainOrdinate right)
        {
            return !(left == right);
        }

        /// <summary>
        /// Determines whether the specified object is equal to the current object.
        /// </summary>
        /// <param name="obj">The object to compare with the current object.</param>
        /// <returns>True if the specified object is equal to the current object; otherwise, False.</returns>
        public override bool Equals(object? obj)
        {
            if (obj is UncertainOrdinate other)
            {
                return this == other;
            }
            return false;
        }

        /// <summary>
        /// Serves as the default hash function.
        /// </summary>
        /// <returns>A hash code for the current object.</returns>
        public override int GetHashCode()
        {
            unchecked
            {
                int hash = 17;
                hash = hash * 23 + X.GetHashCode();
                if (Y is not null)
                    hash = hash * 23 + Y.GetHashCode();
                return hash;
            }
        }

        /// <summary>
        /// Returns the ordinate as XElement.
        /// </summary>
        public XElement ToXElement()
        {
            var result = new XElement(nameof(UncertainOrdinate));
            result.SetAttributeValue(nameof(X), X.ToString("G17", CultureInfo.InvariantCulture));
            if (Y is not null)
                result.Add(Y.ToXElement());
            return result;
        }

        #endregion
    }
}
