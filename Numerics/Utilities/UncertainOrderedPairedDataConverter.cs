using System;
using System.Text.Json;
using System.Text.Json.Serialization;
using Numerics.Data;
using Numerics.Distributions;

namespace Numerics.Utilities
{
    /// <summary>
    /// Serializes uncertain ordered paired data with its ordering and validation settings.
    /// </summary>
    /// <remarks>
    /// The JSON object contains StrictX, StrictY, OrderX, OrderY, Distribution,
    /// AllowDifferentDistributionTypes, ValidationTailProbability, and Ordinates.
    /// Each ordinate contains X and Y. Distribution values use <see cref="UnivariateDistributionConverter"/>,
    /// which preserves distribution types and parameters. Validity is recomputed using existing validation.
    /// Non-finite X values and the default NaN tail probability are written as strings.
    /// </remarks>
    public sealed class UncertainOrderedPairedDataConverter : JsonConverter<UncertainOrderedPairedData>
    {
        /// <summary>
        /// Creates a converter for uncertain ordered paired data.
        /// </summary>
        public UncertainOrderedPairedDataConverter() { }

        /// <summary>
        /// Reads the ordinates and settings and recomputes their validity.
        /// </summary>
        /// <param name="reader">The JSON reader.</param>
        /// <param name="typeToConvert">The type to convert.</param>
        /// <param name="options">Serialization options.</param>
        /// <returns>The reconstructed collection, or null for JSON null.</returns>
        /// <exception cref="JsonException">The JSON is malformed, required data is missing, an ordinate's Y distribution is null, or the tail probability is invalid.</exception>
        public override UncertainOrderedPairedData? Read(ref Utf8JsonReader reader, Type typeToConvert, JsonSerializerOptions options)
        {
            var data = JsonSerializer.Deserialize<CollectionData>(ref reader, options);
            if (data is null) return null;
            if (data.Ordinates is null) throw new JsonException("Ordinates cannot be null.");

            var result = new UncertainOrderedPairedData(data.StrictX, data.OrderX, data.StrictY, data.OrderY,
                data.Distribution, capacity: data.Ordinates.Length)
            {
                AllowDifferentDistributionTypes = data.AllowDifferentDistributionTypes
            };
            try
            {
                result.ValidationTailProbability = data.ValidationTailProbability;
            }
            catch (ArgumentOutOfRangeException exception)
            {
                throw new JsonException("Invalid validation tail probability.", exception);
            }

            foreach (var ordinate in data.Ordinates)
            {
                if (ordinate.Y is null) throw new JsonException("Ordinate Y distribution cannot be null.");
                result.AddWithoutValidating(new UncertainOrdinate(ordinate.X, ordinate.Y));
            }
            result.Validate();
            return result;
        }

        /// <summary>
        /// Writes ordinates and validation settings without computed validity flags.
        /// </summary>
        /// <param name="writer">The JSON writer.</param>
        /// <param name="value">The collection to serialize.</param>
        /// <param name="options">Serialization options.</param>
        public override void Write(Utf8JsonWriter writer, UncertainOrderedPairedData value, JsonSerializerOptions options)
        {
            var data = new CollectionData
            {
                StrictX = value.StrictX,
                StrictY = value.StrictY,
                OrderX = value.OrderX,
                OrderY = value.OrderY,
                Distribution = value.Distribution,
                AllowDifferentDistributionTypes = value.AllowDifferentDistributionTypes,
                ValidationTailProbability = value.ValidationTailProbability,
                Ordinates = new OrdinateData[value.Count]
            };
            for (int i = 0; i < data.Ordinates.Length; i++)
            {
                var ordinate = value[i];
                data.Ordinates[i] = new OrdinateData { X = ordinate.X, Y = ordinate.Y };
            }
            JsonSerializer.Serialize(writer, data, options);
        }

        private sealed class CollectionData
        {
            public CollectionData() { }

            [JsonRequired]
            [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
            public bool StrictX { get; set; }

            [JsonRequired]
            [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
            public bool StrictY { get; set; }

            [JsonRequired]
            [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
            public SortOrder OrderX { get; set; }

            [JsonRequired]
            [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
            public SortOrder OrderY { get; set; }

            [JsonRequired]
            [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
            public UnivariateDistributionType Distribution { get; set; }

            [JsonRequired]
            [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
            public bool AllowDifferentDistributionTypes { get; set; }

            [JsonRequired]
            [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
            [JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
            public double ValidationTailProbability { get; set; }

            [JsonRequired]
            [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
            public OrdinateData[] Ordinates { get; set; } = Array.Empty<OrdinateData>();
        }

        private struct OrdinateData
        {
            [JsonRequired]
            [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
            [JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
            public double X { get; set; }

            [JsonRequired]
            [JsonIgnore(Condition = JsonIgnoreCondition.Never)]
            [JsonConverter(typeof(UnivariateDistributionConverter))]
            public UnivariateDistributionBase? Y { get; set; }
        }
    }
}
