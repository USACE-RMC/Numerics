using System;
using System.Collections.Generic;
using System.Globalization;
using System.Text.Json;
using System.Text.Json.Serialization;
using Numerics.Data;
using Numerics.Distributions;

namespace Numerics.Utilities
{
    /// <summary>
    /// Reads and writes paired-data properties directly without a collection DTO.
    /// </summary>
    /// <remarks>
    /// Register this converter in JsonSerializerOptions to override the collection's attributed converter.
    /// Ordinates retain their attribute-based serialization and existing distribution converter.
    /// </remarks>
    public sealed class UncertainOrderedPairedDataDirectConverter : JsonConverter<UncertainOrderedPairedData>
    {
        private static readonly string[] PropertyNames =
        {
            "StrictX", "StrictY", "OrderX", "OrderY", "Distribution",
            "AllowDifferentDistributionTypes", "ValidationTailProbability", "Ordinates"
        };

        /// <summary>
        /// Creates the direct paired-data converter.
        /// </summary>
        public UncertainOrderedPairedDataDirectConverter() { }

        /// <summary>
        /// Reads the settings and takes ownership of the deserialized ordinate list.
        /// </summary>
        /// <param name="reader">The JSON reader.</param>
        /// <param name="typeToConvert">The target type.</param>
        /// <param name="options">Serialization options.</param>
        /// <returns>The reconstructed collection, or null for JSON null.</returns>
        /// <exception cref="JsonException">Required data is missing or invalid.</exception>
        public override UncertainOrderedPairedData? Read(ref Utf8JsonReader reader, Type typeToConvert, JsonSerializerOptions options)
        {
            if (reader.TokenType == JsonTokenType.Null) return null;
            if (reader.TokenType != JsonTokenType.StartObject) throw new JsonException("Expected a paired-data object.");
            bool strictX = false, strictY = false, allowDifferentTypes = false;
            SortOrder orderX = default, orderY = default;
            UnivariateDistributionType distribution = default;
            double tailProbability = double.NaN;
            List<UncertainOrdinate>? ordinates = null;
            int seen = 0;

            while (reader.Read() && reader.TokenType != JsonTokenType.EndObject)
            {
                if (reader.TokenType != JsonTokenType.PropertyName) throw new JsonException("Expected a property name.");
                string? name = ResolvePropertyName(reader.GetString(), options);
                if (!reader.Read()) throw new JsonException("Expected a property value.");
                switch (name)
                {
                    case "StrictX": strictX = JsonSerializer.Deserialize<bool>(ref reader, options); seen |= 1; break;
                    case "StrictY": strictY = JsonSerializer.Deserialize<bool>(ref reader, options); seen |= 2; break;
                    case "OrderX": orderX = JsonSerializer.Deserialize<SortOrder>(ref reader, options); seen |= 4; break;
                    case "OrderY": orderY = JsonSerializer.Deserialize<SortOrder>(ref reader, options); seen |= 8; break;
                    case "Distribution": distribution = JsonSerializer.Deserialize<UnivariateDistributionType>(ref reader, options); seen |= 16; break;
                    case "AllowDifferentDistributionTypes": allowDifferentTypes = JsonSerializer.Deserialize<bool>(ref reader, options); seen |= 32; break;
                    case "ValidationTailProbability": tailProbability = ReadTailProbability(ref reader); seen |= 64; break;
                    case "Ordinates":
                        ordinates = JsonSerializer.Deserialize<List<UncertainOrdinate>>(ref reader, options)
                            ?? throw new JsonException("Ordinates cannot be null.");
                        seen |= 128;
                        break;
                    default:
                        if (options.UnmappedMemberHandling == JsonUnmappedMemberHandling.Disallow)
                            throw new JsonException("Unknown paired-data property.");
                        reader.Skip();
                        break;
                }
            }

            if (reader.TokenType != JsonTokenType.EndObject || seen != 255 || ordinates is null)
                throw new JsonException("All paired-data settings and Ordinates are required.");
            try
            {
                return new UncertainOrderedPairedData(ordinates, strictX, orderX, strictY, orderY,
                    distribution, allowDifferentTypes, tailProbability);
            }
            catch (ArgumentOutOfRangeException exception)
            {
                throw new JsonException("Invalid validation tail probability.", exception);
            }
        }

        /// <summary>
        /// Writes settings directly and serializes the existing ordinate list.
        /// </summary>
        /// <param name="writer">The JSON writer.</param>
        /// <param name="value">The paired data.</param>
        /// <param name="options">Serialization options.</param>
        public override void Write(Utf8JsonWriter writer, UncertainOrderedPairedData value, JsonSerializerOptions options)
        {
            writer.WriteStartObject();
            WriteProperty(writer, "StrictX", value.StrictX, options);
            WriteProperty(writer, "StrictY", value.StrictY, options);
            WriteProperty(writer, "OrderX", value.OrderX, options);
            WriteProperty(writer, "OrderY", value.OrderY, options);
            WriteProperty(writer, "Distribution", value.Distribution, options);
            WriteProperty(writer, "AllowDifferentDistributionTypes", value.AllowDifferentDistributionTypes, options);
            writer.WritePropertyName(GetPropertyName("ValidationTailProbability", options));
            if (double.IsNaN(value.ValidationTailProbability) || double.IsInfinity(value.ValidationTailProbability))
                writer.WriteStringValue(value.ValidationTailProbability.ToString(CultureInfo.InvariantCulture));
            else
                writer.WriteNumberValue(value.ValidationTailProbability);
            WriteProperty(writer, "Ordinates", value.OrdinatesForSerialization, options);
            writer.WriteEndObject();
        }

        private static string GetPropertyName(string name, JsonSerializerOptions options)
        {
            return options.PropertyNamingPolicy?.ConvertName(name) ?? name;
        }

        private static string? ResolvePropertyName(string? name, JsonSerializerOptions options)
        {
            if (options.PropertyNamingPolicy is null && !options.PropertyNameCaseInsensitive) return name;
            var comparison = options.PropertyNameCaseInsensitive ? StringComparison.OrdinalIgnoreCase : StringComparison.Ordinal;
            foreach (string property in PropertyNames)
                if (string.Equals(name, GetPropertyName(property, options), comparison)) return property;
            return null;
        }

        private static void WriteProperty<T>(Utf8JsonWriter writer, string name, T value, JsonSerializerOptions options)
        {
            writer.WritePropertyName(GetPropertyName(name, options));
            JsonSerializer.Serialize(writer, value, options);
        }

        private static double ReadTailProbability(ref Utf8JsonReader reader)
        {
            if (reader.TokenType == JsonTokenType.Number) return reader.GetDouble();
            if (reader.TokenType == JsonTokenType.String)
            {
                switch (reader.GetString())
                {
                    case "NaN": return double.NaN;
                    case "Infinity": return double.PositiveInfinity;
                    case "-Infinity": return double.NegativeInfinity;
                }
            }
            throw new JsonException("Expected a numeric tail probability or a named floating-point literal.");
        }
    }
}
