using System;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Nodes;
using System.Text.Json.Serialization;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Data;
using Numerics.Distributions;
using Numerics.Utilities;

namespace Serialization
{
    /// <summary>Checks equivalence of the DTO and direct collection converters.</summary>
    [TestClass]
    public class Test_UncertainOrderedPairedDataDirectJson
    {
        private static JsonSerializerOptions Options(bool direct, bool custom = false)
        {
            var options = new JsonSerializerOptions();
            if (direct) options.Converters.Add(new UncertainOrderedPairedDataDirectConverter());
            if (custom)
            {
                options.PropertyNamingPolicy = JsonNamingPolicy.CamelCase;
                options.PropertyNameCaseInsensitive = true;
                options.DefaultIgnoreCondition = JsonIgnoreCondition.WhenWritingDefault;
                options.Converters.Add(new JsonStringEnumConverter());
            }
            return options;
        }

        /// <summary>Both strategies write identical JSON and cross-read it with equivalent validity.</summary>
        /// <param name="count">The ordinate count.</param>
        /// <param name="custom">Whether to use nondefault serializer options.</param>
        [TestMethod]
        [DataRow(0, false)]
        [DataRow(10, false)]
        [DataRow(100, false)]
        [DataRow(1000, false)]
        [DataRow(10, true)]
        public void RoundTrip_MatchesDto(int count, bool custom)
        {
            var data = new UncertainOrderedPairedData(false, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal);
            for (int i = 0; i < count; i++) data.Add(new UncertainOrdinate(i, new Normal(i * 10, 1)));
            var dto = Options(false, custom);
            var direct = Options(true, custom);
            string json = JsonSerializer.Serialize(data, dto);
            Assert.AreEqual(json, JsonSerializer.Serialize(data, direct));
            foreach (var options in new[] { dto, direct })
            {
                var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(json, options);
                Assert.IsTrue(data == restored);
                Assert.IsTrue(restored.IsValid);
                Assert.IsFalse(restored.StrictX);
                Assert.IsTrue(restored.StrictY);
                Assert.AreEqual(SortOrder.Ascending, restored.OrderX);
                Assert.AreEqual(SortOrder.Ascending, restored.OrderY);
                Assert.AreEqual(data.Distribution, restored.Distribution);
                Assert.IsFalse(restored.AllowDifferentDistributionTypes);
                Assert.IsTrue(double.IsNaN(restored.ValidationTailProbability));
            }
        }

        /// <summary>All collection properties are required by both converters.</summary>
        /// <param name="property">The missing property.</param>
        [TestMethod]
        [DataRow("StrictX")]
        [DataRow("StrictY")]
        [DataRow("OrderX")]
        [DataRow("OrderY")]
        [DataRow("Distribution")]
        [DataRow("AllowDifferentDistributionTypes")]
        [DataRow("ValidationTailProbability")]
        [DataRow("Ordinates")]
        public void Read_RejectsMissingSettings(string property)
        {
            var data = new UncertainOrderedPairedData(false, SortOrder.None, false, SortOrder.None, UnivariateDistributionType.Normal);
            var json = JsonNode.Parse(JsonSerializer.Serialize(data)).AsObject();
            json.Remove(property);
            foreach (bool direct in new[] { false, true })
                Assert.ThrowsExactly<JsonException>(() => JsonSerializer.Deserialize<UncertainOrderedPairedData>(json.ToJsonString(), Options(direct)));
        }

        /// <summary>Null distributions, null collections of ordinates, and invalid tail settings are rejected.</summary>
        /// <param name="property">The property to replace.</param>
        /// <param name="replacement">The replacement JSON.</param>
        [TestMethod]
        [DataRow("Ordinates", "null")]
        [DataRow("Ordinates", "[{\"X\":0,\"Y\":null}]")]
        [DataRow("Ordinates", "[{\"X\":0,\"Y\":{}}]")]
        [DataRow("ValidationTailProbability", "0.6")]
        [DataRow("ValidationTailProbability", "\"Infinity\"")]
        [DataRow("ValidationTailProbability", "\"0.1\"")]
        public void Read_RejectsInvalidData(string property, string replacement)
        {
            var data = new UncertainOrderedPairedData(false, SortOrder.None, false, SortOrder.None, UnivariateDistributionType.Normal);
            var json = JsonNode.Parse(JsonSerializer.Serialize(data)).AsObject();
            json[property] = JsonNode.Parse(replacement);
            foreach (bool direct in new[] { false, true })
                Assert.ThrowsExactly<JsonException>(() => JsonSerializer.Deserialize<UncertainOrderedPairedData>(json.ToJsonString(), Options(direct)));
        }

        /// <summary>Property order and unknown nested fields do not affect reconstruction or tail validation.</summary>
        [TestMethod]
        public void Read_ReorderedSettings_RecomputesTailValidity()
        {
            var data = new UncertainOrderedPairedData(new[] { 0d, 1d },
                new UnivariateDistributionBase[] { new Normal(0, 1), new Normal(4.6, 0.1) },
                true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal)
            { ValidationTailProbability = 1E-12 };
            var original = JsonNode.Parse(JsonSerializer.Serialize(data, Options(false, true))).AsObject();
            var reordered = new JsonObject { ["Unknown"] = JsonNode.Parse("{\"nested\":[{}]}") };
            foreach (var property in original.Reverse()) reordered[property.Key.ToUpperInvariant()] = property.Value.DeepClone();
            foreach (bool direct in new[] { false, true })
            {
                var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(reordered.ToJsonString(), Options(direct, true));
                Assert.AreEqual(1E-12, restored.ValidationTailProbability);
                Assert.IsFalse(restored.IsValid);
                restored.ValidationTailProbability = double.NaN;
                Assert.IsTrue(restored.IsValid);
            }
        }

        /// <summary>Null roots and non-finite ordinate values preserve the existing behavior.</summary>
        [TestMethod]
        public void RoundTrip_NullAndInvalidOrdinate()
        {
            foreach (bool direct in new[] { false, true })
            {
                var options = Options(direct);
                Assert.IsNull(JsonSerializer.Deserialize<UncertainOrderedPairedData>("null", options));
                Assert.AreEqual("null", JsonSerializer.Serialize<UncertainOrderedPairedData>(null, options));
                var data = new UncertainOrderedPairedData(false, SortOrder.None, false, SortOrder.None, UnivariateDistributionType.Normal);
                data.Add(new UncertainOrdinate(double.NaN, new Normal(0, 1)));
                var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(JsonSerializer.Serialize(data, options), options);
                Assert.IsTrue(double.IsNaN(restored[0].X));
                Assert.IsFalse(restored[0].IsValid);
                Assert.IsFalse(restored.IsValid);
            }
        }
    }
}
