using System;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Nodes;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Data;
using Numerics.Distributions;

namespace Serialization
{
    /// <summary>
    /// Compares manual JSON persistence with the converter-based default format.
    /// </summary>
    [TestClass]
    public class Test_UncertainOrderedPairedDataManualJson
    {
        /// <summary>
        /// Both paths write identical JSON and can read each other's output for each ordering configuration.
        /// </summary>
        /// <param name="orderX">The X sort order.</param>
        /// <param name="orderY">The Y sort order.</param>
        /// <param name="strictX">Whether X ordering is strict.</param>
        /// <param name="strictY">Whether Y ordering is strict.</param>
        [TestMethod]
        [DataRow(SortOrder.Ascending, SortOrder.Ascending, true, true)]
        [DataRow(SortOrder.Descending, SortOrder.Ascending, false, true)]
        [DataRow(SortOrder.Ascending, SortOrder.Descending, true, false)]
        [DataRow(SortOrder.Descending, SortOrder.Descending, false, false)]
        [DataRow(SortOrder.None, SortOrder.None, false, false)]
        public void RoundTrip_MatchesConverter(SortOrder orderX, SortOrder orderY, bool strictX, bool strictY)
        {
            var original = new UncertainOrderedPairedData(
                new[] { 0d, orderX == SortOrder.Ascending ? 1d : -1d },
                new UnivariateDistributionBase[] { new Normal(0, 1), new Normal(orderY == SortOrder.Ascending ? 10 : -10, 1) },
                strictX, orderX, strictY, orderY, UnivariateDistributionType.Normal);

            AssertEquivalentRoundTrip(original);
        }

        /// <summary>
        /// Mixed distribution settings and types survive both serialization paths.
        /// </summary>
        /// <param name="allowDifferentTypes">Whether mixed distributions are allowed.</param>
        [TestMethod]
        [DataRow(true)]
        [DataRow(false)]
        public void RoundTrip_MixedDistributions(bool allowDifferentTypes)
        {
            var original = CreateCollection();
            original.AllowDifferentDistributionTypes = allowDifferentTypes;
            original.Add(new UncertainOrdinate(1, new Uniform(10, 11)));

            AssertEquivalentRoundTrip(original);
        }

        /// <summary>
        /// Tail validation and stale source validity are recomputed identically by both readers.
        /// </summary>
        [TestMethod]
        public void RoundTrip_RecomputesTailValidity()
        {
            var original = new UncertainOrderedPairedData(new[] { 0d, 1d },
                new UnivariateDistributionBase[] { new Normal(0, 1), new Normal(4.6, 0.1) },
                true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal);
            original.SuppressCollectionChanged = true;
            original.ValidationTailProbability = 1E-12;
            Assert.IsTrue(original.IsValid);

            AssertEquivalentRoundTrip(original);
            var restored = UncertainOrderedPairedData.FromJson(original.ToJson());
            Assert.IsFalse(restored.IsValid);
            Assert.IsFalse(restored.SuppressCollectionChanged);
            restored.ValidationTailProbability = double.NaN;
            Assert.IsTrue(restored.IsValid);
        }

        /// <summary>
        /// Empty collections and the JSON null literal retain the default converter semantics.
        /// </summary>
        [TestMethod]
        public void RoundTrip_EmptyAndNull()
        {
            var empty = CreateCollection();
            empty.Clear();
            AssertEquivalentRoundTrip(empty);
            Assert.IsNull(UncertainOrderedPairedData.FromJson("null"));
            Assert.ThrowsExactly<ArgumentNullException>(() => UncertainOrderedPairedData.FromJson(null));
        }

        /// <summary>
        /// Non-finite X values use named strings and retain invalid ordinate status.
        /// </summary>
        /// <param name="x">The non-finite X value.</param>
        [TestMethod]
        [DataRow(double.NaN)]
        [DataRow(double.PositiveInfinity)]
        [DataRow(double.NegativeInfinity)]
        public void RoundTrip_NonFiniteX(double x)
        {
            var original = CreateCollection();
            original[0] = new UncertainOrdinate(x, new Normal(0, 1));
            AssertEquivalentRoundTrip(original);
            Assert.IsFalse(UncertainOrderedPairedData.FromJson(original.ToJson()).IsValid);
        }

        /// <summary>
        /// Settings after ordinates are applied before validation, and nested unknown properties are ignored.
        /// </summary>
        [TestMethod]
        public void Read_AcceptsReorderedPropertiesAndIgnoresUnknownObjects()
        {
            var original = CreateCollection();
            original.AllowDifferentDistributionTypes = true;
            original.ValidationTailProbability = 1E-12;
            original.Add(new UncertainOrdinate(1, new Uniform(10, 11)));
            var source = JsonNode.Parse(original.ToJson()).AsObject();
            var reordered = new JsonObject { ["Unknown"] = new JsonObject { ["StrictX"] = false } };
            foreach (var property in source.Reverse())
                reordered[property.Key] = property.Value.DeepClone();
            var first = reordered["Ordinates"][0];
            reordered["Ordinates"][0] = new JsonObject
            {
                ["Y"] = first["Y"].DeepClone(),
                ["Unknown"] = new JsonArray(new JsonObject { ["X"] = -100 }),
                ["X"] = first["X"].DeepClone(),
                ["IsValid"] = false
            };
            reordered["IsValid"] = false;

            var restored = UncertainOrderedPairedData.FromJson(reordered.ToJsonString());

            Assert.AreEqual(original.ToJson(), restored.ToJson());
            Assert.IsTrue(restored.IsValid);
        }

        /// <summary>
        /// Escaped property names and duplicate properties match the default reader's interpretation.
        /// </summary>
        [TestMethod]
        public void Read_AcceptsEscapedAndRepeatedProperties()
        {
            string json = CreateCollection().ToJson();
            string repeated = json.Insert(1, "\"StrictX\":false,\"Ordinates\":[],");
            string escaped = repeated.Replace("\"StrictX\"", "\"Str\\u0069ctX\"");

            Assert.AreEqual(json, UncertainOrderedPairedData.FromJson(escaped).ToJson());
            Assert.AreEqual(json, JsonSerializer.Serialize(JsonSerializer.Deserialize<UncertainOrderedPairedData>(escaped)));
        }

        /// <summary>
        /// Each collection property is required even when its value would otherwise default.
        /// </summary>
        /// <param name="property">The property to omit.</param>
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
            var json = JsonNode.Parse(CreateCollection().ToJson()).AsObject();
            json.Remove(property);
            Assert.ThrowsExactly<JsonException>(() => UncertainOrderedPairedData.FromJson(json.ToJsonString()));
        }

        /// <summary>
        /// Both ordinate values are required.
        /// </summary>
        /// <param name="property">The ordinate property to omit.</param>
        [TestMethod]
        [DataRow("X")]
        [DataRow("Y")]
        public void Read_RejectsMissingOrdinateValues(string property)
        {
            var json = JsonNode.Parse(CreateCollection().ToJson());
            json["Ordinates"][0].AsObject().Remove(property);
            Assert.ThrowsExactly<JsonException>(() => UncertainOrderedPairedData.FromJson(json.ToJsonString()));
        }

        /// <summary>
        /// Null distributions and distributions that cannot be reconstructed are rejected.
        /// </summary>
        /// <param name="distributionJson">The replacement Y representation.</param>
        [TestMethod]
        [DataRow("null")]
        [DataRow("{}")]
        public void Read_RejectsNullDistribution(string distributionJson)
        {
            var json = JsonNode.Parse(CreateCollection().ToJson());
            json["Ordinates"][0]["Y"] = JsonNode.Parse(distributionJson);
            Assert.ThrowsExactly<JsonException>(() => UncertainOrderedPairedData.FromJson(json.ToJsonString()));
        }

        /// <summary>
        /// Invalid settings and ordinate structures are rejected as JSON errors.
        /// </summary>
        /// <param name="property">The collection property to change.</param>
        /// <param name="valueJson">The invalid replacement value.</param>
        [TestMethod]
        [DataRow("StrictX", "0")]
        [DataRow("OrderX", "\"Ascending\"")]
        [DataRow("ValidationTailProbability", "0.5")]
        [DataRow("ValidationTailProbability", "0")]
        [DataRow("ValidationTailProbability", "\"Infinity\"")]
        [DataRow("Ordinates", "null")]
        [DataRow("Ordinates", "[null]")]
        [DataRow("Ordinates", "[{}]")]
        public void Read_RejectsInvalidValues(string property, string valueJson)
        {
            var json = JsonNode.Parse(CreateCollection().ToJson());
            json[property] = JsonNode.Parse(valueJson);
            var exception = Assert.ThrowsExactly<JsonException>(() => UncertainOrderedPairedData.FromJson(json.ToJsonString()));
            if (property == "ValidationTailProbability")
                Assert.IsInstanceOfType<ArgumentOutOfRangeException>(exception.InnerException);
        }

        /// <summary>
        /// Malformed, incomplete, and trailing JSON content is rejected.
        /// </summary>
        /// <param name="json">The malformed JSON input.</param>
        [TestMethod]
        [DataRow("")]
        [DataRow("{")]
        [DataRow("[]")]
        [DataRow("true")]
        [DataRow("{}")]
        [DataRow("null true")]
        public void Read_RejectsMalformedJson(string json)
        {
            Assert.Throws<JsonException>(() => UncertainOrderedPairedData.FromJson(json));
        }

        /// <summary>
        /// A valid object cannot be followed by extra content or omit its closing token.
        /// </summary>
        [TestMethod]
        public void Read_RejectsTrailingAndTruncatedContent()
        {
            string json = CreateCollection().ToJson();
            Assert.Throws<JsonException>(() => UncertainOrderedPairedData.FromJson(json + " {}"));
            Assert.Throws<JsonException>(() => UncertainOrderedPairedData.FromJson(json.Substring(0, json.Length - 1)));
        }

        private static UncertainOrderedPairedData CreateCollection()
        {
            var data = new UncertainOrderedPairedData(true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal);
            data.Add(new UncertainOrdinate(0, new Normal(0, 1)));
            return data;
        }

        private static void AssertEquivalentRoundTrip(UncertainOrderedPairedData original)
        {
            string converterJson = JsonSerializer.Serialize(original);
            string manualJson = original.ToJson();
            Assert.AreEqual(converterJson, manualJson);
            var manual = UncertainOrderedPairedData.FromJson(converterJson);
            var converted = JsonSerializer.Deserialize<UncertainOrderedPairedData>(manualJson);
            Assert.IsNotNull(manual);
            Assert.IsNotNull(converted);
            Assert.AreEqual(converterJson, manual.ToJson());
            Assert.AreEqual(converterJson, JsonSerializer.Serialize(converted));
            Assert.AreEqual(converted.IsValid, manual.IsValid);
            Assert.AreEqual(converted.Count, manual.Count);
            for (int i = 0; i < manual.Count; i++)
            {
                Assert.AreEqual(converted[i].IsValid, manual[i].IsValid);
                Assert.AreEqual(converted[i].Y.Type, manual[i].Y.Type);
                CollectionAssert.AreEqual(converted[i].Y.GetParameters, manual[i].Y.GetParameters);
            }
        }
    }
}
