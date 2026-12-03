using System;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Nodes;
using System.Text.Json.Serialization;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Data;
using Numerics.Distributions;

namespace Serialization
{
    /// <summary>
    /// Covers JSON persistence of uncertain ordinates and collection validation settings.
    /// </summary>
    [TestClass]
    public class Test_UncertainOrderedPairedDataJson
    {
        /// <summary>
        /// The collection keeps its JSON property names and default values.
        /// </summary>
        [TestMethod]
        public void Write_PreservesJsonShape()
        {
            var original = new UncertainOrderedPairedData(false, SortOrder.Ascending, true, SortOrder.Descending, UnivariateDistributionType.Normal);
            string expected = "{\"StrictX\":false,\"StrictY\":true,\"OrderX\":" + (int)SortOrder.Ascending
                + ",\"OrderY\":" + (int)SortOrder.Descending
                + ",\"Distribution\":" + (int)UnivariateDistributionType.Normal
                + ",\"AllowDifferentDistributionTypes\":false,\"ValidationTailProbability\":\"NaN\",\"Ordinates\":[]}";

            Assert.IsTrue(JsonNode.DeepEquals(JsonNode.Parse(expected), JsonNode.Parse(JsonSerializer.Serialize(original))));
        }

        /// <summary>
        /// Ordinate attributes preserve fields and recompute validity without collection conversion.
        /// </summary>
        /// <param name="x">The X value.</param>
        /// <param name="expectedValidity">The reconstructed validity.</param>
        [TestMethod]
        [DataRow(0d, true)]
        [DataRow(double.NaN, false)]
        [DataRow(double.PositiveInfinity, false)]
        [DataRow(double.NegativeInfinity, false)]
        public void Ordinate_RoundTrip_RecomputesValidity(double x, bool expectedValidity)
        {
            var original = new UncertainOrdinate(x, new Normal(10, 2)) { IsValid = !expectedValidity };
            string json = JsonSerializer.Serialize(original);
            var restored = JsonSerializer.Deserialize<UncertainOrdinate>(json);

            Assert.AreEqual(x, restored.X);
            Assert.AreEqual(expectedValidity, restored.IsValid);
            Assert.AreEqual(UnivariateDistributionType.Normal, restored.Y.Type);
            CollectionAssert.AreEqual(original.Y.GetParameters, restored.Y.GetParameters);
            using var document = JsonDocument.Parse(json);
            CollectionAssert.AreEquivalent(new[] { "X", "Y" }, document.RootElement.EnumerateObject().Select(p => p.Name).ToArray());
        }

        /// <summary>
        /// Required ordinate fields and non-null distributions are enforced directly by JSON deserialization.
        /// </summary>
        /// <param name="json">Incomplete or invalid ordinate JSON.</param>
        [TestMethod]
        [DataRow("{}")]
        [DataRow("{\"X\":0}")]
        [DataRow("{\"Y\":null}")]
        [DataRow("{\"X\":0,\"Y\":null}")]
        [DataRow("{\"X\":0,\"Y\":{}}")]
        public void Ordinate_Read_RejectsMissingFieldsAndNullDistribution(string json)
        {
            Assert.ThrowsExactly<JsonException>(() => JsonSerializer.Deserialize<UncertainOrdinate>(json));
        }

        /// <summary>
        /// Reading accepts settings after ordinates, case-insensitive names, and unknown nested data.
        /// </summary>
        [TestMethod]
        public void Read_AcceptsReorderedProperties()
        {
            var original = new UncertainOrderedPairedData(true, SortOrder.Descending, false, SortOrder.Ascending, UnivariateDistributionType.Normal)
            {
                ValidationTailProbability = 1E-12
            };
            original.Add(new UncertainOrdinate(0, new Normal(0, 1)));
            var source = JsonNode.Parse(JsonSerializer.Serialize(original)).AsObject();
            var reordered = new JsonObject { ["Extra"] = JsonNode.Parse("{\"items\":[{}]}") };
            foreach (var property in source.Reverse())
                reordered[property.Key.ToUpperInvariant()] = property.Value.DeepClone();
            reordered["ORDINATES"][0]["IsValid"] = false;

            var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(reordered.ToJsonString(),
                new JsonSerializerOptions { PropertyNameCaseInsensitive = true });

            Assert.AreEqual(1, restored.Count);
            Assert.IsTrue(restored.StrictX);
            Assert.AreEqual(SortOrder.Descending, restored.OrderX);
            Assert.AreEqual(1E-12, restored.ValidationTailProbability);
            Assert.IsTrue(restored[0].IsValid);
            Assert.IsTrue(restored.IsValid);
        }

        /// <summary>
        /// Every collection setting and the ordinate array must be present.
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
        public void Read_RejectsMissingProperty(string property)
        {
            var original = new UncertainOrderedPairedData(false, SortOrder.None, false, SortOrder.None, UnivariateDistributionType.Normal);
            var json = JsonNode.Parse(JsonSerializer.Serialize(original)).AsObject();
            json.Remove(property);

            Assert.ThrowsExactly<JsonException>(() => JsonSerializer.Deserialize<UncertainOrderedPairedData>(json.ToJsonString()));
        }

        /// <summary>
        /// Default serializer options preserve ordering, strictness, and distribution parameters.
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
        public void RoundTrip_PreservesOrdering(SortOrder orderX, SortOrder orderY, bool strictX, bool strictY)
        {
            var original = new UncertainOrderedPairedData(
                new[] { 0d, orderX == SortOrder.Ascending ? 1d : -1d },
                new UnivariateDistributionBase[] { new Normal(0, 1), new Normal(orderY == SortOrder.Ascending ? 10 : -10, 1) },
                strictX, orderX, strictY, orderY, UnivariateDistributionType.Normal);

            string json = JsonSerializer.Serialize(original);
            var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(json);

            Assert.IsNotNull(restored);
            Assert.AreEqual(strictX, restored.StrictX);
            Assert.AreEqual(strictY, restored.StrictY);
            Assert.AreEqual(orderX, restored.OrderX);
            Assert.AreEqual(orderY, restored.OrderY);
            Assert.AreEqual(original.Distribution, restored.Distribution);
            Assert.IsFalse(restored.AllowDifferentDistributionTypes);
            Assert.IsTrue(double.IsNaN(restored.ValidationTailProbability));
            Assert.IsTrue(restored.IsValid);
            Assert.AreEqual(original.Count, restored.Count);
            for (int i = 0; i < original.Count; i++)
            {
                Assert.AreEqual(original[i].X, restored[i].X);
                Assert.AreEqual(original[i].Y.Type, restored[i].Y.Type);
                CollectionAssert.AreEqual(original[i].Y.GetParameters, restored[i].Y.GetParameters);
                Assert.IsTrue(restored[i].IsValid);
            }

            using var document = JsonDocument.Parse(json);
            Assert.AreEqual(JsonValueKind.Object, document.RootElement.ValueKind);
            Assert.AreEqual(8, document.RootElement.EnumerateObject().Count());
            Assert.IsFalse(document.RootElement.TryGetProperty("IsValid", out _));
            foreach (var ordinate in document.RootElement.GetProperty("Ordinates").EnumerateArray())
            {
                Assert.AreEqual(2, ordinate.EnumerateObject().Count());
                Assert.IsFalse(ordinate.TryGetProperty("IsValid", out _));
            }
        }

        /// <summary>
        /// Mixed distribution validity follows the restored setting.
        /// </summary>
        /// <param name="allowDifferentTypes">Whether mixed distributions are allowed.</param>
        [TestMethod]
        [DataRow(true)]
        [DataRow(false)]
        public void RoundTrip_PreservesMixedDistributionSetting(bool allowDifferentTypes)
        {
            var original = new UncertainOrderedPairedData(true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal)
            {
                AllowDifferentDistributionTypes = allowDifferentTypes
            };
            original.Add(new UncertainOrdinate(0, new Normal(0, 1)));
            original.Add(new UncertainOrdinate(1, new Uniform(10, 11)));

            var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(JsonSerializer.Serialize(original));

            Assert.AreEqual(allowDifferentTypes, restored.AllowDifferentDistributionTypes);
            Assert.AreEqual(UnivariateDistributionType.Normal, restored.Distribution);
            Assert.AreEqual(UnivariateDistributionType.Uniform, restored[1].Y.Type);
            Assert.AreEqual(allowDifferentTypes, restored.IsValid);
            restored.AllowDifferentDistributionTypes = false;
            Assert.IsFalse(restored.IsValid);
        }

        /// <summary>
        /// The collection has an object JSON contract and exposes its ordinates for enumeration.
        /// </summary>
        [TestMethod]
        public void Collection_UsesObjectContract()
        {
            var data = new UncertainOrderedPairedData(true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal);
            data.Add(new UncertainOrdinate(0, new Normal(10, 1)));

            Assert.IsFalse(typeof(System.Collections.IEnumerable).IsAssignableFrom(typeof(UncertainOrderedPairedData)));
            Assert.IsFalse(Attribute.IsDefined(typeof(UncertainOrderedPairedData), typeof(JsonConverterAttribute)));
            Assert.HasCount(data.Count, data.Ordinates);
            Assert.AreEqual(data[0], data.Ordinates[0]);
        }

        /// <summary>
        /// Tail validation reproduces the existing crossing-curve regression result.
        /// </summary>
        [TestMethod]
        public void RoundTrip_PreservesTailValidation()
        {
            var original = new UncertainOrderedPairedData(new[] { 0d, 1d },
                new UnivariateDistributionBase[] { new Normal(0, 1), new Normal(4.6, 0.1) },
                true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal)
            {
                ValidationTailProbability = 1E-12
            };

            var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(JsonSerializer.Serialize(original));

            Assert.AreEqual(1E-12, restored.ValidationTailProbability);
            Assert.IsFalse(restored.IsValid);
            restored.ValidationTailProbability = double.NaN;
            Assert.IsTrue(restored.IsValid);
        }

        /// <summary>
        /// Reading recomputes validity even when suppressed edits left the source flag stale.
        /// </summary>
        [TestMethod]
        public void RoundTrip_RecomputesCollectionValidity()
        {
            var original = new UncertainOrderedPairedData(new[] { 1d, 1d },
                new UnivariateDistributionBase[] { new Normal(0, 1), new Normal(10, 1) },
                false, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal);
            original.SuppressCollectionChanged = true;
            original.StrictX = true;
            Assert.IsTrue(original.IsValid);

            var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(JsonSerializer.Serialize(original));

            Assert.IsFalse(restored.SuppressCollectionChanged);
            Assert.IsFalse(restored.IsValid);
            restored.StrictX = false;
            Assert.IsTrue(restored.IsValid);
        }

        /// <summary>
        /// Null collections, empty collections, and invalid ordinates retain their meaning.
        /// </summary>
        [TestMethod]
        public void RoundTrip_HandlesNullEmptyAndInvalidData()
        {
            Assert.AreEqual("null", JsonSerializer.Serialize<UncertainOrderedPairedData>(null));
            Assert.IsNull(JsonSerializer.Deserialize<UncertainOrderedPairedData>("null"));
            var original = new UncertainOrderedPairedData(false, SortOrder.Descending, false, SortOrder.Ascending, UnivariateDistributionType.Normal);
            var empty = JsonSerializer.Deserialize<UncertainOrderedPairedData>(JsonSerializer.Serialize(original));
            Assert.AreEqual(0, empty.Count);
            Assert.IsTrue(empty.IsValid);

            original.Add(new UncertainOrdinate(double.NaN, new Normal(0, 1)));
            var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(JsonSerializer.Serialize(original));
            Assert.IsTrue(double.IsNaN(restored[0].X));
            Assert.IsFalse(restored[0].IsValid);
            Assert.IsFalse(restored.IsValid);
        }

        /// <summary>
        /// Null distributions and distributions the existing converter cannot reconstruct are rejected.
        /// </summary>
        /// <param name="distributionJson">The JSON representation of the Y distribution.</param>
        [TestMethod]
        [DataRow("null")]
        [DataRow("{}")]
        public void Read_RejectsNullDistribution(string distributionJson)
        {
            var original = new UncertainOrderedPairedData(true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal);
            original.Add(new UncertainOrdinate(0, new Normal(0, 1)));
            var json = JsonNode.Parse(JsonSerializer.Serialize(original));
            json["Ordinates"][0]["Y"] = JsonNode.Parse(distributionJson);

            Assert.ThrowsExactly<JsonException>(() => JsonSerializer.Deserialize<UncertainOrderedPairedData>(json.ToJsonString()));
        }

        /// <summary>
        /// Required settings and zero X values survive caller options that omit defaults.
        /// </summary>
        [TestMethod]
        public void RoundTrip_WithCallerOptions()
        {
            var options = new JsonSerializerOptions
            {
                PropertyNamingPolicy = JsonNamingPolicy.CamelCase,
                DefaultIgnoreCondition = JsonIgnoreCondition.WhenWritingDefault,
                IncludeFields = true
            };
            options.Converters.Add(new JsonStringEnumConverter());
            var original = new UncertainOrderedPairedData(false, SortOrder.Ascending, false, SortOrder.Descending, UnivariateDistributionType.Normal);
            original.Add(new UncertainOrdinate(0, new Normal(0, 1)));

            string json = JsonSerializer.Serialize(original, options);
            var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(json, options);

            Assert.IsFalse(restored.StrictX);
            Assert.IsFalse(restored.StrictY);
            Assert.AreEqual(SortOrder.Descending, restored.OrderY);
            Assert.AreEqual(1, restored.Count);
            Assert.AreEqual(0d, restored[0].X);
            Assert.IsNotNull(restored[0].Y);
            Assert.IsTrue(restored.IsValid);
        }

        /// <summary>
        /// Missing settings and null ordinate arrays are rejected.
        /// </summary>
        [TestMethod]
        public void Read_RejectsIncompleteSettings()
        {
            var original = new UncertainOrderedPairedData(true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal);
            string json = JsonSerializer.Serialize(original);
            var missing = JsonNode.Parse(json).AsObject();
            missing.Remove("StrictX");
            Assert.ThrowsExactly<JsonException>(() => JsonSerializer.Deserialize<UncertainOrderedPairedData>(missing.ToJsonString()));

            var nullOrdinates = JsonNode.Parse(json).AsObject();
            nullOrdinates["Ordinates"] = null;
            Assert.ThrowsExactly<JsonException>(() => JsonSerializer.Deserialize<UncertainOrderedPairedData>(nullOrdinates.ToJsonString()));

        }

        /// <summary>
        /// Invalid tail settings deserialize as invalid data and can be corrected afterward.
        /// </summary>
        /// <param name="tailProbability">The invalid tail probability.</param>
        /// <param name="count">The number of ordinates.</param>
        [TestMethod]
        [DataRow(0.6, 0)]
        [DataRow(0.6, 1)]
        [DataRow(0.6, 2)]
        [DataRow(0.5, 2)]
        [DataRow(0.0, 2)]
        [DataRow(-0.1, 2)]
        [DataRow(1.0, 2)]
        public void Read_PreservesInvalidTailProbability(double tailProbability, int count)
        {
            var original = new UncertainOrderedPairedData(true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal);
            for (int i = 0; i < count; i++)
                original.Add(new UncertainOrdinate(i, new Normal(i * 10, 1)));
            var json = JsonNode.Parse(JsonSerializer.Serialize(original)).AsObject();
            json["ValidationTailProbability"] = tailProbability;

            var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(json.ToJsonString());

            Assert.AreEqual(count, restored.Count);
            Assert.AreEqual(tailProbability, restored.ValidationTailProbability);
            Assert.IsFalse(restored.IsValid);
            var roundTrip = JsonSerializer.Deserialize<UncertainOrderedPairedData>(JsonSerializer.Serialize(restored));
            Assert.AreEqual(tailProbability, roundTrip.ValidationTailProbability);
            Assert.IsFalse(roundTrip.IsValid);
            if (count > 1)
                Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => restored.Validate());
            restored.ValidationTailProbability = double.NaN;
            Assert.IsTrue(restored.IsValid);
        }
    }
}
