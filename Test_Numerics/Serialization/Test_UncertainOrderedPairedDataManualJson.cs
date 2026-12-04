using System;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Nodes;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Data;
using Numerics.Distributions;

namespace Serialization
{
    /// <summary>Checks the manual JSON path against the collection DTO contract.</summary>
    [TestClass]
    public class Test_UncertainOrderedPairedDataManualJson
    {
        private static UncertainOrderedPairedData CreateData(int count)
        {
            var data = new UncertainOrderedPairedData(true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal);
            for (int i = 0; i < count; i++) data.Add(new UncertainOrdinate(i, new Normal(10 * i, 1)));
            return data;
        }

        /// <summary>Manual and DTO paths produce identical JSON and reconstructed curves.</summary>
        /// <param name="count">The ordinate count.</param>
        [TestMethod]
        [DataRow(0)]
        [DataRow(10)]
        [DataRow(100)]
        [DataRow(1000)]
        public void RoundTrip_MatchesDto(int count)
        {
            var data = CreateData(count);
            string json = data.ToJson();
            Assert.AreEqual(JsonSerializer.Serialize(data), json);
            var manual = UncertainOrderedPairedData.FromJson(json);
            var dto = JsonSerializer.Deserialize<UncertainOrderedPairedData>(json);
            Assert.IsTrue(data == manual);
            Assert.IsTrue(dto == manual);
            Assert.IsTrue(manual.IsValid);
            Assert.AreEqual(json, manual.ToJson());
        }

        /// <summary>All collection settings must be present.</summary>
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
            var json = JsonNode.Parse(CreateData(1).ToJson()).AsObject();
            json.Remove(property);
            Assert.ThrowsExactly<JsonException>(() => UncertainOrderedPairedData.FromJson(json.ToJsonString()));
        }

        /// <summary>Invalid ordinate JSON and null distributions are rejected.</summary>
        /// <param name="ordinates">The invalid array JSON.</param>
        [TestMethod]
        [DataRow("null")]
        [DataRow("{}")]
        [DataRow("[null]")]
        [DataRow("[{}]")]
        [DataRow("[{\"X\":0}]")]
        [DataRow("[{\"X\":0,\"Y\":null}]")]
        [DataRow("[{\"X\":0,\"Y\":{}}]")]
        [DataRow("[{\"X\":\"bad\",\"Y\":{}}]")]
        public void Read_RejectsInvalidOrdinates(string ordinates)
        {
            var json = JsonNode.Parse(CreateData(1).ToJson()).AsObject();
            json["Ordinates"] = JsonNode.Parse(ordinates);
            Assert.ThrowsExactly<JsonException>(() => UncertainOrderedPairedData.FromJson(json.ToJsonString()));
        }

        /// <summary>Invalid primitive settings preserve JSON error behavior.</summary>
        /// <param name="property">The replaced setting.</param>
        /// <param name="replacement">The replacement JSON.</param>
        [TestMethod]
        [DataRow("StrictX", "1")]
        [DataRow("OrderX", "1.5")]
        [DataRow("OrderY", "\"Ascending\"")]
        [DataRow("ValidationTailProbability", "0.6")]
        [DataRow("ValidationTailProbability", "\"Infinity\"")]
        [DataRow("ValidationTailProbability", "\"0.1\"")]
        public void Read_RejectsInvalidSettings(string property, string replacement)
        {
            var json = JsonNode.Parse(CreateData(1).ToJson()).AsObject();
            json[property] = JsonNode.Parse(replacement);
            Assert.ThrowsExactly<JsonException>(() => UncertainOrderedPairedData.FromJson(json.ToJsonString()));
        }

        /// <summary>Root null is supported, while missing input and trailing content are rejected.</summary>
        [TestMethod]
        public void Read_HandlesNullAndMalformedRoots()
        {
            Assert.IsNull(UncertainOrderedPairedData.FromJson("null"));
            Assert.ThrowsExactly<ArgumentNullException>(() => UncertainOrderedPairedData.FromJson(null));
            foreach (string json in new[] { "", "[]", "{", "null {}", CreateData(0).ToJson() + "{}" })
                Assert.Throws<JsonException>(() => UncertainOrderedPairedData.FromJson(json));
        }

        /// <summary>Non-finite X values round trip without persisting stale validity.</summary>
        /// <param name="x">The X value.</param>
        [TestMethod]
        [DataRow(double.NaN)]
        [DataRow(double.PositiveInfinity)]
        [DataRow(double.NegativeInfinity)]
        public void RoundTrip_RecomputesOrdinateValidity(double x)
        {
            var data = CreateData(0);
            data.Add(new UncertainOrdinate(x, new Normal(0, 1)) { IsValid = true });
            var restored = UncertainOrderedPairedData.FromJson(data.ToJson());
            Assert.AreEqual(x, restored[0].X);
            Assert.IsFalse(restored[0].IsValid);
            Assert.IsFalse(restored.IsValid);
        }

        /// <summary>Reordered properties and unknown nested values preserve tail validation.</summary>
        [TestMethod]
        public void Read_ReorderedPropertiesAndTailValidation()
        {
            var data = new UncertainOrderedPairedData(new[] { 0d, 1d },
                new UnivariateDistributionBase[] { new Normal(0, 1), new Normal(4.6, 0.1) },
                true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Normal)
            { ValidationTailProbability = 1E-12 };
            var json = JsonNode.Parse(data.ToJson()).AsObject();
            var reordered = new JsonObject { ["Unknown"] = JsonNode.Parse("{\"nested\":[{}]}") };
            foreach (var property in json.Reverse()) reordered[property.Key] = property.Value.DeepClone();
            var ordinate = reordered["Ordinates"][0].AsObject();
            ordinate["Unknown"] = JsonNode.Parse("[{}]");
            ordinate["IsValid"] = false;
            var restored = UncertainOrderedPairedData.FromJson(reordered.ToJsonString());
            Assert.IsTrue(restored[0].IsValid);
            Assert.IsFalse(restored.IsValid);
            Assert.AreEqual(1E-12, restored.ValidationTailProbability);
            restored.ValidationTailProbability = double.NaN;
            Assert.IsTrue(restored.IsValid);
        }

        /// <summary>Mixed distribution validation uses the restored setting.</summary>
        /// <param name="allowDifferentTypes">Whether mixed distributions are permitted.</param>
        [TestMethod]
        [DataRow(false)]
        [DataRow(true)]
        public void RoundTrip_MixedDistributions(bool allowDifferentTypes)
        {
            var data = CreateData(1);
            data.AllowDifferentDistributionTypes = allowDifferentTypes;
            data.Add(new UncertainOrdinate(1, new Uniform(10, 11)));
            Assert.AreEqual(JsonSerializer.Serialize(data), data.ToJson());
            var restored = UncertainOrderedPairedData.FromJson(data.ToJson());
            Assert.AreEqual(allowDifferentTypes, restored.AllowDifferentDistributionTypes);
            Assert.AreEqual(allowDifferentTypes, restored.IsValid);
            Assert.AreEqual(UnivariateDistributionType.Uniform, restored[1].Y.Type);
        }
    }
}
