using System;
using System.Collections.Generic;
using System.Linq;
using System.Xml.Linq;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Data;
using Numerics.Data.Statistics;
using Numerics.Distributions;

namespace Distributions.Univariate
{
    /// <summary>
    /// A distribution whose parameters are invalid is written by ToXElement and must be read back as stored: the read
    /// does not throw, the restored distribution reports the invalid parameters, and it writes the same XML again.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     <list type="bullet">
    ///     <item>Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil</item>
    ///     </list>
    /// </para>
    /// <para>
    /// A table editor stores a row whose parameters are invalid while they are being edited, for example a PERT whose
    /// minimum exceeds its maximum. Undo snapshots and saved files hold such rows, so they must survive the round trip
    /// with the error still reported by <see cref="UnivariateDistributionBase.ParametersValid"/> and
    /// <see cref="UnivariateDistributionBase.ValidateParameters(IList{double}, bool)"/>.
    /// </para>
    /// </remarks>
    [TestClass]
    public class Test_InvalidParameterXml
    {
        /// <summary>
        /// Invalid parameter sets for each distribution type the uncertain table editors offer.
        /// </summary>
        private static readonly (UnivariateDistributionType Type, double[] Parameters)[] InvalidEditorRows =
        {
            (UnivariateDistributionType.Deterministic, new[] { double.NaN }),
            (UnivariateDistributionType.Deterministic, new[] { double.PositiveInfinity }),
            (UnivariateDistributionType.GeneralizedBeta, new[] { -1d, 2d, 0d, 1d }),
            (UnivariateDistributionType.GeneralizedBeta, new[] { 2d, 2d, 1d, 0d }),
            (UnivariateDistributionType.LnNormal, new[] { -1d, 2d }),
            (UnivariateDistributionType.LnNormal, new[] { 1d, -2d }),
            (UnivariateDistributionType.LnNormal, new[] { double.NaN, 2d }),
            (UnivariateDistributionType.LogNormal, new[] { 1d, -2d }),
            (UnivariateDistributionType.LogNormal, new[] { double.NegativeInfinity, 2d }),
            (UnivariateDistributionType.Normal, new[] { 1d, -1d }),
            (UnivariateDistributionType.Normal, new[] { double.NaN, 1d }),
            (UnivariateDistributionType.Pert, new[] { 120d, 100d, 110d }),
            (UnivariateDistributionType.Pert, new[] { 0d, 5d, 1d }),
            (UnivariateDistributionType.PertPercentile, new[] { 3d, 2d, 1d }),
            (UnivariateDistributionType.PertPercentile, new[] { 1d, double.NaN, 3d }),
            (UnivariateDistributionType.PertPercentileZ, new[] { 0.3, 0.2, 0.1 }),
            (UnivariateDistributionType.PertPercentileZ, new[] { 0.3, 0.5, 1.5 }),
            (UnivariateDistributionType.Triangular, new[] { 120d, 100d, 110d }),
            (UnivariateDistributionType.Triangular, new[] { 0d, double.PositiveInfinity, 1d }),
            (UnivariateDistributionType.TruncatedNormal, new[] { 1d, -1d, 0d, 2d }),
            (UnivariateDistributionType.TruncatedNormal, new[] { 1d, 1d, 5d, 2d }),
            (UnivariateDistributionType.Uniform, new[] { 5d, 1d }),
            (UnivariateDistributionType.Uniform, new[] { double.NaN, 1d }),
        };

        /// <summary>
        /// Valid parameter sets for each distribution type the uncertain table editors offer.
        /// </summary>
        private static readonly (UnivariateDistributionType Type, double[] Parameters)[] ValidEditorRows =
        {
            (UnivariateDistributionType.Deterministic, new[] { 12.5 }),
            (UnivariateDistributionType.GeneralizedBeta, new[] { 2d, 3.5, -1d, 4d }),
            (UnivariateDistributionType.LnNormal, new[] { 10.1, 2.3 }),
            (UnivariateDistributionType.LogNormal, new[] { 1.7, 0.3 }),
            (UnivariateDistributionType.Normal, new[] { 100.1, 15.3 }),
            (UnivariateDistributionType.Pert, new[] { 100d, 110.7, 120d }),
            (UnivariateDistributionType.PertPercentile, new[] { 1.1, 2.3, 3.9 }),
            (UnivariateDistributionType.PertPercentileZ, new[] { 0.1, 0.23, 0.39 }),
            (UnivariateDistributionType.Triangular, new[] { 100d, 110.7, 120d }),
            (UnivariateDistributionType.TruncatedNormal, new[] { 1.1, 0.7, 0d, 2d }),
            (UnivariateDistributionType.Uniform, new[] { 1.1, 5.3 }),
        };

        /// <summary>
        /// Creates a distribution of a type and sets its parameters without validating them, as a table editor does.
        /// </summary>
        /// <param name="type">The distribution type.</param>
        /// <param name="parameters">The parameters to set.</param>
        private static UnivariateDistributionBase Create(UnivariateDistributionType type, double[] parameters)
        {
            var distribution = UnivariateDistributionFactory.CreateDistribution(type);
            distribution.SetParameters(parameters);
            return distribution;
        }

        /// <summary>
        /// Returns the XML of an element as one unformatted string.
        /// </summary>
        /// <param name="element">The element.</param>
        private static string Text(XElement element) => element.ToString(SaveOptions.DisableFormatting);

        /// <summary>
        /// Reads a distribution back from its own XML and asserts that the read does not throw, that the validity
        /// matches the original, and that the XML is reproduced.
        /// </summary>
        /// <param name="original">The distribution to round-trip.</param>
        /// <param name="label">A description of the case for failure messages.</param>
        /// <param name="sameValidity">Whether the restored distribution must report the validity of the original.</param>
        /// <returns>The restored distribution.</returns>
        private static UnivariateDistributionBase AssertRoundTrip(UnivariateDistributionBase original, string label, bool sameValidity = true)
        {
            XElement first = original.ToXElement();
            UnivariateDistributionBase restored;
            try
            {
                restored = UnivariateDistributionFactory.CreateDistribution(first);
            }
            catch (Exception exception)
            {
                Assert.Fail($"{label}: reading {Text(first)} threw {exception.GetType().Name}: {exception.Message}");
                throw;
            }
            Assert.AreEqual(original.GetType(), restored.GetType(), label);
            if (sameValidity) Assert.AreEqual(original.ParametersValid, restored.ParametersValid, label);
            Assert.AreEqual(Text(first), Text(restored.ToXElement()), label);
            return restored;
        }

        /// <summary>
        /// Each type the table editors offer, set to invalid parameters, is read back without throwing, reports the
        /// error through ParametersValid and ValidateParameters, and writes the same XML again.
        /// </summary>
        [TestMethod]
        public void Test_EditorTypes_InvalidParameters_RoundTrip()
        {
            foreach (var (type, parameters) in InvalidEditorRows)
            {
                string label = $"{type} [{string.Join(", ", parameters)}]";
                var original = Create(type, parameters);
                Assert.IsFalse(original.ParametersValid, label);

                var restored = AssertRoundTrip(original, label);

                Assert.AreEqual(type, restored.Type, label);
                Assert.IsFalse(restored.ParametersValid, label);
                Assert.IsNotNull(restored.ValidateParameters(restored.GetParameters, false), label);
                Assert.Throws<ArgumentOutOfRangeException>(() => restored.ValidateParameters(restored.GetParameters, true), label);
                // The stored parameters come back bit for bit.
                CollectionAssert.AreEqual(
                    original.GetParameters.Select(BitConverter.DoubleToInt64Bits).ToArray(),
                    restored.GetParameters.Select(BitConverter.DoubleToInt64Bits).ToArray(), label);
            }
        }

        /// <summary>
        /// Valid parameters of the same types are read back unchanged: valid, with the same parameter bits, the same
        /// XML, and the same quantiles.
        /// </summary>
        [TestMethod]
        public void Test_EditorTypes_ValidParameters_RoundTripUnchanged()
        {
            foreach (var (type, parameters) in ValidEditorRows)
            {
                string label = $"{type} [{string.Join(", ", parameters)}]";
                var original = Create(type, parameters);
                Assert.IsTrue(original.ParametersValid, label);

                var restored = AssertRoundTrip(original, label);

                Assert.IsTrue(restored.ParametersValid, label);
                Assert.IsNull(restored.ValidateParameters(restored.GetParameters, false), label);
                CollectionAssert.AreEqual(
                    original.GetParameters.Select(BitConverter.DoubleToInt64Bits).ToArray(),
                    restored.GetParameters.Select(BitConverter.DoubleToInt64Bits).ToArray(), label);
                foreach (double probability in new[] { 0.05, 0.5, 0.95 })
                    Assert.AreEqual(BitConverter.DoubleToInt64Bits(original.InverseCDF(probability)),
                        BitConverter.DoubleToInt64Bits(restored.InverseCDF(probability)), label);
            }
        }

        /// <summary>
        /// An uncertain ordinate that holds a distribution with invalid parameters is read back without throwing,
        /// stays invalid, and writes the same XML again.
        /// </summary>
        [TestMethod]
        public void Test_UncertainOrdinate_InvalidParameters_RoundTrip()
        {
            foreach (var (type, parameters) in InvalidEditorRows)
            {
                string label = $"{type} [{string.Join(", ", parameters)}]";
                var original = new UncertainOrdinate(1.5, Create(type, parameters));
                Assert.IsFalse(original.IsValid, label);
                XElement first = original.ToXElement();

                var restored = new UncertainOrdinate(first);

                Assert.AreEqual(1.5, restored.X, 0d, label);
                Assert.IsNotNull(restored.Y, label);
                Assert.AreEqual(type, restored.Y!.Type, label);
                Assert.IsFalse(restored.Y.ParametersValid, label);
                Assert.IsFalse(restored.IsValid, label);
                Assert.AreEqual(Text(first), Text(restored.ToXElement()), label);
            }

            foreach (var (type, parameters) in ValidEditorRows)
            {
                string label = $"{type} [{string.Join(", ", parameters)}]";
                var original = new UncertainOrdinate(1.5, Create(type, parameters));
                var restored = new UncertainOrdinate(original.ToXElement());
                Assert.IsTrue(restored.IsValid, label);
                Assert.AreEqual(Text(original.ToXElement()), Text(restored.ToXElement()), label);
            }
        }

        /// <summary>
        /// An uncertain curve with one row of invalid parameters, as an undo snapshot or a saved file holds it, is read
        /// back without throwing: every row is kept, the curve and the row stay invalid, the other rows stay valid, and
        /// the same XML is written again.
        /// </summary>
        [TestMethod]
        public void Test_UncertainOrderedPairedData_InvalidRow_RoundTrip()
        {
            foreach (var (type, parameters) in InvalidEditorRows)
            {
                string label = $"{type} [{string.Join(", ", parameters)}]";
                double[] valid = ValidEditorRows.First(row => row.Type == type).Parameters;
                var ordinates = new List<UncertainOrdinate>
                {
                    new UncertainOrdinate(1d, Create(type, valid)),
                    new UncertainOrdinate(2d, Create(type, parameters)),
                    new UncertainOrdinate(3d, Create(type, valid)),
                };
                var original = new UncertainOrderedPairedData(ordinates, true, SortOrder.Ascending, false, SortOrder.None, type);
                Assert.IsFalse(original.IsValid, label);
                XElement first = original.SaveToXElement();

                var restored = new UncertainOrderedPairedData(first);

                Assert.HasCount(3, restored, label);
                Assert.IsFalse(restored.IsValid, label);
                Assert.IsTrue(restored[0].IsValid, label);
                Assert.IsFalse(restored[1].IsValid, label);
                Assert.IsFalse(restored[1].Y!.ParametersValid, label);
                Assert.IsTrue(restored[2].IsValid, label);
                Assert.AreEqual(Text(first), Text(restored.SaveToXElement()), label);
                // A second generation, as repeated undo and redo produce, is the same again.
                Assert.AreEqual(Text(first), Text(new UncertainOrderedPairedData(restored.SaveToXElement()).SaveToXElement()), label);
            }

            foreach (var (type, parameters) in ValidEditorRows)
            {
                string label = $"{type} [{string.Join(", ", parameters)}]";
                var ordinates = new List<UncertainOrdinate>
                {
                    new UncertainOrdinate(1d, Create(type, parameters)),
                    new UncertainOrdinate(2d, Create(type, parameters)),
                };
                var original = new UncertainOrderedPairedData(ordinates, true, SortOrder.Ascending, false, SortOrder.None, type);
                var restored = new UncertainOrderedPairedData(original.SaveToXElement());
                Assert.AreEqual(original.IsValid, restored.IsValid, label);
                Assert.AreEqual(Text(original.SaveToXElement()), Text(restored.SaveToXElement()), label);
            }
        }

        /// <summary>
        /// Every type the factory creates from a type value, with each parameter in turn set to a non-finite or
        /// out-of-range value, is read back without throwing and writes the same XML again; when the stored parameters
        /// are invalid, the restored distribution says so.
        /// </summary>
        /// <remarks>
        /// A setter may store a different value than it is given (a zero standard deviation is raised to 1E-16, and an
        /// integer parameter cannot hold a non-finite value), so validity is judged on the parameters the XML holds.
        /// </remarks>
        [TestMethod]
        public void Test_AllFactoryTypes_InvalidParameters_ReadWithoutThrowing()
        {
            var specials = new[] { double.NaN, double.PositiveInfinity, double.NegativeInfinity, -1E300, 0d, -1d };
            int invalidCases = 0;
            foreach (UnivariateDistributionType type in Enum.GetValues(typeof(UnivariateDistributionType)))
            {
                if (!UnivariateDistributionFactory.TryCreateDistribution(type, out var prototype) || prototype == null) continue;
                double[] defaults = prototype.GetParameters;
                // Table-backed types expose no flattened parameters.
                if (defaults.Length != prototype.NumberOfParameters) continue;

                var vectors = new List<double[]>();
                for (int i = 0; i < defaults.Length; i++)
                {
                    foreach (double special in specials)
                    {
                        var vector = (double[])defaults.Clone();
                        vector[i] = special;
                        vectors.Add(vector);
                    }
                }
                vectors.Add(Enumerable.Reverse(defaults).ToArray());
                vectors.Add(defaults.Select(value => -value - 1d).ToArray());

                foreach (var vector in vectors)
                {
                    string label = $"{type} [{string.Join(", ", vector)}]";
                    var original = Create(type, vector);
                    var restored = AssertRoundTrip(original, label, false);
                    bool storedValid = restored.ValidateParameters(restored.GetParameters, false) is null;
                    if (!storedValid)
                    {
                        invalidCases++;
                        Assert.IsFalse(restored.ParametersValid, label);
                    }
                }
            }
            Assert.IsGreaterThan(300, invalidCases);
        }

        /// <summary>
        /// A percentile PERT in z-space read from XML reports invalid stored percentiles, whether or not the PERT
        /// parameters had been solved before the percentiles became invalid.
        /// </summary>
        [TestMethod]
        public void Test_PertPercentiles_InvalidStoredPercentiles_AreReported()
        {
            var solvedThenInvalid = new PertPercentileZ(0.1, 0.2, 0.3);
            solvedThenInvalid.SolveParameters();
            solvedThenInvalid.SetParameters(new[] { 0.5, 0.2, 0.3 });
            Assert.IsFalse(AssertRoundTrip(solvedThenInvalid, "PertPercentileZ solved then invalid").ParametersValid);
            Assert.IsFalse(AssertRoundTrip(new PertPercentileZ(double.NaN, 0.2, 0.3), "PertPercentileZ NaN").ParametersValid);

            var solvedPert = new PertPercentile(1d, 2d, 3d);
            solvedPert.SolveParameters();
            solvedPert.SetParameters(new[] { 5d, 2d, 3d });
            Assert.IsFalse(AssertRoundTrip(solvedPert, "PertPercentile solved then invalid").ParametersValid);

            // Valid and solved: the solved PERT parameters are restored, not solved again.
            var solved = new PertPercentileZ(0.1, 0.2, 0.3);
            solved.SolveParameters();
            var restored = (PertPercentileZ)AssertRoundTrip(solved, "PertPercentileZ solved");
            Assert.IsTrue(restored.ParametersValid);
            Assert.AreEqual(BitConverter.DoubleToInt64Bits(solved.InverseCDF(0.7)), BitConverter.DoubleToInt64Bits(restored.InverseCDF(0.7)));
        }

        /// <summary>
        /// The natural-log coordinates of a log-normal distribution are written when they were set directly; invalid
        /// ones, including the NaN left by invalid physical moments, are read back and reported.
        /// </summary>
        [TestMethod]
        public void Test_LnNormal_InvalidLogCoordinates_RoundTrip()
        {
            var negativeSigma = new LnNormal { Mu = 1d };
            negativeSigma.Sigma = -2d;
            var restored = (LnNormal)AssertRoundTrip(negativeSigma, "LnNormal Sigma = -2");
            Assert.IsFalse(restored.ParametersValid);
            Assert.AreEqual(1d, restored.Mu, 0d);
            Assert.AreEqual(-2d, restored.Sigma, 0d);

            var nanMu = new LnNormal { Sigma = 2d };
            nanMu.Mu = double.NaN;
            restored = (LnNormal)AssertRoundTrip(nanMu, "LnNormal Mu = NaN");
            Assert.IsFalse(restored.ParametersValid);
            Assert.IsTrue(double.IsNaN(restored.Mu));
            Assert.AreEqual(2d, restored.Sigma, 0d);

            var valid = new LnNormal { Mu = 1d };
            valid.Sigma = 0.5;
            restored = (LnNormal)AssertRoundTrip(valid, "LnNormal Mu = 1, Sigma = 0.5");
            Assert.IsTrue(restored.ParametersValid);

            // A coordinate that is not a number at all is malformed XML.
            XElement malformed = valid.ToXElement();
            malformed.SetAttributeValue(nameof(LnNormal.Mu), "abc");
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(malformed));
        }

        /// <summary>
        /// A truncated distribution whose bounds or base parameters are invalid is read back as a truncated
        /// distribution that reports the error.
        /// </summary>
        [TestMethod]
        public void Test_TruncatedDistribution_InvalidState_RoundTrip()
        {
            var invalidAfterSet = new TruncatedDistribution(new Uniform(0d, 20d), 2d, 8d);
            invalidAfterSet.SetParameters(new[] { 20d, 0d, 2d, 8d });
            var cases = new (string Label, TruncatedDistribution Distribution)[]
            {
                ("reversed bounds", new TruncatedDistribution(new Normal(10d, 2d), 12d, 6d)),
                ("NaN bound", new TruncatedDistribution(new Normal(10d, 2d), double.NaN, 6d)),
                ("infinite bound", new TruncatedDistribution(new Normal(10d, 2d), double.NegativeInfinity, 6d)),
                ("no probability between the bounds", new TruncatedDistribution(new Normal(10d, 2d), 1000d, 1001d)),
                ("invalid base", new TruncatedDistribution(new Normal(10d, -2d), 6d, 12d)),
                ("base made invalid", invalidAfterSet),
            };
            foreach (var (label, distribution) in cases)
            {
                Assert.IsFalse(distribution.ParametersValid, label);
                var restored = (TruncatedDistribution)AssertRoundTrip(distribution, label);
                Assert.IsFalse(restored.ParametersValid, label);
                Assert.IsNotNull(restored.ValidateParameters(restored.GetParameters, false), label);
                Assert.AreEqual(BitConverter.DoubleToInt64Bits(distribution.Min), BitConverter.DoubleToInt64Bits(restored.Min), label);
                Assert.AreEqual(BitConverter.DoubleToInt64Bits(distribution.Max), BitConverter.DoubleToInt64Bits(restored.Max), label);
            }

            // A bound that is missing or not a number is malformed XML.
            XElement malformed = new TruncatedDistribution(new Normal(10d, 2d), 6d, 12d).ToXElement();
            malformed.SetAttributeValue("TruncationMin", "abc");
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(malformed));
        }

        /// <summary>
        /// An empirical distribution whose tables are invalid (out of order, outside [0, 1], non-finite, fewer than two
        /// ordinates) is read back as stored and reports the error; malformed tables are still rejected.
        /// </summary>
        [TestMethod]
        public void Test_Empirical_InvalidTables_RoundTrip()
        {
            var cases = new (string Label, EmpiricalDistribution Distribution)[]
            {
                ("x out of order", new EmpiricalDistribution(new[] { 1d, 0d, 2d }, new[] { 0.1, 0.5, 0.9 })),
                ("probability above one", new EmpiricalDistribution(new[] { 0d, 1d, 2d }, new[] { 0.1, 0.5, 1.9 })),
                ("tied probabilities", new EmpiricalDistribution(new[] { 0d, 1d, 2d }, new[] { 0.5, 0.5, 0.9 })),
                ("NaN x", new EmpiricalDistribution(new[] { 0d, double.NaN, 2d }, new[] { 0.1, 0.5, 0.9 })),
                ("infinite probability", new EmpiricalDistribution(new[] { 0d, 1d, 2d }, new[] { 0.1, 0.5, double.PositiveInfinity })),
                ("one ordinate", new EmpiricalDistribution(new[] { 1d }, new[] { 0.5 })),
                ("no ordinates", new EmpiricalDistribution(new double[0], new double[0])),
                ("descending probabilities out of order", new EmpiricalDistribution(new[] { 0d, 1d, 2d }, new[] { 0.9, 0.95, 0.1 }, SortOrder.Ascending, SortOrder.Descending)),
            };
            foreach (var (label, distribution) in cases)
            {
                Assert.IsFalse(distribution.ParametersValid, label);
                var restored = (EmpiricalDistribution)AssertRoundTrip(distribution, label);
                Assert.IsFalse(restored.ParametersValid, label);
                CollectionAssert.AreEqual(distribution.XValues.Select(BitConverter.DoubleToInt64Bits).ToArray(),
                    restored.XValues.Select(BitConverter.DoubleToInt64Bits).ToArray(), label);
                CollectionAssert.AreEqual(distribution.ProbabilityValues.Select(BitConverter.DoubleToInt64Bits).ToArray(),
                    restored.ProbabilityValues.Select(BitConverter.DoubleToInt64Bits).ToArray(), label);
                Assert.Throws<ArgumentOutOfRangeException>(() => restored.CDF(0.5), label);
            }

            var valid = new EmpiricalDistribution(new[] { 0d, 1d, 2d }, new[] { 0.1, 0.5, 0.9 });
            XElement missingTable = valid.ToXElement();
            missingTable.Attribute(nameof(EmpiricalDistribution.XValues))!.Remove();
            Assert.ThrowsExactly<ArgumentException>(() => EmpiricalDistribution.FromXElement(missingTable));
            XElement unequalTables = valid.ToXElement();
            unequalTables.SetAttributeValue(nameof(EmpiricalDistribution.XValues), "0|1");
            Assert.ThrowsExactly<ArgumentException>(() => EmpiricalDistribution.FromXElement(unequalTables));
            XElement notANumber = valid.ToXElement();
            notANumber.SetAttributeValue(nameof(EmpiricalDistribution.XValues), "0|abc|2");
            Assert.ThrowsExactly<ArgumentException>(() => EmpiricalDistribution.FromXElement(notANumber));
        }

        /// <summary>
        /// A mixture with invalid weights, invalid component parameters or no components is read back as stored and
        /// reports the error.
        /// </summary>
        [TestMethod]
        public void Test_Mixture_InvalidState_RoundTrip()
        {
            UnivariateDistributionBase[] Components(double sigma) => new UnivariateDistributionBase[] { new Normal(10d, sigma), new Normal(15d, 3d) };
            var cases = new (string Label, Mixture Distribution)[]
            {
                ("weights do not sum to one", new Mixture(new[] { 0.3, 0.9 }, Components(2d))),
                ("NaN weight", new Mixture(new[] { double.NaN, 0.7 }, Components(2d))),
                ("invalid component", new Mixture(new[] { 0.3, 0.7 }, Components(-2d))),
                ("NaN component", new Mixture(new[] { 0.3, 0.7 }, Components(double.NaN))),
                ("invalid zero weight", new Mixture(new[] { 0.3, 0.7 }, Components(2d)) { IsZeroInflated = true, ZeroWeight = 2d }),
                ("invalid percentile PERT component", new Mixture(new[] { 0.3, 0.7 }, new UnivariateDistributionBase[] { new PertPercentile(3d, 2d, 1d), new Normal(15d, 3d) })),
                ("no components", new Mixture(new double[0], new UnivariateDistributionBase[0])),
            };
            foreach (var (label, distribution) in cases)
            {
                Assert.IsFalse(distribution.ParametersValid, label);
                Assert.IsFalse(AssertRoundTrip(distribution, label).ParametersValid, label);
            }
            Assert.IsTrue(AssertRoundTrip(new Mixture(new[] { 0.3, 0.7 }, Components(2d)), "valid mixture").ParametersValid);
        }

        /// <summary>
        /// A competing-risks distribution with invalid component parameters or no components is read back as stored
        /// and reports the error, through the flattened parameters and through nested component elements.
        /// </summary>
        [TestMethod]
        public void Test_CompetingRisks_InvalidState_RoundTrip()
        {
            var cases = new (string Label, CompetingRisks Distribution)[]
            {
                ("invalid component", new CompetingRisks(new UnivariateDistributionBase[] { new Normal(10d, -2d), new Normal(15d, 3d) })),
                ("NaN component", new CompetingRisks(new UnivariateDistributionBase[] { new Normal(double.NaN, 2d), new Normal(15d, 3d) })),
                ("invalid nested component", new CompetingRisks(new UnivariateDistributionBase[] { new LogPearsonTypeIII(1d, -0.2, 0.1) { Base = Math.E }, new Normal(15d, 3d) })),
                ("invalid truncated component", new CompetingRisks(new UnivariateDistributionBase[] { new TruncatedNormal(1d, -1d, 0d, 2d), new Normal(15d, 3d) })),
                ("no components", new CompetingRisks(new UnivariateDistributionBase[0])),
            };
            foreach (var (label, distribution) in cases)
            {
                Assert.IsFalse(distribution.ParametersValid, label);
                var restored = (CompetingRisks)AssertRoundTrip(distribution, label);
                Assert.IsFalse(restored.ParametersValid, label);
                Assert.HasCount(distribution.Distributions.Count, restored.Distributions, label);
            }

            var valid = new CompetingRisks(new UnivariateDistributionBase[] { new Normal(10d, 2d), new Normal(15d, 3d) });
            Assert.IsTrue(AssertRoundTrip(valid, "valid competing risks").ParametersValid);

            XElement missingComponents = valid.ToXElement();
            missingComponents.Attribute(nameof(CompetingRisks.Distributions))!.Remove();
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(missingComponents));
            XElement notANumber = valid.ToXElement();
            notANumber.SetAttributeValue("Parameters", "10|abc|15|3");
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(notANumber));
        }

        /// <summary>
        /// A competing-risks distribution whose stored correlation matrix is not a valid correlation matrix is read
        /// back with the matrix as stored. The matrix check reports the error, evaluation under a
        /// correlation-matrix dependency throws the same error, and evaluation under another dependency does not
        /// use the matrix.
        /// </summary>
        [TestMethod]
        public void Test_CompetingRisks_InvalidCorrelationMatrix_RoundTrip()
        {
            var cases = new (string Label, double[,] Matrix, string Message)[]
            {
                ("entry above one", new[,] { { 1d, 1.2 }, { 1.2, 1d } }, "The correlation matrix must contain finite values between -1 and 1."),
                ("entry not a number", new[,] { { 1d, double.NaN }, { double.NaN, 1d } }, "The correlation matrix must contain finite values between -1 and 1."),
                ("infinite entry", new[,] { { 1d, double.PositiveInfinity }, { double.PositiveInfinity, 1d } }, "The correlation matrix must contain finite values between -1 and 1."),
                ("diagonal not one", new[,] { { 0.9, 0.5 }, { 0.5, 1d } }, "The correlation matrix must have unit diagonal entries."),
                ("not symmetric", new[,] { { 1d, 0.5 }, { 0.4, 1d } }, "The correlation matrix must be symmetric."),
            };
            foreach (var (label, matrix, message) in cases)
            {
                var distribution = new CompetingRisks(new UnivariateDistributionBase[] { new Normal(10d, 2d), new Normal(15d, 3d) })
                {
                    Dependency = Probability.DependencyType.CorrelationMatrix,
                    CorrelationMatrix = matrix
                };

                var restored = (CompetingRisks)AssertRoundTrip(distribution, label);

                Assert.IsTrue(restored.ParametersValid, label);
                Assert.AreEqual(Probability.DependencyType.CorrelationMatrix, restored.Dependency, label);
                for (int i = 0; i < 2; i++)
                    for (int j = 0; j < 2; j++)
                        Assert.AreEqual(BitConverter.DoubleToInt64Bits(matrix[i, j]), BitConverter.DoubleToInt64Bits(restored.CorrelationMatrix[i, j]), label);

                var error = restored.ValidateCorrelationMatrix(false);
                Assert.IsNotNull(error, label);
                StringAssert.StartsWith(error.Message, message, label);
                StringAssert.StartsWith(Assert.ThrowsExactly<ArgumentException>(() => restored.ValidateCorrelationMatrix(true)).Message, message, label);
                StringAssert.StartsWith(Assert.ThrowsExactly<ArgumentException>(() => restored.CDF(12d)).Message, message, label);

                // Under another dependency the matrix is not used.
                restored.Dependency = Probability.DependencyType.Independent;
                var independent = new CompetingRisks(new UnivariateDistributionBase[] { new Normal(10d, 2d), new Normal(15d, 3d) });
                Assert.AreEqual(BitConverter.DoubleToInt64Bits(independent.CDF(12d)), BitConverter.DoubleToInt64Bits(restored.CDF(12d)), label);
            }
        }

        /// <summary>
        /// The matrix check accepts a valid matrix, reports a missing one and one of the wrong size, and a matrix
        /// that is not positive definite, which was always read back, is reported too.
        /// </summary>
        [TestMethod]
        public void Test_CompetingRisks_ValidateCorrelationMatrix()
        {
            var components = new UnivariateDistributionBase[] { new Normal(10d, 2d), new Normal(15d, 3d), new Normal(12d, 1d) };
            var distribution = new CompetingRisks(components) { Dependency = Probability.DependencyType.CorrelationMatrix };

            StringAssert.StartsWith(distribution.ValidateCorrelationMatrix(false)!.Message, "A correlation-matrix dependency requires a correlation matrix.");

            distribution.CorrelationMatrix = new[,] { { 1d, 0.5 }, { 0.5, 1d } };
            StringAssert.StartsWith(distribution.ValidateCorrelationMatrix(false)!.Message, "The correlation matrix dimensions must match the number of distributions.");

            distribution.CorrelationMatrix = new[,] { { 1d, 0.9, -0.9 }, { 0.9, 1d, 0.9 }, { -0.9, 0.9, 1d } };
            StringAssert.StartsWith(distribution.ValidateCorrelationMatrix(false)!.Message, "The correlation matrix must be positive definite.");
            var restored = (CompetingRisks)AssertRoundTrip(distribution, "not positive definite");
            StringAssert.StartsWith(restored.ValidateCorrelationMatrix(false)!.Message, "The correlation matrix must be positive definite.");

            distribution.CorrelationMatrix = new[,] { { 1d, 0.5, 0.2 }, { 0.5, 1d, 0.3 }, { 0.2, 0.3, 1d } };
            Assert.IsNull(distribution.ValidateCorrelationMatrix(false));
            Assert.IsNull(distribution.ValidateCorrelationMatrix(true));
            Assert.IsNull(((CompetingRisks)AssertRoundTrip(distribution, "valid matrix")).ValidateCorrelationMatrix(false));
        }

        /// <summary>
        /// A stored correlation matrix that is not a component-sized table of numbers is still rejected.
        /// </summary>
        [TestMethod]
        public void Test_CompetingRisks_MalformedCorrelationMatrix_IsStillRejected()
        {
            var distribution = new CompetingRisks(new UnivariateDistributionBase[] { new Normal(10d, 2d), new Normal(15d, 3d) })
            {
                Dependency = Probability.DependencyType.CorrelationMatrix,
                CorrelationMatrix = new[,] { { 1d, 0.5 }, { 0.5, 1d } }
            };

            XElement missingRow = distribution.ToXElement();
            missingRow.Element(nameof(CompetingRisks.CorrelationMatrix))!.Elements().Last().Remove();
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(missingRow));

            XElement shortRow = distribution.ToXElement();
            shortRow.Element(nameof(CompetingRisks.CorrelationMatrix))!.Elements().First().Value = "1";
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(shortRow));

            XElement notANumber = distribution.ToXElement();
            notANumber.Element(nameof(CompetingRisks.CorrelationMatrix))!.Elements().First().Value = "1|abc";
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(notANumber));

            XElement otherContent = distribution.ToXElement();
            otherContent.Element(nameof(CompetingRisks.CorrelationMatrix))!.Add(new XElement("Other"));
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(otherContent));
        }

        /// <summary>
        /// XML that no distribution writes is still rejected: a missing or undefined type, a missing parameter, and a
        /// parameter that is not a number.
        /// </summary>
        [TestMethod]
        public void Test_MalformedXml_IsStillRejected()
        {
            XElement missingType = new Pert(1d, 2d, 3d).ToXElement();
            missingType.Attribute(nameof(UnivariateDistributionBase.Type))!.Remove();
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(missingType));

            XElement unknownType = new Pert(1d, 2d, 3d).ToXElement();
            unknownType.SetAttributeValue(nameof(UnivariateDistributionBase.Type), "NotADistribution");
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(unknownType));

            XElement missingParameter = new Pert(1d, 2d, 3d).ToXElement();
            missingParameter.Attribute(nameof(Pert.Max))!.Remove();
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(missingParameter));

            XElement notANumber = new Pert(1d, 2d, 3d).ToXElement();
            notANumber.SetAttributeValue(nameof(Pert.Max), "abc");
            Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(notANumber));

            Assert.ThrowsExactly<ArgumentNullException>(() => UnivariateDistributionFactory.CreateDistribution((XElement)null!));
        }

        /// <summary>
        /// A non-finite value stored for a whole-number parameter is rejected: the parameter cannot hold it, so it
        /// would be kept as a large finite number that passes the parameter check.
        /// </summary>
        [TestMethod]
        public void Test_NonFiniteWholeNumberParameter_IsRejected()
        {
            foreach (string text in new[] { "Infinity", "-Infinity", "NaN" })
            {
                XElement trials = new Binomial(0.5, 10).ToXElement();
                trials.SetAttributeValue(nameof(Binomial.NumberOfTrials), text);
                Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(trials), "Binomial " + text);

                XElement chiSquared = new ChiSquared(5).ToXElement();
                chiSquared.SetAttributeValue(nameof(ChiSquared.DegreesOfFreedom), text);
                Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(chiSquared), "ChiSquared " + text);

                XElement inverseChiSquared = new InverseChiSquared(5, 1d).ToXElement();
                inverseChiSquared.SetAttributeValue(nameof(InverseChiSquared.DegreesOfFreedom), text);
                Assert.ThrowsExactly<ArgumentException>(() => UnivariateDistributionFactory.CreateDistribution(inverseChiSquared), "InverseChiSquared " + text);
            }

            // A non-finite value for a parameter that can hold one is still restored as stored.
            XElement mean = new Normal(1d, 2d).ToXElement();
            mean.SetAttributeValue(nameof(Normal.Mu), "Infinity");
            var restored = (Normal)UnivariateDistributionFactory.CreateDistribution(mean);
            Assert.IsTrue(double.IsPositiveInfinity(restored.Mu));
            Assert.IsFalse(restored.ParametersValid);
        }

        /// <summary>
        /// A stored value that the parameter's setter adjusts is restored as the setter holds it: a zero standard
        /// deviation becomes the smallest positive scale, and the distribution reports valid parameters, as when the
        /// same value is assigned in code.
        /// </summary>
        [TestMethod]
        public void Test_ZeroStandardDeviation_IsReadAsTheSetterHoldsIt()
        {
            var assigned = new Normal(3d, 1d);
            assigned.SetParameters(new[] { 3d, 0d });

            XElement stored = new Normal(3d, 1d).ToXElement();
            stored.SetAttributeValue(nameof(Normal.Sigma), "0");
            var restored = (Normal)UnivariateDistributionFactory.CreateDistribution(stored);

            Assert.AreEqual(assigned.Sigma, restored.Sigma, 0d);
            Assert.AreEqual(1E-16, restored.Sigma, 0d);
            Assert.AreEqual(assigned.ParametersValid, restored.ParametersValid);
            Assert.IsTrue(restored.ParametersValid);
        }

        /// <summary>
        /// A competing-risks element stored without component elements carries its parameters in one flattened list.
        /// A non-finite value there for a whole-number component parameter is rejected, as in the factory.
        /// </summary>
        [TestMethod]
        public void Test_CompetingRisks_FlattenedNonFiniteWholeNumberParameter_IsRejected()
        {
            XElement Flattened(string distributions, string parameters) => XElement.Parse(
                "<Distribution Type=\"CompetingRisks\" XTransform=\"None\" ProbabilityTransform=\"NormalZ\" MinimumOfRandomVariables=\"True\" " +
                "Dependency=\"Independent\" PRNGSeed=\"12345\" Distributions=\"" + distributions + "\" Parameters=\"" + parameters + "\"><CorrelationMatrix /></Distribution>");

            foreach (string text in new[] { "Infinity", "-Infinity", "NaN" })
            {
                Assert.ThrowsExactly<ArgumentException>(() => CompetingRisks.FromXElement(Flattened("Binomial|Normal", "0.5|" + text + "|0|1")), "Binomial " + text);
                Assert.ThrowsExactly<ArgumentException>(() => CompetingRisks.FromXElement(Flattened("ChiSquared|Normal", text + "|0|1")), "ChiSquared " + text);
            }

            // Valid flattened parameters still read, and a non-finite value a parameter can hold is restored as stored.
            var valid = CompetingRisks.FromXElement(Flattened("Binomial|Normal", "0.5|10|0|1"));
            Assert.IsTrue(valid.ParametersValid);
            var invalid = CompetingRisks.FromXElement(Flattened("Binomial|Normal", "0.5|10|NaN|1"));
            Assert.IsFalse(invalid.ParametersValid);
            Assert.IsTrue(double.IsNaN(invalid.GetParameters[2]));
        }

        /// <summary>
        /// A whole-number parameter given a value it cannot hold, not finite or beyond the integer range, leaves the
        /// distribution invalid: it does not become a large valid number, evaluation is refused, and a stored value of that
        /// kind is read into an invalid distribution that is written and read again in the same state.
        /// </summary>
        [TestMethod]
        public void Test_WholeNumberParameter_BeyondTheIntegerRange_IsInvalid()
        {
            var cases = new (Func<UnivariateDistributionBase> Create, int Index, string Name)[]
            {
                (() => new Binomial(0.5, 10), 1, nameof(Binomial.NumberOfTrials)),
                (() => new ChiSquared(5), 0, nameof(ChiSquared.DegreesOfFreedom)),
                (() => new InverseChiSquared(5, 1d), 0, nameof(InverseChiSquared.DegreesOfFreedom)),
            };
            foreach (var (create, index, name) in cases)
            {
                foreach (double value in new[] { double.PositiveInfinity, double.NaN, 1E19, 2147483648d, -1E19 })
                {
                    string message = $"{name} = {value}";
                    var distribution = create();
                    double[] parameters = distribution.GetParameters;
                    parameters[index] = value;
                    Assert.IsNotNull(distribution.ValidateParameters(parameters, false), message);
                    distribution.SetParameters(parameters);
                    Assert.IsFalse(distribution.ParametersValid, message);
                    Assert.IsNotNull(distribution.ValidateParameters(distribution.GetParameters, false), message);
                    Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => distribution.InverseCDF(0.5d), message);
                    Assert.IsFalse(UnivariateDistributionFactory.CreateDistribution(distribution.ToXElement()).ParametersValid, message);

                    var mixture = new Mixture(new[] { 0.5d, 0.5d }, new[] { create(), new Normal(0d, 1d) });
                    double[] flattened = mixture.GetParameters;
                    flattened[2 + index] = value;
                    mixture.SetParameters(flattened);
                    Assert.IsFalse(mixture.ParametersValid, "mixture, " + message);
                }

                XElement stored = create().ToXElement();
                stored.SetAttributeValue(name, "1e19");
                Assert.IsFalse(UnivariateDistributionFactory.CreateDistribution(stored).ParametersValid, name);

                var largest = create();
                double[] allowed = largest.GetParameters;
                allowed[index] = int.MaxValue;
                largest.SetParameters(allowed);
                Assert.IsTrue(largest.ParametersValid, name);
                Assert.AreEqual(int.MaxValue, largest.GetParameters[index], 0d, name);
            }
        }

        /// <summary>
        /// A competing-risks distribution or a mixture whose table-backed component is invalid reports invalid parameters,
        /// before and after an XML round trip.
        /// </summary>
        [TestMethod]
        public void Test_Composites_InvalidTableComponent_IsReported()
        {
            var table = new EmpiricalDistribution(new[] { 0d, 1d, 2d }, new[] { 0.1, 0.5, double.PositiveInfinity });
            Assert.IsFalse(table.ParametersValid);
            foreach (var composite in new UnivariateDistributionBase[]
            {
                new CompetingRisks(new UnivariateDistributionBase[] { table, new Normal(1d, 1d) }),
                new Mixture(new[] { 0.5d, 0.5d }, new UnivariateDistributionBase[] { table, new Normal(1d, 1d) }),
            })
            {
                Assert.IsFalse(composite.ParametersValid, composite.DisplayName);
                Assert.IsNotNull(composite.ValidateParameters(composite.GetParameters, false), composite.DisplayName);
                Assert.IsFalse(UnivariateDistributionFactory.CreateDistribution(composite.ToXElement()).ParametersValid, composite.DisplayName);
            }
        }

        /// <summary>
        /// A number of trials below one holds no trial, so the distribution is invalid.
        /// </summary>
        [TestMethod]
        public void Binomial_FewerThanOneTrial_IsInvalid()
        {
            var binomial = new Binomial();
            binomial.SetParameters(new[] { .5, .5 });
            Assert.AreEqual(0, binomial.NumberOfTrials);
            Assert.IsFalse(binomial.ParametersValid);
            binomial.SetParameters(new[] { .5, 1d });
            Assert.IsTrue(binomial.ParametersValid);
        }
    }
}
